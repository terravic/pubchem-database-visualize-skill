#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "requests>=2.28.0",
#     "urllib3>=2.0.0",
#     "jsonschema>=4.0.0",
# ]
# ///

"""
PubChem Unified End-to-End Profiling and Visualization Pipeline
Orchestrates chemical resolution, computed properties, drug-likeness rules,
GHS hazard safety, clinical pharmacology, 3D conformers, bioassays, and
interactive UI dashboard generation.
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
import re
import sys
from typing import Any, Dict, List, Optional, Tuple

import jsonschema

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from pubchem_api import (
    PROJECT_ROOT,
    PubChemClient,
    PubChemNetworkError,
    _atomic_write_text,
    _cache_file_loader,
    _configure_utf8_stdio,
    _safe_float,
    _safe_print,
)

logger = logging.getLogger("run_pipeline")

LICENSE_PATH = PROJECT_ROOT / ".licenses" / "pubchem_database_visualize_LICENSE.txt"
TEMPLATE_PATH = PROJECT_ROOT / "assets" / "dashboard_template.html"
SCHEMA_PATH = PROJECT_ROOT / "assets" / "schemas" / "compound_profile_schema.json"

_DATA_PLACEHOLDER = "/* __COMPOUND_DATA_PLACEHOLDER__ */ null"
_SDF_PLACEHOLDER = "/* __CONFORMER_SDF_PLACEHOLDER__ */ null"
_PLACEHOLDER_RE = re.compile(
    f"{re.escape(_DATA_PLACEHOLDER)}|{re.escape(_SDF_PLACEHOLDER)}"
)
_JS_JSON_TRANS = str.maketrans({
    "<": "\\u003c",
    ">": "\\u003e",
    "&": "\\u0026",
    "\u2028": "\\u2028",
    "\u2029": "\\u2029",
})
_RULE_HEAVY = "=" * 80
_RULE_LIGHT = "-" * 80
_ANSI_ESCAPE_RE = re.compile(
    r"(?:\x1b\[|\x9b)[0-?]*[ -/]*[@-~]"
    r"|(?:\x1b\]|\x9d)[^\x07\x1b\x9c]*(?:\x07|\x1b\\|\x9c)?"
    r"|(?:\x1b[PX^_]|[\x90\x98\x9e\x9f])[^\x1b\x9c]*(?:\x1b\\|\x9c)?"
    r"|\x1b[ -/]*[0-~]"
)
_TERMINAL_WHITESPACE_CTRL_RE = re.compile(r"\r\n|[\r\n\t\u2028\u2029]")
_TERMINAL_CTRL_RE = re.compile(
    r"[\x00-\x1f\x7f-\x9f\u061c\u200e\u200f\u202a-\u202e\u2066-\u2069]"
)
_MAX_SLUG_LEN = 80
_WIN_RESERVED_NAMES = frozenset(
    {"CON", "PRN", "AUX", "NUL"}
    | {f"COM{i}" for i in range(1, 10)}
    | {f"LPT{i}" for i in range(1, 10)}
)
_LICENSE_NOTICE = (
    "PubChem Data Usage and Citation Acknowledgment\n"
    "==============================================\n"
    "This workspace complies with NCBI PubChem policies:\n"
    "1. Citation: https://pubchem.ncbi.nlm.nih.gov/docs/citation-guidelines\n"
    "2. Usage Policy: https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest\n"
    "Recorded Acceptance Date: 2026-09-15\n"
)
_EMPTY_V2000_TEMPLATE = (
    "CID-{cid}\n"
    "  pubchem-database-visualize\n"
    "No 3D/2D conformer coordinates available for CID {cid}\n"
    "  0  0  0  0  0  0  0  0  0  0999 V2000\n"
    "M  END\n"
    "$$$$\n"
)


def ensure_license_acceptance() -> None:
    """
    Verifies or initializes the PubChem citation and usage policy acknowledgment.
    Degrades gracefully on read-only checkouts where .licenses/ cannot be created.
    """
    try:
        LICENSE_PATH.parent.mkdir(parents=True, exist_ok=True)
        with open(LICENSE_PATH, "x", encoding="utf-8") as f:
            f.write(_LICENSE_NOTICE)
        logger.info("Recorded PubChem citation and usage acknowledgment at %s", LICENSE_PATH)
    except FileExistsError:
        return
    except OSError as exc:
        logger.warning("Could not write PubChem license acknowledgment at %s: %s", LICENSE_PATH, exc)


@_cache_file_loader(maxsize=4, encoding="utf-8-sig")
def _load_schema_validator(content: str) -> Any:
    schema = json.loads(content)
    validator_cls = jsonschema.validators.validator_for(schema)
    validator_cls.check_schema(schema)
    return validator_cls(schema)


def validate_profile_schema(profile: Dict[str, Any]) -> None:
    """
    Validates the generated profile data model against the formal JSON schema.
    Raises jsonschema.ValidationError if validation fails.
    """
    try:
        validator = _load_schema_validator(SCHEMA_PATH)
    except (FileNotFoundError, IsADirectoryError):
        logger.warning("Schema definition not found at %s; skipping strict validation", SCHEMA_PATH)
        return

    try:
        validator.validate(profile)
        logger.info("Profile data successfully validated against compound_profile_schema.json")
    except jsonschema.ValidationError as err:
        logger.error("Profile schema validation failed: %s", err.message)
        raise


def _safe_js_json(obj: Any) -> str:
    """Serialize JSON safely for embedding inside an inline HTML <script> tag."""
    return json.dumps(obj, allow_nan=False).translate(_JS_JSON_TRANS)


@_cache_file_loader(maxsize=4, encoding="utf-8")
def _load_template(content: str) -> str:
    return content


def _render_dashboard_html(profile: Dict[str, Any], sdf_content: Optional[str]) -> str:
    try:
        template = _load_template(TEMPLATE_PATH)
    except (FileNotFoundError, IsADirectoryError) as exc:
        raise FileNotFoundError(f"Dashboard template not found at {TEMPLATE_PATH}") from exc

    # Single-pass replacement prevents placeholder double-substitution from upstream strings.
    replacements = {
        _DATA_PLACEHOLDER: _safe_js_json(profile),
        _SDF_PLACEHOLDER: _safe_js_json(sdf_content) if sdf_content else "null",
    }
    return _PLACEHOLDER_RE.sub(lambda m: replacements[m.group(0)], template)


def generate_dashboard_html(profile: Dict[str, Any], sdf_content: Optional[str], output_path: Path) -> None:
    """
    Synthesizes self-contained interactive UI dashboard HTML file.
    """
    _atomic_write_text(output_path, _render_dashboard_html(profile, sdf_content))
    logger.info("Generated interactive UI dashboard at %s", output_path)


def _sanitize_terminal_text(value: Any) -> str:
    """Strip ANSI/VT100 escape sequences and C0/C1 control characters for terminal output."""
    cleaned = _ANSI_ESCAPE_RE.sub("", str(value))
    cleaned = _TERMINAL_WHITESPACE_CTRL_RE.sub(" ", cleaned)
    return _TERMINAL_CTRL_RE.sub("", cleaned)


def _format_rule_lines(label: str, rule: Dict[str, Any]) -> List[str]:
    status = _sanitize_terminal_text(rule["status"])
    violations = _sanitize_terminal_text(rule["violations"])
    return [
        f"{label:<21}: {status} ({violations} violations)",
        *(f"  - {_sanitize_terminal_text(detail)}" for detail in rule.get("violation_details", [])),
    ]


def _format_analog(analog: Dict[str, Any]) -> str:
    raw_name = analog.get("iupac_name")
    cleaned_name = _sanitize_terminal_text(raw_name).strip() if raw_name else ""
    label = cleaned_name or f"CID-{_sanitize_terminal_text(analog.get('cid'))}"
    score = _safe_float(analog.get("similarity_score"), 0.0)
    return f"{label} ({round(score * 100)}%)"


def print_summary_report(profile: Dict[str, Any], output_dir: Path) -> None:
    """
    Prints a professional, human-engineered chemical profiling report to stdout.
    """
    ident = profile["identifiers"]
    props = profile["properties"]
    ro5 = profile["drug_likeness"]["lipinski_rule_of_five"]
    veber = profile["drug_likeness"]["veber_rule"]
    safety = profile["safety"]
    pharm = profile["pharmacology"]
    assays = profile["bioassays"]
    analogs = profile["analogs"]

    mw = _safe_float(props.get("molecular_weight"))
    mw_str = f"{mw:.2f} g/mol" if mw is not None else "N/A"
    hazard_stmts = safety.get("hazard_statements")
    hazard_lines = (
        [
            "Hazard Statements    :",
            *(
                f"  - {_sanitize_terminal_text(h.get('code', ''))}: "
                f"{_sanitize_terminal_text(h.get('statement', ''))}"
                for h in hazard_stmts[:5]
            ),
        ]
        if hazard_stmts
        else ["Hazard Statements    : No mandatory classifications filed"]
    )
    sanitized_targets = [
        cleaned
        for target in (pharm.get("targets") or [])
        if (cleaned := _sanitize_terminal_text(target).strip())
    ]
    targets_str = ", ".join(sanitized_targets) if sanitized_targets else "None documented"
    analogs_str = (
        ", ".join(_format_analog(a) for a in analogs[:3])
        if analogs
        else "None identified above threshold"
    )

    lines = [
        f"\n{_RULE_HEAVY}",
        f"PUBCHEM CHEMICAL PROFILING REPORT: {_sanitize_terminal_text(ident.get('iupac_name', 'Unknown'))}",
        _RULE_HEAVY,
        f"PubChem CID          : {_sanitize_terminal_text(profile['cid'])}",
        f"IUPAC Name           : {_sanitize_terminal_text(ident.get('iupac_name', 'N/A'))}",
        f"Molecular Formula    : {_sanitize_terminal_text(ident.get('molecular_formula', 'N/A'))}",
        f"Molecular Weight     : {mw_str}",
        f"InChIKey             : {_sanitize_terminal_text(ident.get('inchi_key', 'N/A'))}",
        f"Canonical SMILES     : {_sanitize_terminal_text(ident.get('canonical_smiles', 'N/A'))}",
        _RULE_LIGHT,
        "DRUG-LIKENESS EVALUATION",
        *_format_rule_lines("Lipinski Rule of 5", ro5),
        *_format_rule_lines("Veber Rule", veber),
        (
            f"Key Descriptors      : XLogP={_sanitize_terminal_text(props.get('xlogp'))}, "
            f"HBD={_sanitize_terminal_text(props.get('h_bond_donors'))}, "
            f"HBA={_sanitize_terminal_text(props.get('h_bond_acceptors'))}, "
            f"TPSA={_sanitize_terminal_text(props.get('tpsa'))} A^2, "
            f"RotB={_sanitize_terminal_text(props.get('rotatable_bonds'))}"
        ),
        _RULE_LIGHT,
        "GHS HAZARD & SAFETY CLASSIFICATION",
        f"Signal Word          : {_sanitize_terminal_text(safety.get('signal_word', 'NOT_CLASSIFIED'))}",
        *hazard_lines,
        _RULE_LIGHT,
        "CLINICAL PHARMACOLOGY & TARGETS",
        f"Approved Indications : {_sanitize_terminal_text(pharm.get('indications', 'N/A'))}",
        f"Mechanism of Action  : {_sanitize_terminal_text(pharm.get('mechanism_of_action', 'N/A'))}",
        f"Biological Targets   : {targets_str}",
        _RULE_LIGHT,
        "BIOASSAYS & ANALOG CONCORDANCE",
        (
            f"Assay Screens        : Tested={_sanitize_terminal_text(assays.get('total_tested', 0))} | "
            f"Active Hits={_sanitize_terminal_text(assays.get('total_active', 0))}"
        ),
        f"Top 2D Analogs       : {analogs_str}",
        _RULE_LIGHT,
        "GENERATED ARTIFACTS",
        f"1. Structured Profile: {_sanitize_terminal_text(output_dir / 'compound_profile.json')}",
        f"2. 3D Conformer SDF  : {_sanitize_terminal_text(output_dir / 'conformer3d.sdf')}",
        f"3. UI Dashboard      : {_sanitize_terminal_text(output_dir / 'dashboard.html')}",
        f"{_RULE_HEAVY}\n",
    ]
    _safe_print("\n".join(lines))


def _validate_pipeline_inputs(
    name: Optional[str],
    cid: Optional[int],
    smiles: Optional[str],
    inchi: Optional[str],
    output_dir: Optional[str],
    brain_dir: Optional[str],
) -> Optional[str]:
    provided_count = sum(val is not None for val in (name, cid, smiles, inchi))
    if provided_count != 1:
        return "Specify exactly one of --name, --cid, --smiles, or --inchi"
    for flag, path_val in (("--output", output_dir), ("--brain-dir", brain_dir)):
        if path_val is not None and not path_val.strip():
            return f"Invalid {flag}: path cannot be empty or whitespace"
    return None


def _resolve_target_cid(
    client: PubChemClient,
    name: Optional[str],
    cid: Optional[int],
    smiles: Optional[str],
    inchi: Optional[str],
    mock: bool,
) -> Tuple[str, Optional[int]]:
    if cid is not None:
        logger.info("Using specified CID: %d", cid)
        return f"CID-{cid}", cid
    raw_query = next(val for val in (name, smiles, inchi) if val is not None)
    query = raw_query.strip()
    logger.info("Resolving chemical query: '%s'", query)
    return query, client.resolve(name=name, smiles=smiles, inchi=inchi, mock=mock)


def _resolve_output_dir(output_dir: Optional[str], name: Optional[str], resolved_cid: int) -> Path:
    if output_dir is not None:
        return Path(output_dir.strip()).expanduser().resolve()
    raw_slug = "".join(c if c.isalnum() else "_" for c in (name or str(resolved_cid))).strip("_")
    raw_slug = raw_slug[:_MAX_SLUG_LEN].strip("_")
    if not raw_slug or raw_slug.upper() in _WIN_RESERVED_NAMES:
        raw_slug = f"cid_{resolved_cid}"
    return (PROJECT_ROOT / "output" / raw_slug).resolve()


def _fetch_compound_profile(
    client: PubChemClient,
    name: Optional[str],
    cid: Optional[int],
    smiles: Optional[str],
    inchi: Optional[str],
    mock: bool,
) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    query_str, resolved_cid = _resolve_target_cid(client, name, cid, smiles, inchi, mock)
    if resolved_cid is None:
        logger.error("Unable to resolve query '%s' to a valid PubChem CID", query_str)
        return None, None

    logger.info("Successfully established canonical CID: %d", resolved_cid)
    prop_data = client.get_properties(resolved_cid, mock=mock)
    if not prop_data:
        logger.error("Failed to retrieve physicochemical properties for CID %d", resolved_cid)
        return None, None

    safety_data = client.get_safety(resolved_cid, mock=mock)
    pharm_data = client.get_pharmacology(resolved_cid, mock=mock)
    conformer_sdf, has_3d = client.get_conformer_3d_with_flag(resolved_cid, mock=mock)
    assay_data = client.get_bioassays(resolved_cid, active_only=True, max_records=5, mock=mock)
    analogs = client.get_similarity_analogs(
        cid=resolved_cid,
        threshold=85,
        max_records=5,
        mock=mock,
    )

    props = prop_data["properties"]
    profile: Dict[str, Any] = {
        "cid": resolved_cid,
        "identifiers": {
            "iupac_name": prop_data["iupac_name"],
            "canonical_smiles": prop_data["canonical_smiles"],
            "isomeric_smiles": prop_data["isomeric_smiles"],
            "molecular_formula": prop_data["molecular_formula"],
            "inchi": prop_data["inchi"],
            "inchi_key": prop_data["inchi_key"],
            "query_input": query_str,
        },
        "properties": props,
        "drug_likeness": PubChemClient.evaluate_drug_likeness(props),
        "safety": safety_data,
        "pharmacology": pharm_data,
        "bioassays": assay_data,
        "analogs": analogs,
        "has_3d_conformer": has_3d,
    }
    return profile, conformer_sdf


def _write_primary_artifacts(
    dest_dir: Path,
    profile: Dict[str, Any],
    conformer_sdf: Optional[str],
    rendered_dashboard: str,
) -> None:
    dest_dir.mkdir(parents=True, exist_ok=True)

    profile_json_path = dest_dir / "compound_profile.json"
    _atomic_write_text(profile_json_path, json.dumps(profile, indent=2, allow_nan=False))
    logger.info("Saved compound profile to %s", profile_json_path)

    sdf_path = dest_dir / "conformer3d.sdf"
    if conformer_sdf:
        _atomic_write_text(sdf_path, conformer_sdf)
        logger.info("Saved 3D conformer SDF to %s", sdf_path)
    else:
        logger.warning("No 3D/2D conformer available; writing valid empty V2000 record to SDF file")
        _atomic_write_text(sdf_path, _EMPTY_V2000_TEMPLATE.format(cid=profile["cid"]))

    dashboard_path = dest_dir / "dashboard.html"
    _atomic_write_text(dashboard_path, rendered_dashboard)
    logger.info("Generated interactive UI dashboard at %s", dashboard_path)


def run_pipeline(
    name: Optional[str] = None,
    cid: Optional[int] = None,
    smiles: Optional[str] = None,
    inchi: Optional[str] = None,
    output_dir: Optional[str] = None,
    mock: bool = False,
    brain_dir: Optional[str] = None,
) -> int:
    """
    Executes the complete chemical profiling pipeline.
    Returns 0 on success, 1 on invalid input/not found/filesystem error, 2 on network/rate-limit failure.
    """
    input_error = _validate_pipeline_inputs(name, cid, smiles, inchi, output_dir, brain_dir)
    if input_error is not None:
        logger.error("%s", input_error)
        return 1

    ensure_license_acceptance()

    try:
        with PubChemClient(mock_fallback=False) as client:
            profile, conformer_sdf = _fetch_compound_profile(client, name, cid, smiles, inchi, mock)
    except ValueError as exc:
        logger.error("Invalid argument: %s", exc)
        return 1
    except PubChemNetworkError as exc:
        logger.error(
            "PubChem network/service error (%s). Retry later or re-run with --mock for offline mode.",
            exc,
        )
        return 2

    if profile is None:
        return 1

    try:
        validate_profile_schema(profile)
    except jsonschema.ValidationError:
        return 1

    dest_dir = _resolve_output_dir(output_dir, name, profile["cid"])
    try:
        rendered_dashboard = _render_dashboard_html(profile, conformer_sdf)
        _write_primary_artifacts(dest_dir, profile, conformer_sdf, rendered_dashboard)
    except OSError as exc:
        logger.error("Failed to write pipeline artifacts to '%s': %s", dest_dir, exc)
        return 1

    if brain_dir is not None:
        brain_dest = Path(brain_dir.strip()).expanduser().resolve() / "dashboard.html"
        try:
            _atomic_write_text(brain_dest, rendered_dashboard)
            logger.info("Updated dashboard artifact at %s", brain_dest)
        except OSError as exc:
            logger.error("Failed to write --brain-dir dashboard artifact at '%s': %s", brain_dest, exc)
            return 1

    # Only update root dashboard when artifacts live inside PROJECT_ROOT/output/.
    output_root = (PROJECT_ROOT / "output").resolve()
    if dest_dir.is_relative_to(output_root):
        root_dest = PROJECT_ROOT / "dashboard.html"
        try:
            _atomic_write_text(root_dest, rendered_dashboard)
            logger.info("Updated root test dashboard at %s", root_dest)
        except OSError as exc:
            logger.warning("Failed to write root test dashboard at %s: %s", root_dest, exc)

    print_summary_report(profile, dest_dir)
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    _configure_utf8_stdio()

    parser = argparse.ArgumentParser(
        description="PubChem Unified End-to-End Profiling and UI Dashboard Pipeline",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--name", help="Common chemical name, trade name, or IUPAC nomenclature")
    group.add_argument("--cid", type=int, help="PubChem Compound ID (CID)")
    group.add_argument("--smiles", help="Canonical or isomeric SMILES representation")
    group.add_argument("--inchi", help="International Chemical Identifier string")

    parser.add_argument(
        "-o", "--output",
        help="Destination directory for profile artifacts and dashboard",
    )
    parser.add_argument(
        "--brain-dir",
        help="Path to artifact directory to emit user-facing dashboard artifact",
    )
    parser.add_argument(
        "--mock",
        action="store_true",
        help="Execute in hermetic synthetic mock mode without internet access",
    )

    args = parser.parse_args(argv)

    return run_pipeline(
        name=args.name,
        cid=args.cid,
        smiles=args.smiles,
        inchi=args.inchi,
        output_dir=args.output,
        mock=args.mock,
        brain_dir=args.brain_dir,
    )


if __name__ == "__main__":
    sys.exit(main())
