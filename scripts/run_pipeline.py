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

from pubchem_api import PROJECT_ROOT, PubChemClient, PubChemNetworkError, _configure_utf8_stdio, _safe_print

logger = logging.getLogger("run_pipeline")

LICENSE_PATH = PROJECT_ROOT / ".licenses" / "pubchem_database_visualize_LICENSE.txt"
TEMPLATE_PATH = PROJECT_ROOT / "assets" / "dashboard_template.html"
SCHEMA_PATH = PROJECT_ROOT / "assets" / "schemas" / "compound_profile_schema.json"

_DATA_PLACEHOLDER = "/* __COMPOUND_DATA_PLACEHOLDER__ */ null"
_SDF_PLACEHOLDER = "/* __CONFORMER_SDF_PLACEHOLDER__ */ null"
_PLACEHOLDER_RE = re.compile(
    f"{re.escape(_DATA_PLACEHOLDER)}|{re.escape(_SDF_PLACEHOLDER)}"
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


def _write_license_exclusive() -> None:
    with open(LICENSE_PATH, "x", encoding="utf-8") as f:
        f.write(_LICENSE_NOTICE)


def ensure_license_acceptance() -> None:
    """
    Verifies or initializes the PubChem citation and usage policy acknowledgment.
    Degrades gracefully on read-only checkouts where .licenses/ cannot be created.
    """
    try:
        try:
            _write_license_exclusive()
        except FileNotFoundError:
            LICENSE_PATH.parent.mkdir(parents=True, exist_ok=True)
            _write_license_exclusive()
        logger.info("Recorded PubChem citation and usage acknowledgment at %s", LICENSE_PATH)
    except FileExistsError:
        return
    except OSError as exc:
        logger.warning("Could not write PubChem license acknowledgment at %s: %s", LICENSE_PATH, exc)


def validate_profile_schema(profile: Dict[str, Any]) -> None:
    """
    Validates the generated profile data model against the formal JSON schema.
    Raises jsonschema.ValidationError if validation fails.
    """
    try:
        with open(SCHEMA_PATH, "r", encoding="utf-8") as f:
            schema = json.load(f)
    except (FileNotFoundError, IsADirectoryError):
        logger.warning("Schema definition not found at %s; skipping strict validation", SCHEMA_PATH)
        return

    try:
        jsonschema.validate(instance=profile, schema=schema)
        logger.info("Profile data successfully validated against compound_profile_schema.json")
    except jsonschema.ValidationError as err:
        logger.error("Profile schema validation failed: %s", err.message)
        raise


def _safe_js_json(obj: Any) -> str:
    """Serialize JSON safely for embedding inside an inline HTML <script> tag."""
    return (
        json.dumps(obj)
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _render_dashboard_html(profile: Dict[str, Any], sdf_content: Optional[str]) -> str:
    try:
        template = TEMPLATE_PATH.read_text(encoding="utf-8")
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
    output_path.write_text(_render_dashboard_html(profile, sdf_content), encoding="utf-8")
    logger.info("Generated interactive UI dashboard at %s", output_path)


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

    lines = [
        "\n================================================================================",
        f"PUBCHEM CHEMICAL PROFILING REPORT: {ident.get('iupac_name', 'Unknown')}",
        "================================================================================",
        f"PubChem CID          : {profile['cid']}",
        f"IUPAC Name           : {ident.get('iupac_name', 'N/A')}",
        f"Molecular Formula    : {ident.get('molecular_formula', 'N/A')}",
        f"Molecular Weight     : {props.get('molecular_weight', 0.0):.2f} g/mol",
        f"InChIKey             : {ident.get('inchi_key', 'N/A')}",
        f"Canonical SMILES     : {ident.get('canonical_smiles', 'N/A')}",
        "--------------------------------------------------------------------------------",
        "DRUG-LIKENESS EVALUATION",
        f"Lipinski Rule of 5   : {ro5['status']} ({ro5['violations']} violations)",
    ]
    for v in ro5.get("violation_details", []):
        lines.append(f"  - {v}")
    lines.append(f"Veber Rule           : {veber['status']} ({veber['violations']} violations)")
    for v in veber.get("violation_details", []):
        lines.append(f"  - {v}")
    lines.extend([
        (
            f"Key Descriptors      : XLogP={props.get('xlogp')}, HBD={props.get('h_bond_donors')}, "
            f"HBA={props.get('h_bond_acceptors')}, TPSA={props.get('tpsa')} A^2, RotB={props.get('rotatable_bonds')}"
        ),
        "--------------------------------------------------------------------------------",
        "GHS HAZARD & SAFETY CLASSIFICATION",
        f"Signal Word          : {safety.get('signal_word', 'NOT_CLASSIFIED')}",
    ])
    if safety.get("hazard_statements"):
        lines.append("Hazard Statements    :")
        for h in safety["hazard_statements"][:5]:
            lines.append(f"  - {h['code']}: {h['statement']}")
    else:
        lines.append("Hazard Statements    : No mandatory classifications filed")

    targets_str = ", ".join(pharm.get("targets", [])) if pharm.get("targets") else "None documented"
    lines.extend([
        "--------------------------------------------------------------------------------",
        "CLINICAL PHARMACOLOGY & TARGETS",
        f"Approved Indications : {pharm.get('indications', 'N/A')}",
        f"Mechanism of Action  : {pharm.get('mechanism_of_action', 'N/A')}",
        f"Biological Targets   : {targets_str}",
        "--------------------------------------------------------------------------------",
        "BIOASSAYS & ANALOG CONCORDANCE",
        f"Assay Screens        : Tested={assays.get('total_tested', 0)} | Active Hits={assays.get('total_active', 0)}",
    ])
    if analogs:
        analogs_str = ", ".join(
            f"{a.get('iupac_name', 'CID-' + str(a.get('cid')))} ({int(a.get('similarity_score', 0) * 100)}%)"
            for a in analogs[:3]
        )
        lines.append(f"Top 2D Analogs       : {analogs_str}")
    else:
        lines.append("Top 2D Analogs       : None identified above threshold")
    lines.extend([
        "--------------------------------------------------------------------------------",
        "GENERATED ARTIFACTS",
        f"1. Structured Profile: {output_dir / 'compound_profile.json'}",
        f"2. 3D Conformer SDF  : {output_dir / 'conformer3d.sdf'}",
        f"3. UI Dashboard      : {output_dir / 'dashboard.html'}",
        "================================================================================\n",
    ])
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
    if name is not None:
        query = name.strip()
        logger.info("Resolving chemical name: '%s'", query)
        return query, client.resolve(name=query, mock=mock)
    if smiles is not None:
        query = smiles.strip()
        logger.info("Resolving SMILES string: '%s'", query)
        return query, client.resolve(smiles=query, mock=mock)
    query = inchi.strip() if inchi is not None else ""
    logger.info("Resolving InChI string: '%s'", query)
    return query, client.resolve(inchi=query, mock=mock)


def _resolve_output_dir(output_dir: Optional[str], name: Optional[str], resolved_cid: int) -> Path:
    if output_dir is not None:
        return Path(output_dir.strip()).resolve()
    raw_slug = "".join(c if c.isalnum() else "_" for c in (name or str(resolved_cid))).strip("_")
    return (PROJECT_ROOT / "output" / (raw_slug or f"cid_{resolved_cid}")).resolve()


def _write_optional_dashboard(rendered_html: str, dest_path: Path, label: str) -> None:
    try:
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        dest_path.write_text(rendered_html, encoding="utf-8")
        logger.info("Updated %s at %s", label, dest_path)
    except OSError as exc:
        logger.warning("Failed to write %s at %s: %s", label, dest_path, exc)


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
            query_str, resolved_cid = _resolve_target_cid(client, name, cid, smiles, inchi, mock)
            if resolved_cid is None:
                logger.error("Unable to resolve query '%s' to a valid PubChem CID", query_str)
                return 1

            logger.info("Successfully established canonical CID: %d", resolved_cid)
            logger.info("Fetching computed physicochemical properties for CID %d...", resolved_cid)
            prop_data = client.get_properties(resolved_cid, mock=mock)
            if not prop_data:
                logger.error("Failed to retrieve physicochemical properties for CID %d", resolved_cid)
                return 1

            logger.info("Extracting GHS hazard safety classifications...")
            safety_data = client.get_safety(resolved_cid, mock=mock)

            logger.info("Retrieving clinical pharmacology, indications, and targets...")
            pharm_data = client.get_pharmacology(resolved_cid, mock=mock)

            logger.info("Acquiring 3D molecular conformer coordinates...")
            conformer_sdf, has_3d = client.get_conformer_3d_with_flag(resolved_cid, mock=mock)

            logger.info("Querying PubChem BioAssay activity screening data...")
            assay_data = client.get_bioassays(resolved_cid, active_only=True, max_records=5, mock=mock)

            logger.info("Searching for 2D structural analogs...")
            analogs = client.get_similarity_analogs(
                cid=resolved_cid,
                smiles=prop_data.get("canonical_smiles"),
                threshold=85,
                max_records=5,
                mock=mock,
            )
    except ValueError as exc:
        logger.error("Invalid argument: %s", exc)
        return 1
    except PubChemNetworkError as exc:
        logger.error(
            "PubChem network/service error (%s). Retry later or re-run with --mock for offline mode.",
            exc,
        )
        return 2

    logger.info("Calculating Lipinski Rule of 5 and Veber drug-likeness rules...")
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
        "drug_likeness": {
            "lipinski_rule_of_five": PubChemClient.evaluate_lipinski(props),
            "veber_rule": PubChemClient.evaluate_veber(props),
        },
        "safety": safety_data,
        "pharmacology": pharm_data,
        "bioassays": assay_data,
        "analogs": analogs,
        "has_3d_conformer": has_3d,
    }

    try:
        validate_profile_schema(profile)
    except jsonschema.ValidationError:
        return 1

    dest_dir = _resolve_output_dir(output_dir, name, resolved_cid)
    try:
        dest_dir.mkdir(parents=True, exist_ok=True)
        rendered_dashboard = _render_dashboard_html(profile, conformer_sdf)

        profile_json_path = dest_dir / "compound_profile.json"
        with open(profile_json_path, "w", encoding="utf-8") as f:
            json.dump(profile, f, indent=2)
        logger.info("Saved compound profile to %s", profile_json_path)

        sdf_path = dest_dir / "conformer3d.sdf"
        if conformer_sdf:
            sdf_path.write_text(conformer_sdf, encoding="utf-8")
            logger.info("Saved 3D conformer SDF to %s", sdf_path)
        else:
            logger.warning("No 3D/2D conformer available; writing valid empty V2000 record to SDF file")
            sdf_path.write_text(_EMPTY_V2000_TEMPLATE.format(cid=resolved_cid), encoding="utf-8")

        dashboard_path = dest_dir / "dashboard.html"
        dashboard_path.write_text(rendered_dashboard, encoding="utf-8")
        logger.info("Generated interactive UI dashboard at %s", dashboard_path)
    except OSError as exc:
        logger.error("Failed to write pipeline artifacts to '%s': %s", dest_dir, exc)
        return 1

    if brain_dir is not None:
        brain_dest = Path(brain_dir.strip()).resolve() / "dashboard.html"
        _write_optional_dashboard(rendered_dashboard, brain_dest, "dashboard artifact")

    # Only update root dashboard when running with default output or inside PROJECT_ROOT/output/.
    output_root = (PROJECT_ROOT / "output").resolve()
    if output_dir is None or dest_dir.is_relative_to(output_root):
        _write_optional_dashboard(rendered_dashboard, PROJECT_ROOT / "dashboard.html", "root test dashboard")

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
