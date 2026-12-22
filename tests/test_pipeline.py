"""
Integration Tests for Unified Profiling Pipeline
Tests end-to-end execution, file generation, JSON schema conformance,
CLI validation, fail-closed network exit codes, path-prefix safety,
cp1252 stdio resilience, and valid empty V2000 SDF output.
"""

import io
import json
from pathlib import Path
import sys
from unittest.mock import MagicMock

import jsonschema
import pytest

from pubchem_api import PubChemClient, PubChemNetworkError, PubChemRateLimitError
import run_pipeline
from run_pipeline import print_summary_report, run_pipeline as execute_pipeline, validate_profile_schema


def test_pipeline_execution_mock_by_name(tmp_path: Path):
    out_dir = tmp_path / "aspirin_test"
    code = execute_pipeline(name="aspirin", output_dir=str(out_dir), mock=True)
    assert code == 0

    profile_file = out_dir / "compound_profile.json"
    sdf_file = out_dir / "conformer3d.sdf"
    dash_file = out_dir / "dashboard.html"

    assert profile_file.is_file()
    assert sdf_file.is_file()
    assert dash_file.is_file()

    with open(profile_file, "r", encoding="utf-8") as f:
        profile = json.load(f)

    validate_profile_schema(profile)
    assert profile["cid"] == 2244
    assert profile["identifiers"]["molecular_formula"] == "C9H8O4"
    assert profile["drug_likeness"]["lipinski_rule_of_five"]["status"] == "COMPLIANT"
    assert profile["has_3d_conformer"] is True


def test_pipeline_execution_mock_by_cid(tmp_path: Path):
    out_dir = tmp_path / "imatinib_test"
    code = execute_pipeline(cid=5291, output_dir=str(out_dir), mock=True)
    assert code == 0

    profile_file = out_dir / "compound_profile.json"
    assert profile_file.is_file()

    with open(profile_file, "r", encoding="utf-8") as f:
        profile = json.load(f)

    validate_profile_schema(profile)
    assert profile["cid"] == 5291
    assert "imatinib" in profile["identifiers"]["iupac_name"].lower() or "piperazin" in profile["identifiers"]["iupac_name"].lower()


def test_pipeline_execution_mock_by_smiles(tmp_path: Path):
    out_dir = tmp_path / "caffeine_smiles"
    code = execute_pipeline(smiles="CN1C=NC2=C1C(=O)N(C(=O)N2C)C", output_dir=str(out_dir), mock=True)
    assert code == 0

    profile_file = out_dir / "compound_profile.json"
    assert profile_file.is_file()

    with open(profile_file, "r", encoding="utf-8") as f:
        profile = json.load(f)

    validate_profile_schema(profile)
    assert profile["cid"] == 2519


def test_pipeline_no_criteria():
    code = execute_pipeline(mock=True)
    assert code == 1


def test_pipeline_invalid_name(tmp_path: Path):
    out_dir = tmp_path / "invalid_name"
    code = execute_pipeline(name="unknown_non_existent_chemical_abc999", output_dir=str(out_dir), mock=True)
    assert code == 1


def test_pipeline_missing_3d_conformer_graceful(tmp_path: Path):
    out_dir = tmp_path / "no_3d_test"
    code = execute_pipeline(cid=77777777, output_dir=str(out_dir), mock=True)
    assert code == 0

    profile_file = out_dir / "compound_profile.json"
    sdf_file = out_dir / "conformer3d.sdf"
    dash_file = out_dir / "dashboard.html"

    assert profile_file.is_file()
    assert sdf_file.is_file()
    assert dash_file.is_file()

    # Missing conformer SDF must be a valid empty V2000 record, not starting with $$$$
    sdf_text = sdf_file.read_text(encoding="utf-8")
    assert not sdf_text.startswith("$$$$")
    assert "V2000" in sdf_text
    assert "M  END\n$$$$\n" in sdf_text

    with open(profile_file, "r", encoding="utf-8") as f:
        profile = json.load(f)
    validate_profile_schema(profile)
    assert profile["has_3d_conformer"] is False


def test_pipeline_cli_boundary_validation(tmp_path: Path):
    assert execute_pipeline(cid=0, output_dir=str(tmp_path / "c0"), mock=True) == 1
    assert execute_pipeline(cid=-5, output_dir=str(tmp_path / "cneg"), mock=True) == 1
    assert execute_pipeline(name="   ", output_dir=str(tmp_path / "ws"), mock=True) == 1
    assert execute_pipeline(smiles="   ", output_dir=str(tmp_path / "ws2"), mock=True) == 1
    assert execute_pipeline(inchi="not-an-inchi", output_dir=str(tmp_path / "bad_inchi"), mock=True) == 1
    assert execute_pipeline(name="aspirin", cid=2244, output_dir=str(tmp_path / "both"), mock=True) == 1
    assert execute_pipeline(name="aspirin", output_dir="", mock=True) == 1
    assert execute_pipeline(name="aspirin", output_dir="   ", mock=True) == 1

    # Existing regular file passed as --output fails closed with exit 1
    blocker = tmp_path / "not_a_dir"
    blocker.write_text("file", encoding="utf-8")
    assert execute_pipeline(name="aspirin", output_dir=str(blocker), mock=True) == 1


def test_pipeline_live_network_failure_returns_exit_2(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    monkeypatch.setattr(
        PubChemClient,
        "resolve",
        MagicMock(side_effect=PubChemNetworkError("DNS unreachable")),
    )
    assert execute_pipeline(name="aspirin", output_dir=str(tmp_path / "net_fail"), mock=False) == 2

    monkeypatch.setattr(
        PubChemClient,
        "resolve",
        MagicMock(side_effect=PubChemRateLimitError("HTTP 429")),
    )
    assert execute_pipeline(name="aspirin", output_dir=str(tmp_path / "rl_fail"), mock=False) == 2


def test_pipeline_schema_validation_fails_closed_and_accepts_zero_and_null():
    invalid_profile = {"cid": 0}
    with pytest.raises(jsonschema.ValidationError):
        validate_profile_schema(invalid_profile)

    valid_zero_null_profile = {
        "cid": 962,
        "identifiers": {
            "iupac_name": "oxidane",
            "canonical_smiles": "O",
            "isomeric_smiles": "O",
            "molecular_formula": "H2O",
            "inchi": "InChI=1S/H2O/h1H2",
            "inchi_key": "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
            "query_input": "water",
        },
        "properties": {
            "molecular_weight": 18.015,
            "xlogp": None,
            "h_bond_donors": 1,
            "h_bond_acceptors": 1,
            "tpsa": 1.0,
            "rotatable_bonds": 0,
            "heavy_atoms": 1,
            "exact_mass": None,
            "complexity": 0.0,
        },
        "drug_likeness": {
            "lipinski_rule_of_five": {
                "compliant": True,
                "violations": 0,
                "violation_details": [],
                "status": "COMPLIANT",
            },
            "veber_rule": {
                "compliant": True,
                "violations": 0,
                "violation_details": [],
                "status": "COMPLIANT",
            },
        },
        "safety": {
            "signal_word": "NOT_CLASSIFIED",
            "hazard_statements": [],
            "precautionary_statements": [],
            "pictograms": [],
        },
        "pharmacology": {
            "indications": "None",
            "mechanism_of_action": "None",
            "targets": [],
        },
        "bioassays": {
            "total_tested": 0,
            "total_active": 0,
            "active_assays": [],
        },
        "analogs": [],
        "has_3d_conformer": False,
    }
    validate_profile_schema(valid_zero_null_profile)


def test_pipeline_output_other_prefix_does_not_overwrite_root_dashboard(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
):
    fake_root = tmp_path / "repo"
    (fake_root / "output").mkdir(parents=True)
    root_dash = fake_root / "dashboard.html"
    root_dash.write_text("SENTINEL_ROOT_DASHBOARD", encoding="utf-8")

    monkeypatch.setattr(run_pipeline, "PROJECT_ROOT", fake_root)
    sibling_dir = fake_root / "output_other"

    code = execute_pipeline(name="aspirin", output_dir=str(sibling_dir), mock=True)
    assert code == 0
    assert (sibling_dir / "dashboard.html").is_file()
    assert root_dash.read_text(encoding="utf-8") == "SENTINEL_ROOT_DASHBOARD"


def test_print_summary_report_cp1252_stdio_safe(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    profile = {
        "cid": 14985,
        "identifiers": {
            "iupac_name": "α-tocopherol (≥95%, μM range)",
            "canonical_smiles": "C/C=C\\C",
            "molecular_formula": "C29H50O2",
            "inchi_key": "GVJHHUAWPYXKBD-IEOSBIPSA-N",
        },
        "properties": {
            "molecular_weight": 430.7,
            "xlogp": 10.7,
            "h_bond_donors": 1,
            "h_bond_acceptors": 2,
            "tpsa": 29.5,
            "rotatable_bonds": 12,
        },
        "drug_likeness": {
            "lipinski_rule_of_five": {"status": "BORDERLINE", "violations": 1, "violation_details": []},
            "veber_rule": {"status": "VIOLATION", "violations": 1, "violation_details": ["TPSA ≥ 140 Å²"]},
        },
        "safety": {"signal_word": "NOT_CLASSIFIED", "hazard_statements": []},
        "pharmacology": {
            "indications": "Modulates TNF-α signaling",
            "mechanism_of_action": "Antioxidant activity (IC50 ≤ 1 μM)",
            "targets": ["TNF-α"],
        },
        "bioassays": {"total_tested": 1, "total_active": 1},
        "analogs": [],
    }

    raw_buf = io.BytesIO()
    cp1252_stdout = io.TextIOWrapper(raw_buf, encoding="cp1252", errors="strict")
    monkeypatch.setattr(sys, "stdout", cp1252_stdout)

    print_summary_report(profile, tmp_path)
    cp1252_stdout.flush()
    rendered = raw_buf.getvalue().decode("cp1252")
    assert "PUBCHEM CHEMICAL PROFILING REPORT" in rendered
    assert "tocopherol" in rendered


def test_pipeline_explicit_brain_dir_fails_closed(tmp_path: Path):
    out_dir = tmp_path / "aspirin_ok"
    brain_blocker = tmp_path / "not_a_dir"
    brain_blocker.write_text("file", encoding="utf-8")

    # Explicit --brain-dir pointing to a regular file must fail closed with exit 1
    code = execute_pipeline(
        name="aspirin",
        output_dir=str(out_dir),
        brain_dir=str(brain_blocker),
        mock=True,
    )
    assert code == 1

    # Valid --brain-dir succeeds and writes dashboard.html
    valid_brain = tmp_path / "brain_out"
    code_ok = execute_pipeline(
        name="aspirin",
        output_dir=str(out_dir),
        brain_dir=str(valid_brain),
        mock=True,
    )
    assert code_ok == 0
    assert (valid_brain / "dashboard.html").is_file()


def test_print_summary_report_handles_none_mw_and_analog_rounding(capsys: pytest.CaptureFixture[str], tmp_path: Path):
    profile = {
        "cid": 123,
        "identifiers": {"iupac_name": "edge-compound"},
        "properties": {"molecular_weight": None},
        "drug_likeness": {
            "lipinski_rule_of_five": {"status": "COMPLIANT", "violations": 0, "violation_details": []},
            "veber_rule": {"status": "COMPLIANT", "violations": 0, "violation_details": []},
        },
        "safety": {"signal_word": "NOT_CLASSIFIED", "hazard_statements": []},
        "pharmacology": {"indications": "None", "mechanism_of_action": "None", "targets": []},
        "bioassays": {"total_tested": 0, "total_active": 0},
        "analogs": [
            {"cid": 1, "iupac_name": "analog-none", "similarity_score": None},
            {"cid": 2, "iupac_name": "analog-57", "similarity_score": 0.57},
        ],
    }
    print_summary_report(profile, tmp_path)
    out = capsys.readouterr().out
    assert "Molecular Weight     : N/A" in out
    assert "analog-none (0%)" in out
    assert "analog-57 (57%)" in out


def test_resolve_output_dir_guards_windows_reserved_and_long_names(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    monkeypatch.setattr(run_pipeline, "PROJECT_ROOT", tmp_path)
    assert run_pipeline._resolve_output_dir(None, "CON", 2244).name == "cid_2244"
    long_slug = run_pipeline._resolve_output_dir(None, "a" * 200, 2244).name
    assert len(long_slug) <= 80


def test_print_summary_report_strips_ansi_and_control_characters(
    capsys: pytest.CaptureFixture[str], tmp_path: Path
):
    profile = {
        "cid": 2244,
        "identifiers": {
            "iupac_name": "\x1b[31mAspirin\x1b[0m\r\nSignal Word          : NOT_CLASSIFIED",
            "canonical_smiles": "CC(=O)O\x00\x07",
            "molecular_formula": "C9H8O4\x9b32m",
            "inchi_key": "BSYN\x1b]8;;https://evil.example\x1b\\KEY\x1b]8;;\x1b\\",
        },
        "properties": {"molecular_weight": 180.16, "xlogp": 1.2},
        "drug_likeness": {
            "lipinski_rule_of_five": {
                "status": "COMPLIANT\x1b[2J",
                "violations": 0,
                "violation_details": ["detail\x1b]52;c;cHdu\x07clean"],
            },
            "veber_rule": {"status": "COMPLIANT", "violations": 0, "violation_details": []},
        },
        "safety": {
            "signal_word": "\x1b[1;31mDANGER\x1b[0m",
            "hazard_statements": [
                {"code": "H302\x1b[0m", "statement": "Harmful\r\nFake Line\x1b]52;c;ZGF0YQ==\x07"},
            ],
        },
        "pharmacology": {
            "indications": "Pain\trelief\x7f\x1b7\x1b8\x1b=\x1b#8\x1b(0",
            "mechanism_of_action": "COX\x85inhibition\u202e\u2066\u2069\u200f\u061c",
            "targets": ["\x1b[33mPTGS1\x1b[0m", "PTGS2\nInjected", "\x1b]52;c;cHdu\x1b[31mPTGS3"],
        },
        "bioassays": {"total_tested": 10, "total_active": 2},
        "analogs": [
            {"cid": 338, "iupac_name": "\x1b[31msalicylic acid\x1b[0m\r\nspoof", "similarity_score": 0.9},
            {"cid": 999, "iupac_name": "\x1b[31m\x1b[0m", "similarity_score": 0.85},
            {"cid": 1000, "iupac_name": "\x1bPsecret\x1b[0mbenign", "similarity_score": 0.8},
        ],
    }

    print_summary_report(profile, tmp_path)
    out = capsys.readouterr().out

    assert "\x1b" not in out
    assert "\x9b" not in out
    assert "\x00" not in out
    assert "\x07" not in out
    assert "\x7f" not in out
    assert "\x85" not in out
    assert "\r" not in out
    for bidi in ("\u202e", "\u2066", "\u2069", "\u200f", "\u061c"):
        assert bidi not in out
    assert "cHdu" not in out
    assert "secret" not in out
    assert "ZGF0YQ==" not in out
    assert "evil.example" not in out
    assert "Signal Word          : DANGER" in out
    assert "  - H302: Harmful Fake Line" in out
    assert "Biological Targets   : PTGS1, PTGS2 Injected, PTGS3" in out
    assert "salicylic acid spoof (90%), CID-999 (85%), benign (80%)" in out
    assert "detailclean" in out
    assert "Approved Indications : Pain relief\n" in out
    assert "Mechanism of Action  : COXinhibition\n" in out
    # Newline spoofing inside IUPAC name must stay on the IUPAC line, never creating a fake Signal Word line
    signal_lines = [line for line in out.splitlines() if line.startswith("Signal Word")]
    assert signal_lines == ["Signal Word          : DANGER"]

    # Repeated C1 introducers must run in linear time without ReDoS backtracking
    assert run_pipeline._sanitize_terminal_text("\x9d" * 5000 + "\x1bX") == ""
    assert run_pipeline._sanitize_terminal_text("\x90" * 5000 + "\x1b") == ""
