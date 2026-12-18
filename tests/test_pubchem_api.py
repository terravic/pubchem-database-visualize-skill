"""
Unit Tests for PubChem API Client & Chemical Descriptors
Tests resolver, HTTP quoting/retries/redirects, fail-closed network errors,
property/GHS/pharmacology/assay/similarity parsers, Lipinski/Veber rules,
rate limiting, mock isolation, and CLI validation.
"""

from pathlib import Path
import threading
from unittest.mock import MagicMock

import pytest
import requests

import pubchem_api
from pubchem_api import (
    PubChemClient,
    PubChemNetworkError,
    PubChemRateLimitError,
    RateLimiter,
    is_sdf_3d,
)


def _mock_response(status_code: int = 200, json_data=None, text: str = "", headers=None) -> MagicMock:
    resp = MagicMock(spec=requests.Response)
    resp.status_code = status_code
    resp.text = text
    resp.headers = headers or {}
    if isinstance(json_data, Exception):
        resp.json.side_effect = json_data
    else:
        resp.json.return_value = json_data
    return resp


def test_rate_limiter_interval():
    limiter = RateLimiter(max_per_sec=10.0)
    assert limiter.min_interval == 0.1
    limiter.wait()
    assert limiter.last_request_time > 0.0


def test_rate_limiter_rejects_non_positive():
    with pytest.raises(ValueError):
        RateLimiter(max_per_sec=0)
    with pytest.raises(ValueError):
        RateLimiter(max_per_sec=-1.0)
    with pytest.raises(ValueError):
        RateLimiter(window_sec=0)
    with pytest.raises(ValueError):
        RateLimiter(max_per_window=0)


def test_rate_limiter_thread_safe_and_rolling_window():
    limiter = RateLimiter(max_per_sec=1000.0, window_sec=0.05, max_per_window=4)
    errors = []

    def worker():
        try:
            limiter.wait()
        except Exception as exc:
            errors.append(exc)

    threads = [threading.Thread(target=worker) for _ in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors
    assert len(limiter._timestamps) == 4


def test_resolve_mock_by_name(mock_client: PubChemClient):
    cid = mock_client.resolve(name="aspirin", mock=True)
    assert cid == 2244

    cid_alt = mock_client.resolve(name="acetylsalicylic acid", mock=True)
    assert cid_alt == 2244


def test_resolve_mock_by_smiles(mock_client: PubChemClient):
    smiles = "CC(=O)OC1=CC=CC=C1C(=O)O"
    cid = mock_client.resolve(smiles=smiles, mock=True)
    assert cid == 2244

    # SMILES is case-sensitive (aromatic 'c' != aliphatic 'C')
    assert mock_client.resolve(smiles=smiles.lower(), mock=True) is None


def test_resolve_mock_by_inchi(mock_client: PubChemClient):
    inchi = "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)"
    cid = mock_client.resolve(inchi=inchi, mock=True)
    assert cid == 2244


def test_resolve_mock_non_existent(mock_client: PubChemClient):
    cid = mock_client.resolve(name="completely_unknown_molecule_xyz123", mock=True)
    assert cid is None


def test_get_properties_mock_aspirin(mock_client: PubChemClient):
    data = mock_client.get_properties(2244, mock=True)
    assert data is not None
    assert data["cid"] == 2244
    assert data["iupac_name"] == "2-acetyloxybenzoic acid"
    assert data["molecular_formula"] == "C9H8O4"

    props = data["properties"]
    assert props["molecular_weight"] == 180.16
    assert props["xlogp"] == 1.2
    assert props["h_bond_donors"] == 1
    assert props["h_bond_acceptors"] == 4
    assert props["tpsa"] == 63.6
    assert props["rotatable_bonds"] == 2


def test_mock_cache_mutation_isolation(mock_client: PubChemClient):
    first = mock_client.get_properties(2244, mock=True)
    assert first is not None
    first["properties"]["molecular_weight"] = 99999.0

    second = mock_client.get_properties(2244, mock=True)
    assert second is not None
    assert second["properties"]["molecular_weight"] == 180.16


def test_lipinski_evaluation_compliant():
    props = {
        "molecular_weight": 180.16,
        "xlogp": 1.2,
        "h_bond_donors": 1,
        "h_bond_acceptors": 4,
    }
    eval_result = PubChemClient.evaluate_lipinski(props)
    assert eval_result["compliant"] is True
    assert eval_result["violations"] == 0
    assert eval_result["status"] == "COMPLIANT"
    assert len(eval_result["violation_details"]) == 0


def test_lipinski_evaluation_borderline():
    props = {
        "molecular_weight": 520.0,
        "xlogp": 3.0,
        "h_bond_donors": 2,
        "h_bond_acceptors": 6,
    }
    eval_result = PubChemClient.evaluate_lipinski(props)
    assert eval_result["compliant"] is True
    assert eval_result["violations"] == 1
    assert eval_result["status"] == "BORDERLINE"
    assert len(eval_result["violation_details"]) == 1


def test_lipinski_evaluation_violation():
    props = {
        "molecular_weight": 558.6,
        "xlogp": 5.7,
        "h_bond_donors": 4,
        "h_bond_acceptors": 5,
    }
    eval_result = PubChemClient.evaluate_lipinski(props)
    assert eval_result["compliant"] is False
    assert eval_result["violations"] == 2
    assert eval_result["status"] == "VIOLATION"
    assert len(eval_result["violation_details"]) == 2


def test_lipinski_and_veber_handle_explicit_none():
    props = {
        "molecular_weight": None,
        "xlogp": None,
        "h_bond_donors": None,
        "h_bond_acceptors": None,
        "rotatable_bonds": None,
        "tpsa": None,
    }
    assert PubChemClient.evaluate_lipinski(props)["status"] == "COMPLIANT"
    assert PubChemClient.evaluate_veber(props)["status"] == "COMPLIANT"


def test_veber_evaluation():
    props_good = {"rotatable_bonds": 2, "tpsa": 63.6}
    res_good = PubChemClient.evaluate_veber(props_good)
    assert res_good["compliant"] is True
    assert res_good["status"] == "COMPLIANT"

    props_bad = {"rotatable_bonds": 12, "tpsa": 150.0}
    res_bad = PubChemClient.evaluate_veber(props_bad)
    assert res_bad["compliant"] is False
    assert res_bad["violations"] == 2
    assert res_bad["status"] == "VIOLATION"


def test_get_safety_mock(mock_client: PubChemClient):
    safety = mock_client.get_safety(2244, mock=True)
    assert safety["signal_word"] == "WARNING"
    assert len(safety["hazard_statements"]) >= 1
    assert any(h["code"] == "H302" for h in safety["hazard_statements"])
    assert "GHS07-harmful" in safety["pictograms"]

    benign = mock_client.get_safety(88888888, mock=True)
    assert benign["signal_word"] == "NOT_CLASSIFIED"
    assert len(benign["hazard_statements"]) == 0


def test_get_pharmacology_mock(mock_client: PubChemClient):
    pharm = mock_client.get_pharmacology(5291, mock=True)
    assert "leukemia" in pharm["indications"].lower()
    assert "tyrosine kinase" in pharm["mechanism_of_action"].lower()
    assert len(pharm["targets"]) > 0


def test_get_conformer_3d_mock(mock_client: PubChemClient):
    sdf = mock_client.get_conformer_3d(2244, mock=True)
    assert sdf is not None
    assert "2244" in sdf
    assert "V2000" in sdf
    assert "$$$$" in sdf

    no_3d = mock_client.get_conformer_3d(77777777, mock=True)
    assert no_3d is None


def test_get_bioassays_mock(mock_client: PubChemClient):
    assays = mock_client.get_bioassays(2244, mock=True)
    assert assays["total_tested"] == 1420
    assert assays["total_active"] == 18
    assert len(assays["active_assays"]) == 3


def test_get_similarity_analogs_mock(mock_client: PubChemClient):
    analogs = mock_client.get_similarity_analogs(cid=2244, mock=True)
    assert len(analogs) == 3
    assert analogs[0]["iupac_name"] == "salicylic acid"
    assert analogs[0]["similarity_score"] >= 0.85


# --- Regression tests for live HTTP, fail-closed, quoting, retries, parsers, CLI ---


def test_client_defaults_fail_closed_and_https_only_post_retries():
    with PubChemClient() as client:
        assert client.mock_fallback is False
        assert "https://" in client.session.adapters
        assert "http://" not in client.session.adapters

        adapter = client.session.adapters["https://"]
        retries = adapter.max_retries
        assert "POST" in retries.allowed_methods
        assert "GET" in retries.allowed_methods
        assert 429 in retries.status_forcelist
        assert 503 in retries.status_forcelist


def test_resolve_url_quoting_and_ez_smiles_post(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    get_calls = []
    post_calls = []

    def fake_get(url, **kwargs):
        get_calls.append((url, kwargs))
        return _mock_response(200, {"IdentifierList": {"CID": [2244]}})

    def fake_post(url, **kwargs):
        post_calls.append((url, kwargs))
        return _mock_response(200, {"IdentifierList": {"CID": [62695]}})

    monkeypatch.setattr(live_client.session, "get", fake_get)
    monkeypatch.setattr(live_client.session, "post", fake_post)

    # Path traversal slash must be percent-encoded (%2F), not left as '/'
    assert live_client.resolve(name="../properties/1") == 2244
    assert "..%2Fproperties%2F1" in get_calls[0][0]
    assert "/../" not in get_calls[0][0]
    assert get_calls[0][1]["allow_redirects"] is False

    # E/Z SMILES with '/' must use HTTP POST body
    assert live_client.resolve(smiles="C/C=C/C") == 62695
    assert post_calls[0][0].endswith("/compound/smiles/cids/JSON")
    assert post_calls[0][1]["data"] == {"smiles": "C/C=C/C"}


def test_cross_host_redirect_rejected(live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(
        live_client.session,
        "get",
        lambda url, **kwargs: _mock_response(302, headers={"Location": "https://evil.example.com/pwn"}),
    )

    with pytest.raises(PubChemNetworkError, match="Disallowed request target"):
        live_client.resolve(name="aspirin")


def test_live_mode_network_and_rate_limit_fail_closed(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(
        live_client.session,
        "get",
        MagicMock(side_effect=requests.ConnectionError("offline")),
    )

    # Known mock compound (aspirin / 2244) must NOT silently return mock data in live mode
    with pytest.raises(PubChemNetworkError):
        live_client.resolve(name="aspirin")
    with pytest.raises(PubChemNetworkError):
        live_client.get_properties(2244)
    with pytest.raises(PubChemNetworkError):
        live_client.get_safety(2244)
    with pytest.raises(PubChemNetworkError):
        live_client.get_pharmacology(2244)
    with pytest.raises(PubChemNetworkError):
        live_client.get_conformer_3d(2244)
    with pytest.raises(PubChemNetworkError):
        live_client.get_bioassays(2244)
    with pytest.raises(PubChemNetworkError):
        live_client.get_similarity_analogs(cid=2244)

    # HTTP 429 raises PubChemRateLimitError
    monkeypatch.setattr(live_client.session, "get", lambda url, **kwargs: _mock_response(429))
    with pytest.raises(PubChemRateLimitError):
        live_client.resolve(name="aspirin")


def test_get_properties_preserves_zero_values_and_handles_malformed_json(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(
        live_client.session,
        "get",
        lambda url, **kwargs: _mock_response(
            200,
            {
                "PropertyTable": {
                    "Properties": [
                        {
                            "MolecularFormula": "H2O",
                            "MolecularWeight": 18.015,
                            "CanonicalSMILES": "O",
                            "IsomericSMILES": "O",
                            "InChI": "InChI=1S/H2O/h1H2",
                            "InChIKey": "XLYOFNOQVPJJNP-UHFFFAOYSA-N",
                            "IUPACName": "oxidane",
                            "XLogP": None,
                            "ExactMass": 0.0,
                            "TPSA": 1.0,
                            "Complexity": 0,
                            "HBondDonorCount": 1,
                            "HBondAcceptorCount": 1,
                            "RotatableBondCount": 0,
                            "HeavyAtomCount": 1,
                        }
                    ]
                }
            },
        ),
    )

    result = live_client.get_properties(962)
    assert result is not None
    assert result["properties"]["complexity"] == 0.0
    assert result["properties"]["exact_mass"] == 0.0
    assert result["properties"]["xlogp"] is None

    # Non-object JSON ([]) must not crash with AttributeError
    monkeypatch.setattr(live_client.session, "get", lambda url, **kwargs: _mock_response(200, []))
    assert live_client.get_properties(962) is None


def test_live_pharmacology_parses_targets_and_no_silent_mock_on_404(monkeypatch: pytest.MonkeyPatch):
    with PubChemClient(mock_fallback=True) as client:
        monkeypatch.setattr(client.rate_limiter, "wait", lambda: None)

        pug_view_payload = {
            "Record": {
                "Section": [
                    {
                        "TOCHeading": "Pharmacology and Biochemistry",
                        "Section": [
                            {
                                "TOCHeading": "Mechanism of Action",
                                "Information": [
                                    {"Value": {"StringWithMarkup": [{"String": "Inhibits COX-1/COX-2."}]}}
                                ],
                            },
                            {
                                "TOCHeading": "FDA Approved Indications",
                                "Information": [
                                    {"Value": {"StringWithMarkup": [{"String": "Pain and fever relief."}]}}
                                ],
                            },
                            {
                                "TOCHeading": "Biological Targets",
                                "Information": [
                                    {
                                        "Name": "Target Name",
                                        "Value": {
                                            "StringWithMarkup": [
                                                {"String": "PTGS1"},
                                                {"String": "PTGS2"},
                                            ]
                                        },
                                    }
                                ],
                            },
                        ],
                    }
                ]
            }
        }

        seen_urls = []

        def fake_get(url, **kwargs):
            seen_urls.append(url)
            return _mock_response(200, pug_view_payload)

        monkeypatch.setattr(client.session, "get", fake_get)
        pharm = client.get_pharmacology(2244)
        assert "heading=Pharmacology" in seen_urls[0]
        assert pharm["mechanism_of_action"] == "Inhibits COX-1/COX-2."
        assert pharm["indications"] == "Pain and fever relief."
        assert pharm["targets"] == ["PTGS1", "PTGS2"]

        # HTTP 404 (not a network outage) must NOT silently return mock data even if mock_fallback=True
        monkeypatch.setattr(client.session, "get", lambda url, **kwargs: _mock_response(404))
        empty_pharm = client.get_pharmacology(2244)
        assert empty_pharm["targets"] == []
        assert "COX-1" not in empty_pharm["mechanism_of_action"]


def test_live_bioassays_active_only_and_malformed_aid(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    csv_body = (
        "AID,Assay Name,Target Name,Activity Outcome,Activity Name,Activity Value [uM]\n"
        "NA,Bad AID Assay,TargetA,Active,IC50,1.5\n"
        "1002,Inactive Screen,TargetB,Inactive,,\n"
    )
    monkeypatch.setattr(live_client.session, "get", lambda url, **kwargs: _mock_response(200, text=csv_body))

    active_only = live_client.get_bioassays(2244, active_only=True, max_records=5)
    assert active_only["total_tested"] == 2
    assert active_only["total_active"] == 1
    assert len(active_only["active_assays"]) == 1
    assert active_only["active_assays"][0]["aid"] == 0

    all_assays = live_client.get_bioassays(2244, active_only=False, max_records=5)
    assert len(all_assays["active_assays"]) == 2
    assert all_assays["active_assays"][1]["aid"] == 1002
    assert all_assays["active_assays"][1]["activity"] == "Inactive"


def test_live_similarity_scores_never_below_threshold_or_negative(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    cids = list(range(100, 110))
    props = [{"CID": c, "IUPACName": f"mol-{c}", "MolecularFormula": "CH4"} for c in cids]

    def fake_get(url, **kwargs):
        if "fastsimilarity_2d" in url:
            return _mock_response(200, {"IdentifierList": {"CID": cids}})
        return _mock_response(200, {"PropertyTable": {"Properties": props}})

    monkeypatch.setattr(live_client.session, "get", fake_get)
    analogs = live_client.get_similarity_analogs(cid=2244, threshold=10, max_records=10)
    assert len(analogs) == 10
    assert all(0.10 <= a["similarity_score"] <= 1.0 for a in analogs)


def test_is_sdf_3d_and_2d_fallback_flag(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    sdf_2d_tricky = "Compound 3D title\n  -OEChem-09152621002D\n\n  0  0  0     0  0  0  0  0  0999 V2000\nM  END\n$$$$\n"
    sdf_3d_valid = "2244\n  -OEChem-09152621003D\n\n  0  0  0     0  0  0  0  0  0999 V2000\nM  END\n$$$$\n"

    assert is_sdf_3d(sdf_2d_tricky) is False
    assert is_sdf_3d(sdf_3d_valid) is True

    def fake_get(url, **kwargs):
        if "record_type=3d" in url:
            return _mock_response(404)
        return _mock_response(200, text=sdf_2d_tricky)

    monkeypatch.setattr(live_client.session, "get", fake_get)
    sdf, has_3d = live_client.get_conformer_3d_with_flag(2244)
    assert sdf == sdf_2d_tricky
    assert has_3d is False


def test_pubchem_api_cli_validation_and_exit_codes(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    # Invalid CID <= 0, empty output, out-of-range threshold/max-records
    assert pubchem_api.main(["--mock", "properties", "--cid", "0"]) == 1
    assert pubchem_api.main(["--mock", "properties", "--cid", "-5"]) == 1
    assert pubchem_api.main(["--mock", "resolve", "--name", "   "]) == 1
    assert pubchem_api.main(["--mock", "resolve", "--inchi", "bad_prefix"]) == 1
    assert pubchem_api.main(["--mock", "resolve", "--name", "aspirin", "-o", ""]) == 1
    assert pubchem_api.main(["--mock", "similarity", "--cid", "2244", "--threshold", "150"]) == 1
    assert pubchem_api.main(["--mock", "assays", "--cid", "2244", "--max-records", "0"]) == 1

    # --no-active-only flag must be accepted
    out_file = tmp_path / "assays.json"
    assert pubchem_api.main(["--mock", "assays", "--cid", "2244", "--no-active-only", "-o", str(out_file)]) == 0
    assert out_file.is_file()

    # Unwritable output path (directory as file) returns exit 1 cleanly
    assert pubchem_api.main(["--mock", "resolve", "--name", "aspirin", "-o", str(tmp_path)]) == 1

    # Network failure in live mode returns exit code 2
    monkeypatch.setattr(
        PubChemClient,
        "resolve",
        MagicMock(side_effect=PubChemNetworkError("offline")),
    )
    assert pubchem_api.main(["resolve", "--name", "aspirin"]) == 2


def test_parse_ghs_data_signal_precedence_brackets_and_caps(mock_client: PubChemClient):
    hazards = [{"String": f"H{300 + i} (99%): Hazard {i} [Category {i}]"} for i in range(12)]
    hazards.insert(0, {"String": "H299: Unclosed bracket " + "[" * 2000 + "!"})
    precautions = [{"String": " ".join(f"P{200 + i}" for i in range(12))}]
    payload = {
        "Record": {
            "Information": [
                {"Name": "Signal", "Value": {"StringWithMarkup": [{"String": "Warning"}, {"String": "Danger"}]}},
                {"Name": "GHS Hazard Statements", "Value": {"StringWithMarkup": hazards}},
                {"Name": "Precautionary Statement Codes", "Value": {"StringWithMarkup": precautions}},
                {
                    "Name": "Pictogram(s)",
                    "Value": {
                        "StringWithMarkup": [
                            {
                                "Markup": [
                                    {"Extra": "Exclamation Mark", "URL": "https://pubchem.ncbi.nlm.nih.gov/images/ghs/GHS07.svg"},
                                    {"Extra": "Exclamation Mark", "URL": "https://pubchem.ncbi.nlm.nih.gov/images/ghs/GHS07.svg"},
                                    {"Extra": "Custom Label"},
                                ]
                            }
                        ]
                    },
                },
            ]
        }
    }

    parsed = mock_client._parse_ghs_data(payload)
    assert parsed["signal_word"] == "DANGER"
    assert len(parsed["hazard_statements"]) == 10
    assert parsed["hazard_statements"][0]["code"] == "H299"
    assert parsed["hazard_statements"][0]["statement"].endswith("!")
    assert parsed["hazard_statements"][1] == {"code": "H300", "statement": "Hazard 0"}
    assert len(parsed["precautionary_statements"]) == 10
    assert parsed["pictograms"] == ["GHS07-exclamation_mark", "Custom Label"]


def test_ambient_proxy_env_stripped_by_fixture():
    import os
    from conftest import PROXY_ENV_VARS

    for var in PROXY_ENV_VARS:
        assert var not in os.environ


def test_url_validation_rejects_non_default_port_and_userinfo(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    for bad_location in (
        "https://pubchem.ncbi.nlm.nih.gov:8443/rest/pug/compound/name/aspirin/cids/JSON",
        "https://pubchem.ncbi.nlm.nih.gov:badport/rest/pug/compound/name/aspirin/cids/JSON",
        "https://user:pass@pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/aspirin/cids/JSON",
    ):
        resp = _mock_response(302, headers={"Location": bad_location})
        monkeypatch.setattr(live_client.session, "get", lambda url, _r=resp, **kwargs: _r)
        with pytest.raises(PubChemNetworkError):
            live_client.resolve(name="aspirin")
        resp.close.assert_called_once()


def test_redirect_closes_response_rate_limits_hops_and_converts_302_post_to_get(
    monkeypatch: pytest.MonkeyPatch,
):
    with PubChemClient() as client:
        wait_calls = []
        monkeypatch.setattr(client.rate_limiter, "wait", lambda: wait_calls.append(1))

        redir_resp = _mock_response(
            302, headers={"Location": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/cids/JSON"}
        )
        final_resp = _mock_response(200, {"IdentifierList": {"CID": [2244]}})
        get_calls = []

        monkeypatch.setattr(client.session, "post", lambda url, **kwargs: redir_resp)

        def fake_get(url, **kwargs):
            get_calls.append((url, kwargs))
            return final_resp

        monkeypatch.setattr(client.session, "get", fake_get)

        assert client.resolve(smiles="C/C=C/C") == 2244
        redir_resp.close.assert_called_once()
        assert len(wait_calls) == 2
        assert len(get_calls) == 1
        assert "data" not in get_calls[0][1]

        # Error responses also close underlying response handles before raising
        err_resp = _mock_response(429)
        monkeypatch.setattr(client.session, "get", lambda url, **kwargs: err_resp)
        with pytest.raises(PubChemRateLimitError):
            client.resolve(name="aspirin")
        err_resp.close.assert_called_once()


def test_non_finite_and_bool_validation():
    assert pubchem_api._safe_float("NaN") is None
    assert pubchem_api._safe_float(float("inf"), 0.0) == 0.0
    assert pubchem_api._safe_int(float("inf"), 0) == 0

    with pytest.raises(ValueError):
        RateLimiter(max_per_sec=float("nan"))
    with pytest.raises(ValueError):
        RateLimiter(window_sec=float("inf"))
    with pytest.raises(ValueError):
        RateLimiter(max_per_window=True)
    with pytest.raises(ValueError):
        PubChemClient(timeout=0)
    with pytest.raises(ValueError):
        PubChemClient(timeout=float("nan"))
    with pytest.raises(ValueError):
        PubChemClient(timeout=True)
    with PubChemClient() as client:
        with pytest.raises(ValueError):
            client.get_properties(True, mock=True)


def test_bioassays_csv_bom_blank_rows_and_ghs_multiple_brackets(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    bom_csv = (
        "\ufeffAID,Assay Name,Target Name,Activity Outcome,Activity Name,Activity Value [uM]\n"
        "555,Kinase Screen,EGFR,Active,IC50,0.4\n"
        "   ,   \n"
    )
    monkeypatch.setattr(live_client.session, "get", lambda url, **kwargs: _mock_response(200, text=bom_csv))
    assays = live_client.get_bioassays(2244)
    assert assays["total_tested"] == 1
    assert assays["total_active"] == 1
    assert assays["active_assays"][0]["aid"] == 555

    assert pubchem_api._parse_ghs_hazard("H302: Toxic [oral] [Warning Acute Tox. 4]") == (
        "H302",
        "Toxic [oral]",
    )


def test_properties_connectivity_smiles_and_analog_invalid_cid_filtered(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(
        live_client.session,
        "get",
        lambda url, **kwargs: _mock_response(
            200,
            {
                "PropertyTable": {
                    "Properties": [
                        {
                            "MolecularFormula": "C2H6O",
                            "MolecularWeight": 46.07,
                            "ConnectivitySMILES": "CCO",
                            "IUPACName": "ethanol",
                            "XLogP": "NaN",
                        }
                    ]
                }
            },
        ),
    )
    props = live_client.get_properties(702)
    assert props is not None
    assert props["canonical_smiles"] == "CCO"
    assert props["properties"]["xlogp"] is None

    # Malformed analog property row (missing/invalid CID) falls back cleanly instead of emitting CID 0
    monkeypatch.setattr(
        live_client.session,
        "get",
        lambda url, **kwargs: _mock_response(
            200, {"PropertyTable": {"Properties": [{"CID": "bad", "IUPACName": "broken"}]}}
        ),
    )
    stubs = live_client._fetch_analog_properties([338], 85)
    assert len(stubs) == 1
    assert stubs[0]["cid"] == 338


def test_cli_accepts_mock_after_subcommand_and_bom_mock_file(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
):
    out_file = tmp_path / "res.json"
    assert pubchem_api.main(["resolve", "--name", "aspirin", "--mock", "-o", f" {out_file} "]) == 0
    assert out_file.is_file()

    # UTF-8 BOM + malformed shapes in mock registry must not crash
    bom_mock = tmp_path / "bom_mocks.json"
    bom_mock.write_text(
        '\ufeff{"compounds": {"1": {"cid": 1, "names": null, "iupac_name": "testmol"}}}',
        encoding="utf-8",
    )
    monkeypatch.setattr(pubchem_api, "MOCK_DATA_PATH", bom_mock)
    with PubChemClient() as client:
        assert client.resolve(name="testmol", mock=True) == 1
