"""
Unit Tests for PubChem API Client & Chemical Descriptors
Tests resolver, HTTP quoting/retries/redirects, fail-closed network errors,
property/GHS/pharmacology/assay/similarity parsers, Lipinski/Veber rules,
rate limiting, mock isolation, and CLI validation.
"""

import errno
import inspect
import os
from pathlib import Path
import stat
import threading
from unittest.mock import MagicMock

import pytest
import requests

import pubchem_api
from pubchem_api import (
    PubChemClient,
    PubChemDisallowedTargetError,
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
        with pytest.raises(ValueError):
            client.get_similarity_analogs(cid=2244, threshold=True, mock=True)
        with pytest.raises(ValueError):
            client.get_similarity_analogs(cid=2244, threshold=85.5, mock=True)
        with pytest.raises(ValueError):
            client.get_similarity_analogs(cid=2244, max_records=True, mock=True)
        with pytest.raises(ValueError):
            client.get_bioassays(2244, max_records=True, mock=True)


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


def test_cache_file_loader_hits_invalidation_and_file_type_guards(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    calls = 0

    @pubchem_api._cache_file_loader(maxsize=4)
    def load_text(content: str) -> str:
        nonlocal calls
        calls += 1
        return content

    target = tmp_path / "data.txt"
    target.write_text("aaaa", encoding="utf-8")

    # Repeated reads of an unchanged regular file hit the cache
    assert load_text(target) == "aaaa"
    assert load_text(target) == "aaaa"
    assert calls == 1

    # Modifying file content/size invalidates the cache
    target.write_text("bbbbbb", encoding="utf-8")
    assert load_text(target) == "bbbbbb"
    assert calls == 2

    # Replacing with a different inode sharing the exact same size and mtime invalidates via (dev, ino)
    orig_st = target.stat()
    replacement = tmp_path / "replacement.txt"
    replacement.write_text("cccccc", encoding="utf-8")
    os.utime(replacement, ns=(orig_st.st_atime_ns, orig_st.st_mtime_ns))
    os.replace(replacement, target)
    assert load_text(target) == "cccccc"
    assert calls == 3

    # cache_clear() forces a reload even when the file is unchanged
    load_text.cache_clear()  # type: ignore[attr-defined]
    assert load_text(target) == "cccccc"
    assert calls == 4

    # Simulated TOCTOU: file is replaced after fast-path stat() before os.open();
    # cache must key on the opened fd's fstat, never under the stale stat() metadata.
    load_text.cache_clear()  # type: ignore[attr-defined]
    stale_st = target.stat()
    swapped = tmp_path / "swapped.txt"
    swapped.write_text("dddddd", encoding="utf-8")
    os.utime(swapped, ns=(stale_st.st_atime_ns, stale_st.st_mtime_ns))
    os.replace(swapped, target)
    real_stat = Path.stat
    did_stale_stat = False

    def fake_stat(self: Path, *args, **kwargs):
        nonlocal did_stale_stat
        if self == target and not did_stale_stat:
            did_stale_stat = True
            return stale_st
        return real_stat(self, *args, **kwargs)

    with monkeypatch.context() as mp:
        mp.setattr(Path, "stat", fake_stat)
        assert load_text(target) == "dddddd"
        assert calls == 5
        # Subsequent read sees the real stat of the swapped file and hits cache cleanly
        assert load_text(target) == "dddddd"
        assert calls == 5

    # Directory raises IsADirectoryError; missing path raises FileNotFoundError
    with pytest.raises(IsADirectoryError):
        load_text(tmp_path)
    with pytest.raises(IsADirectoryError):
        pubchem_api._read_regular_file(tmp_path)
    with pytest.raises(FileNotFoundError):
        load_text(tmp_path / "does_not_exist.txt")

    # Non-regular special file (FIFO/pipe) raises OSError(EINVAL) in both fast-path and fd open path
    if hasattr(os, "mkfifo"):
        fifo_path = tmp_path / "named_pipe"
        os.mkfifo(fifo_path)
        with pytest.raises(OSError) as exc_info:
            load_text(fifo_path)
        assert exc_info.value.errno == errno.EINVAL
        with pytest.raises(OSError) as fd_exc_info:
            pubchem_api._read_regular_file(fifo_path)
        assert fd_exc_info.value.errno == errno.EINVAL
    else:
        fake_st = os.stat_result((stat.S_IFIFO | 0o600, 1, 1, 1, 0, 0, 0, 0, 0, 0))

        def fake_fifo_stat(self: Path, *args, **kwargs):
            return fake_st if self == target else real_stat(self, *args, **kwargs)

        with monkeypatch.context() as mp:
            mp.setattr(Path, "stat", fake_fifo_stat)
            with pytest.raises(OSError) as exc_info:
                load_text(target)
            assert exc_info.value.errno == errno.EINVAL

        with monkeypatch.context() as mp:
            mp.setattr(os, "fstat", lambda fd: fake_st)
            with pytest.raises(OSError) as fd_exc_info:
                pubchem_api._read_regular_file(target)
            assert fd_exc_info.value.errno == errno.EINVAL
    assert calls == 5


def test_cache_file_loader_lru_eviction_midread_guard_and_read_error_handling(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    loaded_order: list[str] = []

    @pubchem_api._cache_file_loader(maxsize=2)
    def load_small(content: str) -> str:
        """Sample cached loader."""
        loaded_order.append(content)
        return content

    # Wrapper preserves safe metadata while reflecting the actual (path: Path) signature
    assert load_small.__name__ == "load_small"
    assert load_small.__doc__ == "Sample cached loader."
    assert not hasattr(load_small, "__wrapped__")
    assert list(inspect.signature(load_small).parameters) == ["path"]

    f1 = tmp_path / "f1.txt"
    f2 = tmp_path / "f2.txt"
    f3 = tmp_path / "f3.txt"
    f1.write_text("one", encoding="utf-8")
    f2.write_text("two", encoding="utf-8")
    f3.write_text("three", encoding="utf-8")

    assert load_small(f1) == "one"
    assert load_small(f2) == "two"
    # Accessing f1 promotes it so loading f3 evicts LRU entry f2 (not f1)
    assert load_small(f1) == "one"
    assert load_small(f3) == "three"
    assert load_small(f1) == "one"
    assert loaded_order == ["one", "two", "three"]

    # f2 was evicted, so loading it again triggers a reload
    assert load_small(f2) == "two"
    assert loaded_order == ["one", "two", "three", "two"]

    # Mid-read modification (st_before != st_after) must not poison the cache
    load_small.cache_clear()  # type: ignore[attr-defined]
    loaded_order.clear()
    st_actual = f1.stat()
    st_changed = os.stat_result((
        st_actual.st_mode,
        st_actual.st_ino,
        st_actual.st_dev,
        st_actual.st_nlink,
        st_actual.st_uid,
        st_actual.st_gid,
        st_actual.st_size + 1,
        st_actual.st_atime,
        st_actual.st_mtime,
        st_actual.st_ctime,
    ))
    with monkeypatch.context() as mp:
        mp.setattr(
            pubchem_api,
            "_read_regular_file",
            lambda path, encoding="utf-8": (st_actual, st_changed, "torn"),
        )
        assert load_small(f1) == "torn"
        assert load_small(f1) == "torn"
        assert loaded_order == ["torn", "torn"]

    # Invalid encoding raises LookupError without double-closing fd (no EBADF)
    with pytest.raises(LookupError):
        pubchem_api._read_regular_file(f1, encoding="nonexistent-encoding-xyz")

    # Original OSError from os.open is re-raised cleanly even if path.is_dir() fails
    with monkeypatch.context() as mp:
        mp.setattr(os, "open", MagicMock(side_effect=PermissionError("open denied")))
        mp.setattr(Path, "is_dir", MagicMock(side_effect=PermissionError("stat denied")))
        with pytest.raises(PermissionError, match="open denied"):
            pubchem_api._read_regular_file(f1)


def test_all_5xx_upstream_statuses_fail_closed_and_close_response(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    for status_code in (501, 507, 508, 520, 522, 524):
        err_resp = _mock_response(status_code)
        monkeypatch.setattr(live_client.session, "get", lambda url, _r=err_resp, **kwargs: _r)
        with pytest.raises(PubChemNetworkError, match=f"HTTP {status_code}"):
            live_client.get_safety(2244)
        err_resp.close.assert_called_once()


def test_malformed_redirect_location_raises_network_error_and_closes_response(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    for bad_location in ("https://[invalid/", "//bad]/path"):
        redir_resp = _mock_response(302, headers={"Location": bad_location})
        monkeypatch.setattr(live_client.session, "get", lambda url, _r=redir_resp, **kwargs: _r)
        with pytest.raises(PubChemDisallowedTargetError):
            live_client.resolve(name="aspirin")
        redir_resp.close.assert_called_once()

    # Direct malformed URL validation also raises PubChemDisallowedTargetError (not raw ValueError)
    with pytest.raises(PubChemDisallowedTargetError):
        PubChemClient._validate_url("https://[invalid/")


def test_disallowed_target_fails_closed_even_with_mock_fallback(
    monkeypatch: pytest.MonkeyPatch,
):
    with PubChemClient(mock_fallback=True) as client:
        monkeypatch.setattr(client.rate_limiter, "wait", lambda: None)
        for bad_location in (
            "https://evil.example.com/pwn",
            "http://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/JSON",
            "https://pubchem.ncbi.nlm.nih.gov:8443/rest/pug/compound/cid/2244/JSON",
            "https://user:pass@pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/JSON",
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/../secret",
            "https://[invalid/",
        ):
            resp = _mock_response(302, headers={"Location": bad_location})
            monkeypatch.setattr(client.session, "get", lambda url, _r=resp, **kwargs: _r)
            with pytest.raises(PubChemDisallowedTargetError):
                client.get_safety(2244)
            resp.close.assert_called_once()

        # Optional analog metadata enrichment must also fail closed on policy violations
        resp = _mock_response(302, headers={"Location": "https://evil.example.com/pwn"})
        monkeypatch.setattr(client.session, "get", lambda url, _r=resp, **kwargs: _r)
        with pytest.raises(PubChemDisallowedTargetError):
            client._fetch_analog_properties([338], 85)
        resp.close.assert_called_once()


def test_redirect_and_url_policy_blocks_traversals_prefixes_controls_and_redacts_errors(
    live_client: PubChemClient, monkeypatch: pytest.MonkeyPatch
):
    blocked_locations = (
        "/rest/pug/../secret",
        "../../../../secret",
        "/secret",
        "/rest/pug_other/compound/cid/2244/JSON",
        "https://pubchem.ncbi.nlm.nih.gov/secret",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/%2e%2e/secret",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/.%2e/secret",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/%2e./secret",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/a;foo/../secret",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/..;a/secret",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/JSON\r\nX-Injected: 1",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/JSON\t",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/\x00JSON",
        "https://evil.example/\x1b]52;c;cHdu\x07",
    )
    for bad_location in blocked_locations:
        resp = _mock_response(302, headers={"Location": bad_location})
        monkeypatch.setattr(live_client.session, "get", lambda url, _r=resp, **kwargs: _r)
        with pytest.raises(PubChemDisallowedTargetError) as exc_info:
            live_client.resolve(name="aspirin")
        resp.close.assert_called_once()
        # Exception text must never emit raw control/ANSI escape bytes
        msg = str(exc_info.value)
        assert "\x1b" not in msg
        assert "\x07" not in msg
        assert "\x00" not in msg
        assert "\r" not in msg
        assert "\n" not in msg

    # Direct URL validation also rejects control chars, non-API prefixes, and %2e%2e
    for bad_url in (
        "https://pubchem.ncbi.nlm.nih.gov/secret",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/%2e%2e/secret",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/foo\x1b[31m",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/foo\nbar",
    ):
        with pytest.raises(PubChemDisallowedTargetError) as exc_info:
            PubChemClient._validate_url(bad_url)
        assert "\x1b" not in str(exc_info.value)
        assert "\n" not in str(exc_info.value)

    # Credentials in userinfo must be redacted from exception text even on malformed/bad-port URLs
    for cred_url in (
        "https://alice:s3cr3t@pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/JSON",
        "https://alice:s3cr3t@pubchem.ncbi.nlm.nih.gov:badport/rest/pug/compound/cid/2244/JSON",
        "https://alice:s3cr3t@[invalid/",
    ):
        with pytest.raises(PubChemDisallowedTargetError) as exc_info:
            PubChemClient._validate_url(cred_url)
        msg = str(exc_info.value)
        assert "alice" not in msg
        assert "s3cr3t" not in msg
        assert "<redacted>@" in msg
