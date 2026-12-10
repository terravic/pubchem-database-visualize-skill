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
PubChem API Modular Client & Utilities
Provides CLI subcommands and reusable Python classes for interacting with
NCBI PubChem PUG REST and PUG View services, with optional synthetic mock mode.
"""

from __future__ import annotations

import argparse
from collections import deque
import copy
import csv
import io
import json
import logging
from pathlib import Path
import re
import sys
import threading
import time
from typing import Any, Dict, List, Optional, Tuple
import urllib.parse

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

# Configure structured logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("pubchem_api")

PROJECT_ROOT = Path(__file__).resolve().parent.parent
MOCK_DATA_PATH = PROJECT_ROOT / "assets" / "synthetic_mocks.json"


class PubChemError(Exception):
    """Base exception for PubChem API client errors."""


class PubChemNetworkError(PubChemError):
    """Raised when live PubChem network communication fails."""


class PubChemRateLimitError(PubChemNetworkError):
    """Raised when PubChem responds with HTTP 429 or 503 after retries."""


def _configure_utf8_stdio() -> None:
    """Reconfigure stdout/stderr to UTF-8 with replacement so chemical symbols never crash on Windows."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            try:
                stream.reconfigure(encoding="utf-8", errors="replace")
            except (OSError, ValueError):
                pass


def _safe_float(val: Any, default: Optional[float] = None) -> Optional[float]:
    if val is None or isinstance(val, bool):
        return default
    try:
        return float(val)
    except (ValueError, TypeError):
        return default


def _safe_int(val: Any, default: Optional[int] = None) -> Optional[int]:
    if val is None or isinstance(val, bool):
        return default
    try:
        return int(val)
    except (ValueError, TypeError):
        return default


def _parse_json_dict(resp: requests.Response) -> Dict[str, Any]:
    try:
        data = resp.json()
    except (ValueError, TypeError):
        return {}
    return data if isinstance(data, dict) else {}


def is_sdf_3d(sdf_text: Optional[str]) -> bool:
    """Detect whether an SDF V2000 record declares 3D coordinates in header line 2 (cols 21-22)."""
    if not sdf_text or not isinstance(sdf_text, str):
        return False
    lines = sdf_text.splitlines()
    if len(lines) < 2:
        return False
    return lines[1][20:22].strip().upper() == "3D"


class RateLimiter:
    """
    Thread-safe rate limiter enforcing NCBI PubChem rate limits:
    - Maximum 5 requests per second (default 4.5 req/s).
    - Maximum 400 requests per rolling 60-second window.
    """

    def __init__(
        self,
        max_per_sec: float = 4.5,
        window_sec: float = 60.0,
        max_per_window: int = 400,
    ):
        if max_per_sec <= 0:
            raise ValueError("max_per_sec must be > 0")
        if window_sec <= 0:
            raise ValueError("window_sec must be > 0")
        if max_per_window <= 0:
            raise ValueError("max_per_window must be > 0")

        self.min_interval = 1.0 / max_per_sec
        self.window_sec = float(window_sec)
        self.max_per_window = int(max_per_window)
        self.last_request_time = 0.0
        self._timestamps: deque[float] = deque()
        self._lock = threading.Lock()

    def wait(self) -> None:
        with self._lock:
            now = time.monotonic()
            cutoff = now - self.window_sec
            while self._timestamps and self._timestamps[0] <= cutoff:
                self._timestamps.popleft()

            wait_interval = (
                self.min_interval - (now - self.last_request_time)
                if self.last_request_time > 0.0
                else 0.0
            )
            wait_window = (
                (self._timestamps[0] + self.window_sec) - now
                if len(self._timestamps) >= self.max_per_window
                else 0.0
            )
            sleep_for = max(0.0, wait_interval, wait_window)
            if sleep_for > 0.0:
                time.sleep(sleep_for)
                now = time.monotonic()
                cutoff = now - self.window_sec
                while self._timestamps and self._timestamps[0] <= cutoff:
                    self._timestamps.popleft()

            self.last_request_time = now
            self._timestamps.append(now)


class PubChemClient:
    """
    Client for NCBI PubChem PUG REST and PUG View APIs,
    incorporating defensive retry logic, rate limiting, and explicit mock mode.
    """

    ALLOWED_HOST = "pubchem.ncbi.nlm.nih.gov"
    PUG_REST_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
    PUG_VIEW_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data"
    USER_AGENT = "pubchem-database-visualize-skill/1.0.0 (https://pubchem.ncbi.nlm.nih.gov)"
    MAX_REDIRECTS = 5

    def __init__(self, mock_fallback: bool = False, timeout: int = 15):
        self.timeout = timeout
        self.mock_fallback = mock_fallback
        self.rate_limiter = RateLimiter()
        self.session = requests.Session()
        self.session.headers.update({
            "User-Agent": self.USER_AGENT,
            "Accept": "application/json",
        })

        retries = Retry(
            total=3,
            backoff_factor=1.0,
            status_forcelist=[429, 500, 502, 503, 504],
            allowed_methods=frozenset({"GET", "POST", "HEAD"}),
            raise_on_status=False,
        )
        adapter = HTTPAdapter(max_retries=retries)
        self.session.mount("https://", adapter)
        self.session.adapters.pop("http://", None)

        self._mock_cache: Optional[Dict[str, Any]] = None

    @classmethod
    def _validate_url(cls, url: str) -> None:
        parsed = urllib.parse.urlparse(url)
        if parsed.scheme != "https" or (parsed.hostname or "").lower() != cls.ALLOWED_HOST:
            raise PubChemNetworkError(f"Disallowed request target: {url}")
        if any(seg in (".", "..") for seg in parsed.path.split("/")):
            raise PubChemNetworkError(f"Invalid path segment in request target: {url}")

    def _request(self, method: str, url: str, **kwargs: Any) -> requests.Response:
        current_url = url
        current_method = method.upper()
        req_kwargs = dict(kwargs)

        self._validate_url(current_url)
        self.rate_limiter.wait()

        try:
            for _ in range(self.MAX_REDIRECTS + 1):
                req_fn = self.session.post if current_method == "POST" else self.session.get
                resp = req_fn(
                    current_url,
                    timeout=self.timeout,
                    allow_redirects=False,
                    **req_kwargs,
                )
                if resp.status_code in (301, 302, 303, 307, 308):
                    location = resp.headers.get("Location")
                    if not location:
                        break
                    next_url = urllib.parse.urljoin(current_url, location)
                    self._validate_url(next_url)
                    if resp.status_code == 303:
                        current_method = "GET"
                        req_kwargs.pop("data", None)
                    current_url = next_url
                    continue
                break
            else:
                raise PubChemNetworkError(f"Too many redirects contacting PubChem: {url}")
        except requests.RequestException as exc:
            raise PubChemNetworkError(f"Network error contacting PubChem: {exc}") from exc

        if resp.status_code in (429, 503):
            raise PubChemRateLimitError(
                f"PubChem rate limit or service unavailable (HTTP {resp.status_code})"
            )
        if resp.status_code in (500, 502, 504):
            raise PubChemNetworkError(
                f"PubChem upstream server error (HTTP {resp.status_code})"
            )
        return resp

    def _load_mocks(self) -> Dict[str, Any]:
        if self._mock_cache is None:
            if not MOCK_DATA_PATH.is_file():
                logger.warning("Mock data file not found at %s", MOCK_DATA_PATH)
                return {"compounds": {}}
            with open(MOCK_DATA_PATH, "r", encoding="utf-8") as f:
                self._mock_cache = json.load(f)
        return self._mock_cache or {"compounds": {}}

    def _get_mock_compound(self, query: str) -> Optional[Dict[str, Any]]:
        mocks = self._load_mocks().get("compounds", {})
        query_raw = str(query).strip()
        if not query_raw:
            return None
        query_lower = query_raw.lower()

        if query_raw in mocks:
            return copy.deepcopy(mocks[query_raw])

        for comp in mocks.values():
            if str(comp.get("cid")) == query_raw:
                return copy.deepcopy(comp)
            names = [n.lower() for n in comp.get("names", [])]
            if query_lower in names:
                return copy.deepcopy(comp)
            if comp.get("iupac_name", "").lower() == query_lower:
                return copy.deepcopy(comp)
            # SMILES and InChI are case-sensitive chemical notations
            if comp.get("canonical_smiles", "") == query_raw:
                return copy.deepcopy(comp)
            if comp.get("isomeric_smiles", "") == query_raw:
                return copy.deepcopy(comp)
            if comp.get("inchi", "") == query_raw:
                return copy.deepcopy(comp)
            if comp.get("inchi_key", "").lower() == query_lower:
                return copy.deepcopy(comp)

        return None

    def resolve(
        self,
        name: Optional[str] = None,
        smiles: Optional[str] = None,
        inchi: Optional[str] = None,
        mock: bool = False,
    ) -> Optional[int]:
        """
        Resolves a chemical name, SMILES string, or InChI string to a canonical PubChem CID.
        """
        if mock:
            query = name or smiles or inchi
            if not query or not query.strip():
                return None
            comp = self._get_mock_compound(query)
            if comp:
                return int(comp["cid"])
            logger.error("Compound '%s' not found in synthetic mock registry", query)
            return None

        if name is not None:
            cleaned = name.strip()
            if not cleaned:
                raise ValueError("name cannot be empty or whitespace")
            encoded = urllib.parse.quote(cleaned, safe="")
            method, url, kwargs = (
                "GET",
                f"{self.PUG_REST_BASE}/compound/name/{encoded}/cids/JSON",
                {},
            )
        elif smiles is not None:
            cleaned = smiles.strip()
            if not cleaned:
                raise ValueError("smiles cannot be empty or whitespace")
            # Use POST so E/Z SMILES containing '/' or '\' are never split as URL paths
            method, url, kwargs = (
                "POST",
                f"{self.PUG_REST_BASE}/compound/smiles/cids/JSON",
                {"data": {"smiles": cleaned}},
            )
        elif inchi is not None:
            cleaned = inchi.strip()
            if not cleaned:
                raise ValueError("inchi cannot be empty or whitespace")
            method, url, kwargs = (
                "POST",
                f"{self.PUG_REST_BASE}/compound/inchi/cids/JSON",
                {"data": {"inchi": cleaned}},
            )
        else:
            raise ValueError("One of name, smiles, or inchi must be specified for resolution")

        try:
            resp = self._request(method, url, **kwargs)
            if resp.status_code == 200:
                data = _parse_json_dict(resp)
                id_list = data.get("IdentifierList")
                cids = id_list.get("CID", []) if isinstance(id_list, dict) else []
                if isinstance(cids, list) and cids:
                    parsed_cid = _safe_int(cids[0])
                    if parsed_cid is not None and parsed_cid >= 1:
                        return parsed_cid
            elif resp.status_code == 404:
                logger.info("Identifier not found on PubChem")
            else:
                logger.warning("PubChem resolve returned HTTP status %d", resp.status_code)
        except PubChemNetworkError as exc:
            logger.error("Network error during identifier resolution: %s", exc)
            if self.mock_fallback:
                logger.info("Attempting resolution fallback against synthetic mock database")
                query = name or smiles or inchi
                if query:
                    comp = self._get_mock_compound(query)
                    if comp:
                        return int(comp["cid"])
                return None
            raise

        return None

    def get_properties(self, cid: int, mock: bool = False) -> Optional[Dict[str, Any]]:
        """
        Fetches computed 2D physicochemical properties for a specified CID.
        """
        if cid < 1:
            raise ValueError(f"CID must be a positive integer >= 1 (got {cid})")

        if mock:
            comp = self._get_mock_compound(str(cid))
            if comp:
                return {
                    "cid": comp["cid"],
                    "iupac_name": comp.get("iupac_name", ""),
                    "canonical_smiles": comp.get("canonical_smiles", ""),
                    "isomeric_smiles": comp.get("isomeric_smiles", comp.get("canonical_smiles", "")),
                    "molecular_formula": comp.get("molecular_formula", ""),
                    "inchi": comp.get("inchi", ""),
                    "inchi_key": comp.get("inchi_key", ""),
                    "properties": comp.get("properties", {}),
                }
            return None

        props_list = [
            "MolecularFormula",
            "MolecularWeight",
            "CanonicalSMILES",
            "IsomericSMILES",
            "InChI",
            "InChIKey",
            "IUPACName",
            "XLogP",
            "ExactMass",
            "TPSA",
            "Complexity",
            "HBondDonorCount",
            "HBondAcceptorCount",
            "RotatableBondCount",
            "HeavyAtomCount",
        ]
        props_str = ",".join(props_list)
        url = f"{self.PUG_REST_BASE}/compound/cid/{cid}/property/{props_str}/JSON"

        try:
            resp = self._request("GET", url)
            if resp.status_code == 200:
                data = _parse_json_dict(resp)
                prop_table = data.get("PropertyTable")
                raw_props = prop_table.get("Properties", []) if isinstance(prop_table, dict) else []
                if isinstance(raw_props, list) and raw_props and isinstance(raw_props[0], dict):
                    p = raw_props[0]
                    return {
                        "cid": cid,
                        "iupac_name": str(p.get("IUPACName") or f"CID-{cid}"),
                        "canonical_smiles": str(p.get("CanonicalSMILES") or p.get("SMILES") or ""),
                        "isomeric_smiles": str(p.get("IsomericSMILES") or p.get("SMILES") or ""),
                        "molecular_formula": str(p.get("MolecularFormula") or ""),
                        "inchi": str(p.get("InChI") or ""),
                        "inchi_key": str(p.get("InChIKey") or ""),
                        "properties": {
                            "molecular_weight": _safe_float(p.get("MolecularWeight"), 0.0),
                            "xlogp": _safe_float(p.get("XLogP"), None),
                            "h_bond_donors": _safe_int(p.get("HBondDonorCount"), 0),
                            "h_bond_acceptors": _safe_int(p.get("HBondAcceptorCount"), 0),
                            "tpsa": _safe_float(p.get("TPSA"), 0.0),
                            "rotatable_bonds": _safe_int(p.get("RotatableBondCount"), 0),
                            "heavy_atoms": _safe_int(p.get("HeavyAtomCount"), 0),
                            "exact_mass": _safe_float(p.get("ExactMass"), None),
                            "complexity": _safe_float(p.get("Complexity"), None),
                        },
                    }
            elif resp.status_code == 404:
                logger.warning("Properties for CID %d not found", cid)
            else:
                logger.warning("PubChem properties endpoint returned status %d", resp.status_code)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching properties for CID %d: %s", cid, exc)
            if self.mock_fallback:
                comp = self._get_mock_compound(str(cid))
                if comp:
                    return {
                        "cid": comp["cid"],
                        "iupac_name": comp.get("iupac_name", ""),
                        "canonical_smiles": comp.get("canonical_smiles", ""),
                        "isomeric_smiles": comp.get("isomeric_smiles", ""),
                        "molecular_formula": comp.get("molecular_formula", ""),
                        "inchi": comp.get("inchi", ""),
                        "inchi_key": comp.get("inchi_key", ""),
                        "properties": comp.get("properties", {}),
                    }
                return None
            raise

        return None

    @staticmethod
    def evaluate_lipinski(properties: Dict[str, Any]) -> Dict[str, Any]:
        """
        Evaluates Lipinski's Rule of Five:
        - Molecular Weight <= 500 Da
        - XLogP <= 5.0
        - Hydrogen Bond Donors <= 5
        - Hydrogen Bond Acceptors <= 10
        """
        violations: List[str] = []

        mw = _safe_float(properties.get("molecular_weight"), 0.0)
        if mw is not None and mw > 500.0:
            violations.append(f"Molecular weight ({mw:.2f} Da) exceeds 500 Da threshold")

        xlogp = _safe_float(properties.get("xlogp"), None)
        if xlogp is not None and xlogp > 5.0:
            violations.append(f"XLogP ({xlogp:.2f}) exceeds 5.0 threshold")

        hbd = _safe_int(properties.get("h_bond_donors"), 0)
        if hbd is not None and hbd > 5:
            violations.append(f"H-bond donors ({hbd}) exceeds 5 threshold")

        hba = _safe_int(properties.get("h_bond_acceptors"), 0)
        if hba is not None and hba > 10:
            violations.append(f"H-bond acceptors ({hba}) exceeds 10 threshold")

        v_count = len(violations)
        if v_count == 0:
            status = "COMPLIANT"
            compliant = True
        elif v_count == 1:
            status = "BORDERLINE"
            compliant = True
        else:
            status = "VIOLATION"
            compliant = False

        return {
            "compliant": compliant,
            "violations": v_count,
            "violation_details": violations,
            "status": status,
        }

    @staticmethod
    def evaluate_veber(properties: Dict[str, Any]) -> Dict[str, Any]:
        """
        Evaluates Veber rules for oral bioavailability:
        - Rotatable Bonds <= 10
        - Topological Polar Surface Area (TPSA) <= 140 A^2
        """
        violations: List[str] = []

        rotb = _safe_int(properties.get("rotatable_bonds"), 0)
        if rotb is not None and rotb > 10:
            violations.append(f"Rotatable bond count ({rotb}) exceeds 10 threshold")

        tpsa = _safe_float(properties.get("tpsa"), 0.0)
        if tpsa is not None and tpsa > 140.0:
            violations.append(f"TPSA ({tpsa:.2f} Å²) exceeds 140.0 Å² threshold")

        v_count = len(violations)
        return {
            "compliant": (v_count == 0),
            "violations": v_count,
            "violation_details": violations,
            "status": "COMPLIANT" if v_count == 0 else "VIOLATION",
        }

    def get_safety(self, cid: int, mock: bool = False) -> Dict[str, Any]:
        """
        Retrieves GHS hazard safety classifications from PUG View.
        """
        if cid < 1:
            raise ValueError(f"CID must be a positive integer >= 1 (got {cid})")

        default_safety: Dict[str, Any] = {
            "signal_word": "NOT_CLASSIFIED",
            "hazard_statements": [],
            "precautionary_statements": [],
            "pictograms": [],
        }

        if mock:
            comp = self._get_mock_compound(str(cid))
            if comp and "safety" in comp:
                return comp["safety"]
            return default_safety

        url = f"{self.PUG_VIEW_BASE}/compound/{cid}/JSON?heading=GHS+Classification"

        try:
            resp = self._request("GET", url)
            if resp.status_code == 200:
                return self._parse_ghs_data(_parse_json_dict(resp))
            elif resp.status_code == 404:
                logger.info("GHS classification not present for CID %d", cid)
            else:
                logger.warning("PUG View GHS endpoint returned status %d", resp.status_code)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching safety data for CID %d: %s", cid, exc)
            if self.mock_fallback:
                comp = self._get_mock_compound(str(cid))
                if comp and "safety" in comp:
                    return comp["safety"]
                return default_safety
            raise

        return default_safety

    def _parse_ghs_data(self, data: Dict[str, Any]) -> Dict[str, Any]:
        signal_words: List[str] = []
        hazard_statements: List[Dict[str, str]] = []
        precautionary_statements: List[Dict[str, str]] = []
        pictograms: List[str] = []

        seen_h_codes: set[str] = set()
        seen_p_codes: set[str] = set()

        h_pattern = re.compile(r"^(H\d{3}[A-Za-z]?)(?:\s*\([^)]*\))?:\s*(.*?)(?:\s*\[.*\])?$")

        def walk(node: Any) -> None:
            if isinstance(node, dict):
                infos = node.get("Information")
                if isinstance(infos, list):
                    for info in infos:
                        if not isinstance(info, dict):
                            continue
                        name = info.get("Name", "")
                        val = info.get("Value")
                        if not isinstance(val, dict):
                            continue
                        swm_list = val.get("StringWithMarkup")
                        if not isinstance(swm_list, list):
                            swm_list = []

                        str_list = [
                            sm["String"]
                            for sm in swm_list
                            if isinstance(sm, dict) and isinstance(sm.get("String"), str) and sm["String"]
                        ]

                        if name == "Signal":
                            for s in str_list:
                                clean_s = s.strip().upper()
                                if clean_s in ("DANGER", "WARNING"):
                                    signal_words.append(clean_s)

                        elif name == "GHS Hazard Statements":
                            for stmt in str_list:
                                match = h_pattern.match(stmt.strip())
                                if match:
                                    code = match.group(1).upper()
                                    desc = match.group(2).strip()
                                    if code not in seen_h_codes:
                                        seen_h_codes.add(code)
                                        hazard_statements.append({"code": code, "statement": desc})

                        elif name == "Precautionary Statement Codes":
                            for p_line in str_list:
                                for p in re.findall(r"P\d{3}(?:\+P\d{3})*", p_line):
                                    if p not in seen_p_codes:
                                        seen_p_codes.add(p)
                                        precautionary_statements.append({
                                            "code": p,
                                            "statement": f"Precautionary code {p}",
                                        })

                        elif name == "Pictogram(s)":
                            for sm in swm_list:
                                if not isinstance(sm, dict):
                                    continue
                                markup_list = sm.get("Markup")
                                if not isinstance(markup_list, list):
                                    continue
                                for m in markup_list:
                                    if not isinstance(m, dict):
                                        continue
                                    extra = m.get("Extra")
                                    url_val = m.get("URL", "")
                                    pic_code = ""
                                    if isinstance(url_val, str) and "GHS" in url_val:
                                        match = re.search(r"(GHS\d{2})", url_val)
                                        if match:
                                            pic_code = match.group(1)
                                    if isinstance(extra, str) and extra and pic_code:
                                        label = f"{pic_code}-{extra.lower().replace(' ', '_')}"
                                        if label not in pictograms:
                                            pictograms.append(label)
                                    elif isinstance(extra, str) and extra and extra not in pictograms:
                                        pictograms.append(extra)

                for v in node.values():
                    walk(v)
            elif isinstance(node, list):
                for item in node:
                    walk(item)

        walk(data)

        if "DANGER" in signal_words:
            primary_signal = "DANGER"
        elif "WARNING" in signal_words:
            primary_signal = "WARNING"
        else:
            primary_signal = "NOT_CLASSIFIED"

        return {
            "signal_word": primary_signal,
            "hazard_statements": hazard_statements[:10],
            "precautionary_statements": precautionary_statements[:10],
            "pictograms": pictograms,
        }

    def get_pharmacology(self, cid: int, mock: bool = False) -> Dict[str, Any]:
        """
        Retrieves pharmacology, clinical indications, and biological targets from PUG View.
        """
        if cid < 1:
            raise ValueError(f"CID must be a positive integer >= 1 (got {cid})")

        if mock:
            comp = self._get_mock_compound(str(cid))
            if comp and "pharmacology" in comp:
                return comp["pharmacology"]
            return {
                "indications": "Not clinically documented.",
                "mechanism_of_action": "Not clinically documented.",
                "targets": [],
            }

        url = f"{self.PUG_VIEW_BASE}/compound/{cid}/JSON?heading=Pharmacology"
        try:
            resp = self._request("GET", url)
            if resp.status_code == 200:
                return self._parse_pharmacology_data(_parse_json_dict(resp))
            elif resp.status_code == 404:
                logger.info("Pharmacology section not present for CID %d", cid)
            else:
                logger.warning("PUG View Pharmacology endpoint returned status %d", resp.status_code)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching pharmacology for CID %d: %s", cid, exc)
            if self.mock_fallback:
                comp = self._get_mock_compound(str(cid))
                if comp and "pharmacology" in comp:
                    return comp["pharmacology"]
                return {
                    "indications": "No approved clinical indications documented.",
                    "mechanism_of_action": "No specific mechanism of action documented.",
                    "targets": [],
                }
            raise

        return {
            "indications": "No approved clinical indications documented.",
            "mechanism_of_action": "No specific mechanism of action documented.",
            "targets": [],
        }

    def _parse_pharmacology_data(self, data: Dict[str, Any]) -> Dict[str, Any]:
        indications_text = ""
        moa_text = ""
        targets: List[str] = []
        seen_targets: set[str] = set()

        def extract_strings(info: Dict[str, Any]) -> List[str]:
            val = info.get("Value")
            if not isinstance(val, dict):
                return []
            swm_list = val.get("StringWithMarkup")
            if not isinstance(swm_list, list):
                return []
            out: List[str] = []
            for sm in swm_list:
                if isinstance(sm, dict) and isinstance(sm.get("String"), str):
                    s = sm["String"].strip()
                    if s:
                        out.append(s)
            return out

        def walk(node: Any, heading_path: Tuple[str, ...] = ()) -> None:
            nonlocal indications_text, moa_text
            if isinstance(node, dict):
                toc = node.get("TOCHeading")
                cur_path = heading_path + (toc.lower(),) if isinstance(toc, str) and toc else heading_path
                path_str = " / ".join(cur_path)

                infos = node.get("Information")
                if isinstance(infos, list):
                    for info in infos:
                        if not isinstance(info, dict):
                            continue
                        info_name = str(info.get("Name") or "").lower()
                        strings = extract_strings(info)
                        if not strings:
                            continue

                        if not moa_text and ("mechanism of action" in path_str or "mechanism of action" in info_name):
                            moa_text = strings[0]
                        elif not indications_text and (
                            "indication" in path_str
                            or "therapeutic uses" in path_str
                            or "indication" in info_name
                            or "therapeutic" in info_name
                        ):
                            indications_text = strings[0]

                        if any(
                            kw in path_str or kw in info_name
                            for kw in ("target", "macromolecule", "interacting gene", "receptor")
                        ):
                            for s in strings:
                                # Avoid capturing multi-sentence prose paragraphs as target tags
                                if len(s) <= 120 and s not in seen_targets:
                                    seen_targets.add(s)
                                    targets.append(s)

                for key, v in node.items():
                    if key != "Information":
                        walk(v, cur_path)
            elif isinstance(node, list):
                for item in node:
                    walk(item, heading_path)

        walk(data)
        return {
            "indications": indications_text or "No approved clinical indications documented.",
            "mechanism_of_action": moa_text or "No specific mechanism of action documented.",
            "targets": targets[:15],
        }

    def _extract_first_string_value(self, data: Dict[str, Any]) -> str:
        results: List[str] = []

        def walk(node: Any) -> None:
            if isinstance(node, dict):
                infos = node.get("Information")
                if isinstance(infos, list):
                    for info in infos:
                        if not isinstance(info, dict):
                            continue
                        val = info.get("Value")
                        if not isinstance(val, dict):
                            continue
                        swm_list = val.get("StringWithMarkup")
                        if not isinstance(swm_list, list):
                            continue
                        for sm in swm_list:
                            if isinstance(sm, dict) and isinstance(sm.get("String"), str):
                                s = sm["String"].strip()
                                if s:
                                    results.append(s)
                for v in node.values():
                    walk(v)
            elif isinstance(node, list):
                for item in node:
                    walk(item)

        walk(data)
        return results[0] if results else ""

    def get_conformer_3d_with_flag(self, cid: int, mock: bool = False) -> Tuple[Optional[str], bool]:
        """
        Retrieves 3D conformer SDF (falling back to 2D SDF on 404) and returns (sdf_text, is_3d).
        """
        if cid < 1:
            raise ValueError(f"CID must be a positive integer >= 1 (got {cid})")

        if mock:
            comp = self._get_mock_compound(str(cid))
            if comp:
                sdf = comp.get("conformer_3d_sdf")
                if not sdf:
                    return None, False
                has_3d = bool(comp.get("has_3d_conformer", is_sdf_3d(sdf)))
                return sdf, has_3d
            return None, False

        url = f"{self.PUG_REST_BASE}/compound/cid/{cid}/SDF?record_type=3d"

        try:
            resp = self._request("GET", url)
            if resp.status_code == 200 and resp.text:
                return resp.text, True
            elif resp.status_code == 404:
                logger.info("3D conformer not available for CID %d; attempting 2D SDF retrieval", cid)
                url_2d = f"{self.PUG_REST_BASE}/compound/cid/{cid}/SDF"
                resp_2d = self._request("GET", url_2d)
                if resp_2d.status_code == 200 and resp_2d.text:
                    return resp_2d.text, False
        except PubChemNetworkError as exc:
            logger.error("Network error retrieving 3D conformer for CID %d: %s", cid, exc)
            if self.mock_fallback:
                comp = self._get_mock_compound(str(cid))
                if comp and comp.get("conformer_3d_sdf"):
                    sdf = comp["conformer_3d_sdf"]
                    return sdf, bool(comp.get("has_3d_conformer", is_sdf_3d(sdf)))
                return None, False
            raise

        return None, False

    def get_conformer_3d(self, cid: int, mock: bool = False) -> Optional[str]:
        """
        Retrieves 3D conformer coordinates in SDF format (falls back to 2D SDF on 404).
        """
        sdf_text, _ = self.get_conformer_3d_with_flag(cid, mock=mock)
        return sdf_text

    def get_bioassays(
        self,
        cid: int,
        active_only: bool = True,
        max_records: int = 5,
        mock: bool = False,
    ) -> Dict[str, Any]:
        """
        Retrieves bioassay screening results and summary statistics.
        """
        if cid < 1:
            raise ValueError(f"CID must be a positive integer >= 1 (got {cid})")
        if max_records < 1:
            raise ValueError(f"max_records must be >= 1 (got {max_records})")

        empty_result: Dict[str, Any] = {"total_tested": 0, "total_active": 0, "active_assays": []}

        if mock:
            comp = self._get_mock_compound(str(cid))
            if comp and "bioassays" in comp:
                bio = comp["bioassays"]
                bio["active_assays"] = list(bio.get("active_assays", []))[:max_records]
                return bio
            return empty_result

        url = f"{self.PUG_REST_BASE}/compound/cid/{cid}/assaysummary/CSV"

        try:
            resp = self._request("GET", url)
            if resp.status_code == 200 and resp.text:
                f = io.StringIO(resp.text)
                reader = csv.DictReader(f)
                selected_assays: List[Dict[str, Any]] = []
                total_tested = 0
                total_active = 0

                for row in reader:
                    if not isinstance(row, dict):
                        continue
                    total_tested += 1
                    outcome = (row.get("Activity Outcome") or "").strip()
                    is_active = outcome.lower() == "active"
                    if is_active:
                        total_active += 1
                    if (is_active or not active_only) and len(selected_assays) < max_records:
                        aid = _safe_int(row.get("AID"), 0) or 0
                        assay_name = (row.get("Assay Name") or "").strip()
                        target = (row.get("Target Name") or "").strip() or assay_name
                        act_val = (row.get("Activity Value [uM]") or "").strip()
                        act_name = (row.get("Activity Name") or "").strip() or (outcome or "Active")
                        act_summary = f"{act_name} ({act_val} uM)" if act_val else (outcome or "Active")
                        selected_assays.append({
                            "aid": aid,
                            "name": assay_name,
                            "target": target,
                            "activity": act_summary,
                        })

                return {
                    "total_tested": total_tested,
                    "total_active": total_active,
                    "active_assays": selected_assays,
                }
        except PubChemNetworkError as exc:
            logger.error("Network error fetching assays for CID %d: %s", cid, exc)
            if self.mock_fallback:
                comp = self._get_mock_compound(str(cid))
                if comp and "bioassays" in comp:
                    bio = comp["bioassays"]
                    bio["active_assays"] = list(bio.get("active_assays", []))[:max_records]
                    return bio
                return empty_result
            raise

        return empty_result

    def get_similarity_analogs(
        self,
        cid: Optional[int] = None,
        smiles: Optional[str] = None,
        threshold: int = 85,
        max_records: int = 5,
        mock: bool = False,
    ) -> List[Dict[str, Any]]:
        """
        Identifies structural analogs using PubChem 2D fast similarity searching.
        """
        if cid is not None and cid < 1:
            raise ValueError(f"CID must be a positive integer >= 1 (got {cid})")
        if not (0 <= threshold <= 100):
            raise ValueError(f"threshold must be between 0 and 100 (got {threshold})")
        if max_records < 1:
            raise ValueError(f"max_records must be >= 1 (got {max_records})")

        if mock:
            query = str(cid) if cid is not None else (smiles or "")
            comp = self._get_mock_compound(query)
            if comp and "analogs" in comp:
                return comp["analogs"][:max_records]
            return []

        if cid is None and (smiles is None or not smiles.strip()):
            return []

        try:
            if cid is not None:
                url = (
                    f"{self.PUG_REST_BASE}/compound/fastsimilarity_2d/cid/{cid}/cids/JSON"
                    f"?Threshold={threshold}&MaxRecords={max_records + 1}"
                )
                resp = self._request("GET", url)
            else:
                url = (
                    f"{self.PUG_REST_BASE}/compound/fastsimilarity_2d/smiles/cids/JSON"
                    f"?Threshold={threshold}&MaxRecords={max_records + 1}"
                )
                resp = self._request("POST", url, data={"smiles": smiles.strip()})

            if resp.status_code == 200:
                data = _parse_json_dict(resp)
                id_list = data.get("IdentifierList")
                raw_cids = id_list.get("CID", []) if isinstance(id_list, dict) else []
                if isinstance(raw_cids, list):
                    filtered_cids = [
                        parsed
                        for c in raw_cids
                        if (parsed := _safe_int(c)) is not None and parsed >= 1 and parsed != cid
                    ][:max_records]
                    if filtered_cids:
                        return self._fetch_analog_properties(filtered_cids, threshold)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching similarity analogs: %s", exc)
            if self.mock_fallback and cid is not None:
                comp = self._get_mock_compound(str(cid))
                if comp and "analogs" in comp:
                    return comp["analogs"][:max_records]
                return []
            raise

        return []

    def _fetch_analog_properties(self, cids: List[int], base_threshold: int) -> List[Dict[str, Any]]:
        cid_str = ",".join(str(c) for c in cids)
        url = f"{self.PUG_REST_BASE}/compound/cid/{cid_str}/property/IUPACName,MolecularFormula/JSON"
        # PubChem fastsimilarity_2d guarantees hits meet >= base_threshold% without per-hit Tanimoto values.
        threshold_floor = round(min(max(base_threshold, 0), 100) / 100.0, 2)
        try:
            resp = self._request("GET", url)
            if resp.status_code == 200:
                data = _parse_json_dict(resp)
                prop_table = data.get("PropertyTable")
                props = prop_table.get("Properties", []) if isinstance(prop_table, dict) else []
                if isinstance(props, list):
                    results: List[Dict[str, Any]] = []
                    for p in props:
                        if not isinstance(p, dict):
                            continue
                        p_cid = _safe_int(p.get("CID"), 0) or 0
                        results.append({
                            "cid": p_cid,
                            "iupac_name": str(p.get("IUPACName") or f"CID-{p_cid}"),
                            "molecular_formula": str(p.get("MolecularFormula") or ""),
                            "similarity_score": threshold_floor,
                        })
                    if results:
                        return results
        except PubChemNetworkError:
            pass
        return [
            {
                "cid": c,
                "iupac_name": f"CID-{c}",
                "molecular_formula": "",
                "similarity_score": threshold_floor,
            }
            for c in cids
        ]


def _write_cli_output(output_path: Optional[str], content: str, label: str) -> int:
    if output_path is not None:
        try:
            out = Path(output_path)
            if out.parent and str(out.parent) != ".":
                out.parent.mkdir(parents=True, exist_ok=True)
            with open(out, "w", encoding="utf-8") as f:
                f.write(content)
            logger.info("Written %s to %s", label, output_path)
            return 0
        except OSError as exc:
            logger.error("Failed to write output file '%s': %s", output_path, exc)
            return 1

    print(content)
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    _configure_utf8_stdio()

    parser = argparse.ArgumentParser(
        description="PubChem API CLI Utilities for Chemical Profiling and Data Retrieval",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--mock", action="store_true", help="Force synthetic mock mode (offline)")
    subparsers = parser.add_subparsers(dest="command", required=True)

    # Subcommand: resolve
    cmd_res = subparsers.add_parser("resolve", help="Resolve chemical name/SMILES/InChI to CID")
    res_group = cmd_res.add_mutually_exclusive_group(required=True)
    res_group.add_argument("--name", help="Chemical or drug name")
    res_group.add_argument("--smiles", help="SMILES string")
    res_group.add_argument("--inchi", help="InChI string")
    cmd_res.add_argument("-o", "--output", help="Path to write JSON output")

    # Subcommand: properties
    cmd_prop = subparsers.add_parser("properties", help="Retrieve computed properties & evaluate drug-likeness")
    cmd_prop.add_argument("--cid", type=int, required=True, help="PubChem Compound ID (CID)")
    cmd_prop.add_argument("-o", "--output", help="Path to write JSON output")

    # Subcommand: safety
    cmd_safe = subparsers.add_parser("safety", help="Retrieve GHS hazard safety classifications")
    cmd_safe.add_argument("--cid", type=int, required=True, help="PubChem Compound ID (CID)")
    cmd_safe.add_argument("-o", "--output", help="Path to write JSON output")

    # Subcommand: pharmacology
    cmd_pharm = subparsers.add_parser("pharmacology", help="Retrieve clinical indications and mechanism of action")
    cmd_pharm.add_argument("--cid", type=int, required=True, help="PubChem Compound ID (CID)")
    cmd_pharm.add_argument("-o", "--output", help="Path to write JSON output")

    # Subcommand: conformer3d
    cmd_conf = subparsers.add_parser("conformer3d", help="Retrieve 3D conformer structure in SDF format")
    cmd_conf.add_argument("--cid", type=int, required=True, help="PubChem Compound ID (CID)")
    cmd_conf.add_argument("-o", "--output", help="Path to write SDF structure output")

    # Subcommand: assays
    cmd_assays = subparsers.add_parser("assays", help="Retrieve bioassay screening results")
    cmd_assays.add_argument("--cid", type=int, required=True, help="PubChem Compound ID (CID)")
    cmd_assays.add_argument(
        "--active-only",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Filter for active assays only",
    )
    cmd_assays.add_argument("--max-records", type=int, default=5, help="Maximum records to retrieve")
    cmd_assays.add_argument("-o", "--output", help="Path to write JSON output")

    # Subcommand: similarity
    cmd_sim = subparsers.add_parser("similarity", help="Search for structural analogs based on 2D similarity")
    sim_group = cmd_sim.add_mutually_exclusive_group(required=True)
    sim_group.add_argument("--cid", type=int, help="PubChem Compound ID (CID)")
    sim_group.add_argument("--smiles", help="SMILES string")
    cmd_sim.add_argument("--threshold", type=int, default=85, help="Tanimoto similarity threshold percentage (0-100)")
    cmd_sim.add_argument("--max-records", type=int, default=5, help="Maximum analog records")
    cmd_sim.add_argument("-o", "--output", help="Path to write JSON output")

    args = parser.parse_args(argv)

    # Boundary validation on parsed arguments
    if getattr(args, "output", None) is not None and not args.output.strip():
        logger.error("Invalid --output: path cannot be empty or whitespace")
        return 1
    if getattr(args, "cid", None) is not None and args.cid < 1:
        logger.error("Invalid --cid %d: must be a positive integer >= 1", args.cid)
        return 1
    for flag in ("name", "smiles", "inchi"):
        val = getattr(args, flag, None)
        if val is not None and not val.strip():
            logger.error("Invalid --%s: value cannot be empty or whitespace", flag)
            return 1
    if getattr(args, "inchi", None) is not None and not args.inchi.strip().startswith("InChI="):
        logger.error("Invalid --inchi: must begin with 'InChI='")
        return 1
    if getattr(args, "threshold", None) is not None and not (0 <= args.threshold <= 100):
        logger.error("Invalid --threshold %d: must be between 0 and 100", args.threshold)
        return 1
    if getattr(args, "max_records", None) is not None and args.max_records < 1:
        logger.error("Invalid --max-records %d: must be >= 1", args.max_records)
        return 1

    client = PubChemClient(mock_fallback=False)

    try:
        if args.command == "resolve":
            cid = client.resolve(name=args.name, smiles=args.smiles, inchi=args.inchi, mock=args.mock)
            if cid is None:
                logger.error("Failed to resolve identifier")
                return 1
            result = {"cid": cid, "query": args.name or args.smiles or args.inchi}
            output_data = json.dumps(result, indent=2)

        elif args.command == "properties":
            data = client.get_properties(args.cid, mock=args.mock)
            if not data:
                logger.error("Failed to retrieve properties for CID %d", args.cid)
                return 1
            data["drug_likeness"] = {
                "lipinski_rule_of_five": client.evaluate_lipinski(data["properties"]),
                "veber_rule": client.evaluate_veber(data["properties"]),
            }
            output_data = json.dumps(data, indent=2)

        elif args.command == "safety":
            safety_data = client.get_safety(args.cid, mock=args.mock)
            output_data = json.dumps(safety_data, indent=2)

        elif args.command == "pharmacology":
            pharm_data = client.get_pharmacology(args.cid, mock=args.mock)
            output_data = json.dumps(pharm_data, indent=2)

        elif args.command == "conformer3d":
            sdf_data = client.get_conformer_3d(args.cid, mock=args.mock)
            if not sdf_data:
                logger.error("Failed to retrieve conformer SDF for CID %d", args.cid)
                return 1
            return _write_cli_output(args.output, sdf_data, "3D conformer SDF")

        elif args.command == "assays":
            assay_data = client.get_bioassays(
                args.cid,
                active_only=args.active_only,
                max_records=args.max_records,
                mock=args.mock,
            )
            output_data = json.dumps(assay_data, indent=2)

        elif args.command == "similarity":
            analogs = client.get_similarity_analogs(
                cid=args.cid,
                smiles=args.smiles,
                threshold=args.threshold,
                max_records=args.max_records,
                mock=args.mock,
            )
            output_data = json.dumps(analogs, indent=2)

        else:
            logger.error("Unknown command %s", args.command)
            return 1
    except PubChemNetworkError as exc:
        logger.error(
            "PubChem network/service error (%s). Retry later or re-run with --mock for offline mode.",
            exc,
        )
        return 2

    return _write_cli_output(args.output, output_data, "result")


if __name__ == "__main__":
    sys.exit(main())
