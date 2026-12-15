#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "requests>=2.28.0",
#     "urllib3>=2.0.0",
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
from collections.abc import Iterator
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

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("pubchem_api")

PROJECT_ROOT = Path(__file__).resolve().parent.parent
MOCK_DATA_PATH = PROJECT_ROOT / "assets" / "synthetic_mocks.json"

_REDIRECT_STATUSES = frozenset({301, 302, 303, 307, 308})
_RATE_LIMIT_STATUSES = frozenset({429, 503})
_UPSTREAM_ERROR_STATUSES = frozenset({500, 502, 504})

_PROPERTY_FIELDS = (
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
)
_PROPERTY_FIELDS_PARAM = ",".join(_PROPERTY_FIELDS)

# SMILES and InChI are case-sensitive chemical notations.
_MOCK_EXACT_FIELDS = ("canonical_smiles", "isomeric_smiles", "inchi")
_MOCK_LOWER_FIELDS = ("iupac_name", "inchi_key")

_GHS_HAZARD_RE = re.compile(r"^(H\d{3}[A-Za-z]?)(?:\s*\([^)]*\))?:\s*(.*)$")
_GHS_PRECAUTION_RE = re.compile(r"P\d{3}(?:\+P\d{3})*")
_GHS_PICTOGRAM_CODE_RE = re.compile(r"(GHS\d{2})")
_MAX_GHS_STATEMENTS = 10

_PATH_INDICATION_KEYWORDS = ("indication", "therapeutic uses")
_NAME_INDICATION_KEYWORDS = ("indication", "therapeutic")
_TARGET_KEYWORDS = ("target", "macromolecule", "interacting gene", "receptor")
_MAX_TARGET_TAG_LEN = 120
_MAX_PHARM_TARGETS = 15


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


def _safe_print(text: str) -> None:
    """Print text without raising UnicodeEncodeError on cp1252/narrow-encoding stdout streams."""
    try:
        print(text)
    except UnicodeEncodeError:
        enc = getattr(sys.stdout, "encoding", None) or "ascii"
        safe = text.encode(enc, errors="replace").decode(enc, errors="replace")
        print(safe)


def _require_positive_cid(cid: int) -> None:
    if cid < 1:
        raise ValueError(f"CID must be a positive integer >= 1 (got {cid})")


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


def _extract_json_list(resp: requests.Response, outer_key: str, inner_key: str) -> List[Any]:
    section = _parse_json_dict(resp).get(outer_key)
    items = section.get(inner_key) if isinstance(section, dict) else None
    return items if isinstance(items, list) else []


def _parse_json_dict(resp: requests.Response) -> Dict[str, Any]:
    try:
        data = resp.json()
    except (ValueError, TypeError):
        return {}
    return data if isinstance(data, dict) else {}


def _iter_pug_view_info(
    node: Any, heading_path: Tuple[str, ...] = ()
) -> Iterator[Tuple[Tuple[str, ...], Dict[str, Any], List[Any]]]:
    if isinstance(node, dict):
        toc = node.get("TOCHeading")
        cur_path = heading_path + (toc.lower(),) if isinstance(toc, str) and toc else heading_path
        infos = node.get("Information")
        if isinstance(infos, list):
            for info in infos:
                if not isinstance(info, dict):
                    continue
                val = info.get("Value")
                swm_list = val.get("StringWithMarkup") if isinstance(val, dict) else None
                yield cur_path, info, swm_list if isinstance(swm_list, list) else []
        for key, value in node.items():
            if key != "Information":
                yield from _iter_pug_view_info(value, cur_path)
    elif isinstance(node, list):
        for item in node:
            yield from _iter_pug_view_info(item, heading_path)


def _extract_markup_strings(swm_list: List[Any]) -> List[str]:
    strings: List[str] = []
    for item in swm_list:
        if isinstance(item, dict) and isinstance(item.get("String"), str):
            cleaned = item["String"].strip()
            if cleaned:
                strings.append(cleaned)
    return strings


def _parse_ghs_hazard(stmt: str) -> Optional[Tuple[str, str]]:
    match = _GHS_HAZARD_RE.match(stmt)
    if not match:
        return None
    desc = match.group(2)
    # Strip trailing bracketed category annotations in O(n) without lazy regex backtracking.
    if desc.endswith("]"):
        bracket_idx = desc.find("[")
        if bracket_idx != -1:
            desc = desc[:bracket_idx]
    return match.group(1).upper(), desc.strip()


def _parse_ghs_pictogram(markup: Any) -> Optional[str]:
    if not isinstance(markup, dict):
        return None
    extra = markup.get("Extra")
    if not isinstance(extra, str) or not extra:
        return None
    url_val = markup.get("URL", "")
    if isinstance(url_val, str) and "GHS" in url_val:
        match = _GHS_PICTOGRAM_CODE_RE.search(url_val)
        if match:
            return f"{match.group(1)}-{extra.lower().replace(' ', '_')}"
    return extra


def _matches_mock_compound(comp: Dict[str, Any], query_raw: str, query_lower: str) -> bool:
    return (
        str(comp.get("cid")) == query_raw
        or any(name.lower() == query_lower for name in comp.get("names", ()))
        or any(comp.get(field, "") == query_raw for field in _MOCK_EXACT_FIELDS)
        or any(comp.get(field, "").lower() == query_lower for field in _MOCK_LOWER_FIELDS)
    )


def _default_safety() -> Dict[str, Any]:
    return {
        "signal_word": "NOT_CLASSIFIED",
        "hazard_statements": [],
        "precautionary_statements": [],
        "pictograms": [],
    }


def _default_pharmacology() -> Dict[str, Any]:
    return {
        "indications": "No approved clinical indications documented.",
        "mechanism_of_action": "No specific mechanism of action documented.",
        "targets": [],
    }


def _empty_bioassays() -> Dict[str, Any]:
    return {"total_tested": 0, "total_active": 0, "active_assays": []}


def _parse_bioassays_csv(csv_text: str, active_only: bool, max_records: int) -> Dict[str, Any]:
    reader = csv.reader(io.StringIO(csv_text))
    header = next(reader, None)
    if not header:
        return _empty_bioassays()

    col = {name: idx for idx, name in enumerate(header)}
    outcome_idx = col.get("Activity Outcome")
    aid_idx = col.get("AID")
    assay_name_idx = col.get("Assay Name")
    target_idx = col.get("Target Name")
    act_val_idx = col.get("Activity Value [uM]")
    act_name_idx = col.get("Activity Name")

    def cell(row: List[str], idx: Optional[int]) -> str:
        return row[idx].strip() if idx is not None and idx < len(row) else ""

    selected_assays: List[Dict[str, Any]] = []
    total_tested = 0
    total_active = 0

    for row in reader:
        if not row:
            continue
        total_tested += 1
        outcome = cell(row, outcome_idx)
        is_active = outcome.lower() == "active"
        if is_active:
            total_active += 1
        if (is_active or not active_only) and len(selected_assays) < max_records:
            assay_name = cell(row, assay_name_idx)
            act_val = cell(row, act_val_idx)
            fallback_activity = outcome or "Active"
            act_name = cell(row, act_name_idx) or fallback_activity
            selected_assays.append({
                "aid": _safe_int(cell(row, aid_idx), 0),
                "name": assay_name,
                "target": cell(row, target_idx) or assay_name,
                "activity": f"{act_name} ({act_val} uM)" if act_val else fallback_activity,
            })

    return {
        "total_tested": total_tested,
        "total_active": total_active,
        "active_assays": selected_assays,
    }


def is_sdf_3d(sdf_text: Optional[str]) -> bool:
    """Detect whether an SDF V2000 record declares 3D coordinates in header line 2 (cols 21-22)."""
    if not sdf_text or not isinstance(sdf_text, str):
        return False
    stream = io.StringIO(sdf_text, newline=None)
    stream.readline()
    second_line = stream.readline()
    return second_line[20:22].strip().upper() == "3D"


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

    def _prune_expired(self, now: float) -> None:
        cutoff = now - self.window_sec
        while self._timestamps and self._timestamps[0] <= cutoff:
            self._timestamps.popleft()

    def wait(self) -> None:
        with self._lock:
            now = time.monotonic()
            self._prune_expired(now)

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
                self._prune_expired(now)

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

    def close(self) -> None:
        """Close the underlying HTTP connection pool."""
        self.session.close()

    def __enter__(self) -> PubChemClient:
        return self

    def __exit__(self, *_: object) -> None:
        self.close()

    @classmethod
    def _validate_url(cls, url: str) -> None:
        parsed = urllib.parse.urlparse(url)
        if parsed.scheme != "https" or (parsed.hostname or "").lower() != cls.ALLOWED_HOST:
            raise PubChemNetworkError(f"Disallowed request target: {url}")
        if any(seg in (".", "..") for seg in parsed.path.split("/")):
            raise PubChemNetworkError(f"Invalid path segment in request target: {url}")

    @classmethod
    def _build_resolve_request(
        cls,
        name: Optional[str],
        smiles: Optional[str],
        inchi: Optional[str],
    ) -> Tuple[str, str, str, Dict[str, Any]]:
        if name is not None:
            cleaned = name.strip()
            if not cleaned:
                raise ValueError("name cannot be empty or whitespace")
            encoded = urllib.parse.quote(cleaned, safe="")
            return cleaned, "GET", f"{cls.PUG_REST_BASE}/compound/name/{encoded}/cids/JSON", {}

        for field, value in (("smiles", smiles), ("inchi", inchi)):
            if value is None:
                continue
            cleaned = value.strip()
            if not cleaned:
                raise ValueError(f"{field} cannot be empty or whitespace")
            if field == "inchi" and not cleaned.startswith("InChI="):
                raise ValueError("inchi must begin with 'InChI='")
            # Use POST so E/Z SMILES containing '/' or '\' are never split as URL paths.
            return cleaned, "POST", f"{cls.PUG_REST_BASE}/compound/{field}/cids/JSON", {"data": {field: cleaned}}

        raise ValueError("One of name, smiles, or inchi must be specified for resolution")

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
                if resp.status_code not in _REDIRECT_STATUSES:
                    break
                location = resp.headers.get("Location")
                if not location:
                    break
                next_url = urllib.parse.urljoin(current_url, location)
                self._validate_url(next_url)
                if resp.status_code == 303:
                    current_method = "GET"
                    req_kwargs.pop("data", None)
                current_url = next_url
            else:
                raise PubChemNetworkError(f"Too many redirects contacting PubChem: {url}")
        except requests.RequestException as exc:
            raise PubChemNetworkError(f"Network error contacting PubChem: {exc}") from exc

        if resp.status_code in _RATE_LIMIT_STATUSES:
            raise PubChemRateLimitError(
                f"PubChem rate limit or service unavailable (HTTP {resp.status_code})"
            )
        if resp.status_code in _UPSTREAM_ERROR_STATUSES:
            raise PubChemNetworkError(
                f"PubChem upstream server error (HTTP {resp.status_code})"
            )
        return resp

    def _load_mocks(self) -> Dict[str, Any]:
        if self._mock_cache is None:
            try:
                with open(MOCK_DATA_PATH, "r", encoding="utf-8") as f:
                    self._mock_cache = json.load(f)
            except (FileNotFoundError, IsADirectoryError):
                logger.warning("Mock data file not found at %s", MOCK_DATA_PATH)
                return {"compounds": {}}
        return self._mock_cache or {"compounds": {}}

    def _get_mock_compound(self, query: str) -> Optional[Dict[str, Any]]:
        mocks = self._load_mocks().get("compounds", {})
        query_raw = str(query).strip()
        if not query_raw:
            return None
        if query_raw in mocks:
            return copy.deepcopy(mocks[query_raw])

        query_lower = query_raw.lower()
        for comp in mocks.values():
            if _matches_mock_compound(comp, query_raw, query_lower):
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
        cleaned, method, url, req_kwargs = self._build_resolve_request(name, smiles, inchi)

        if mock:
            comp = self._get_mock_compound(cleaned)
            if comp:
                return int(comp["cid"])
            logger.error("Compound '%s' not found in synthetic mock registry", cleaned)
            return None

        try:
            resp = self._request(method, url, **req_kwargs)
        except PubChemNetworkError as exc:
            logger.error("Network error during identifier resolution: %s", exc)
            if self.mock_fallback:
                logger.info("Attempting resolution fallback against synthetic mock database")
                return self.resolve(name=name, smiles=smiles, inchi=inchi, mock=True)
            raise

        if resp.status_code == 404:
            logger.info("Identifier not found on PubChem")
            return None
        if resp.status_code != 200:
            logger.warning("PubChem resolve returned HTTP status %d", resp.status_code)
            return None

        cids = _extract_json_list(resp, "IdentifierList", "CID")
        if not cids:
            return None
        parsed_cid = _safe_int(cids[0])
        return parsed_cid if parsed_cid is not None and parsed_cid >= 1 else None

    def get_properties(self, cid: int, mock: bool = False) -> Optional[Dict[str, Any]]:
        """
        Fetches computed 2D physicochemical properties for a specified CID.
        """
        _require_positive_cid(cid)

        if mock:
            comp = self._get_mock_compound(str(cid))
            if not comp:
                return None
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

        url = f"{self.PUG_REST_BASE}/compound/cid/{cid}/property/{_PROPERTY_FIELDS_PARAM}/JSON"
        try:
            resp = self._request("GET", url)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching properties for CID %d: %s", cid, exc)
            if self.mock_fallback:
                return self.get_properties(cid, mock=True)
            raise

        if resp.status_code == 404:
            logger.warning("Properties for CID %d not found", cid)
            return None
        if resp.status_code != 200:
            logger.warning("PubChem properties endpoint returned status %d", resp.status_code)
            return None

        raw_props = _extract_json_list(resp, "PropertyTable", "Properties")
        if not raw_props or not isinstance(raw_props[0], dict):
            return None
        prop = raw_props[0]
        return {
            "cid": cid,
            "iupac_name": str(prop.get("IUPACName") or f"CID-{cid}"),
            "canonical_smiles": str(prop.get("CanonicalSMILES") or prop.get("SMILES") or ""),
            "isomeric_smiles": str(prop.get("IsomericSMILES") or prop.get("SMILES") or ""),
            "molecular_formula": str(prop.get("MolecularFormula") or ""),
            "inchi": str(prop.get("InChI") or ""),
            "inchi_key": str(prop.get("InChIKey") or ""),
            "properties": {
                "molecular_weight": _safe_float(prop.get("MolecularWeight"), 0.0),
                "xlogp": _safe_float(prop.get("XLogP"), None),
                "h_bond_donors": _safe_int(prop.get("HBondDonorCount"), 0),
                "h_bond_acceptors": _safe_int(prop.get("HBondAcceptorCount"), 0),
                "tpsa": _safe_float(prop.get("TPSA"), 0.0),
                "rotatable_bonds": _safe_int(prop.get("RotatableBondCount"), 0),
                "heavy_atoms": _safe_int(prop.get("HeavyAtomCount"), 0),
                "exact_mass": _safe_float(prop.get("ExactMass"), None),
                "complexity": _safe_float(prop.get("Complexity"), None),
            },
        }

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
        if mw > 500.0:
            violations.append(f"Molecular weight ({mw:.2f} Da) exceeds 500 Da threshold")

        xlogp = _safe_float(properties.get("xlogp"), None)
        if xlogp is not None and xlogp > 5.0:
            violations.append(f"XLogP ({xlogp:.2f}) exceeds 5.0 threshold")

        hbd = _safe_int(properties.get("h_bond_donors"), 0)
        if hbd > 5:
            violations.append(f"H-bond donors ({hbd}) exceeds 5 threshold")

        hba = _safe_int(properties.get("h_bond_acceptors"), 0)
        if hba > 10:
            violations.append(f"H-bond acceptors ({hba}) exceeds 10 threshold")

        v_count = len(violations)
        if v_count == 0:
            status, compliant = "COMPLIANT", True
        elif v_count == 1:
            status, compliant = "BORDERLINE", True
        else:
            status, compliant = "VIOLATION", False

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
        if rotb > 10:
            violations.append(f"Rotatable bond count ({rotb}) exceeds 10 threshold")

        tpsa = _safe_float(properties.get("tpsa"), 0.0)
        if tpsa > 140.0:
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
        _require_positive_cid(cid)

        if mock:
            comp = self._get_mock_compound(str(cid))
            return comp["safety"] if comp and "safety" in comp else _default_safety()

        url = f"{self.PUG_VIEW_BASE}/compound/{cid}/JSON?heading=GHS+Classification"
        try:
            resp = self._request("GET", url)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching safety data for CID %d: %s", cid, exc)
            if self.mock_fallback:
                return self.get_safety(cid, mock=True)
            raise

        if resp.status_code == 200:
            return self._parse_ghs_data(_parse_json_dict(resp))
        if resp.status_code == 404:
            logger.info("GHS classification not present for CID %d", cid)
        else:
            logger.warning("PUG View GHS endpoint returned status %d", resp.status_code)
        return _default_safety()

    def _parse_ghs_data(self, data: Dict[str, Any]) -> Dict[str, Any]:
        primary_signal = "NOT_CLASSIFIED"
        hazard_statements: List[Dict[str, str]] = []
        precautionary_statements: List[Dict[str, str]] = []
        pictograms: List[str] = []

        seen_h_codes: set[str] = set()
        seen_p_codes: set[str] = set()
        seen_pictograms: set[str] = set()

        for _, info, swm_list in _iter_pug_view_info(data):
            name = info.get("Name", "")

            if name == "Signal" and primary_signal != "DANGER":
                for text in _extract_markup_strings(swm_list):
                    signal = text.upper()
                    if signal == "DANGER":
                        primary_signal = "DANGER"
                        break
                    if signal == "WARNING":
                        primary_signal = "WARNING"

            elif name == "GHS Hazard Statements" and len(hazard_statements) < _MAX_GHS_STATEMENTS:
                for stmt in _extract_markup_strings(swm_list):
                    parsed = _parse_ghs_hazard(stmt)
                    if not parsed or parsed[0] in seen_h_codes:
                        continue
                    code, desc = parsed
                    seen_h_codes.add(code)
                    hazard_statements.append({"code": code, "statement": desc})
                    if len(hazard_statements) >= _MAX_GHS_STATEMENTS:
                        break

            elif name == "Precautionary Statement Codes" and len(precautionary_statements) < _MAX_GHS_STATEMENTS:
                for line in _extract_markup_strings(swm_list):
                    for code in _GHS_PRECAUTION_RE.findall(line):
                        if code in seen_p_codes:
                            continue
                        seen_p_codes.add(code)
                        precautionary_statements.append({
                            "code": code,
                            "statement": f"Precautionary code {code}",
                        })
                        if len(precautionary_statements) >= _MAX_GHS_STATEMENTS:
                            break
                    if len(precautionary_statements) >= _MAX_GHS_STATEMENTS:
                        break

            elif name == "Pictogram(s)":
                for item in swm_list:
                    markup_list = item.get("Markup") if isinstance(item, dict) else None
                    if not isinstance(markup_list, list):
                        continue
                    for markup in markup_list:
                        label = _parse_ghs_pictogram(markup)
                        if label and label not in seen_pictograms:
                            seen_pictograms.add(label)
                            pictograms.append(label)

        return {
            "signal_word": primary_signal,
            "hazard_statements": hazard_statements,
            "precautionary_statements": precautionary_statements,
            "pictograms": pictograms,
        }

    def get_pharmacology(self, cid: int, mock: bool = False) -> Dict[str, Any]:
        """
        Retrieves pharmacology, clinical indications, and biological targets from PUG View.
        """
        _require_positive_cid(cid)

        if mock:
            comp = self._get_mock_compound(str(cid))
            return comp["pharmacology"] if comp and "pharmacology" in comp else _default_pharmacology()

        url = f"{self.PUG_VIEW_BASE}/compound/{cid}/JSON?heading=Pharmacology"
        try:
            resp = self._request("GET", url)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching pharmacology for CID %d: %s", cid, exc)
            if self.mock_fallback:
                return self.get_pharmacology(cid, mock=True)
            raise

        if resp.status_code == 200:
            return self._parse_pharmacology_data(_parse_json_dict(resp))
        if resp.status_code == 404:
            logger.info("Pharmacology section not present for CID %d", cid)
        else:
            logger.warning("PUG View Pharmacology endpoint returned status %d", resp.status_code)
        return _default_pharmacology()

    def _parse_pharmacology_data(self, data: Dict[str, Any]) -> Dict[str, Any]:
        indications_text = ""
        moa_text = ""
        targets: List[str] = []
        seen_targets: set[str] = set()
        last_path: Optional[Tuple[str, ...]] = None
        path_str = ""

        for heading_path, info, swm_list in _iter_pug_view_info(data):
            if heading_path != last_path:
                last_path = heading_path
                path_str = " / ".join(heading_path)
            info_name = str(info.get("Name") or "").lower()

            matches_moa = not moa_text and (
                "mechanism of action" in path_str or "mechanism of action" in info_name
            )
            matches_indication = (
                not matches_moa
                and not indications_text
                and (
                    any(kw in path_str for kw in _PATH_INDICATION_KEYWORDS)
                    or any(kw in info_name for kw in _NAME_INDICATION_KEYWORDS)
                )
            )
            matches_target = len(targets) < _MAX_PHARM_TARGETS and any(
                kw in path_str or kw in info_name for kw in _TARGET_KEYWORDS
            )
            if not (matches_moa or matches_indication or matches_target):
                continue

            strings = _extract_markup_strings(swm_list)
            if not strings:
                continue

            if matches_moa:
                moa_text = strings[0]
            elif matches_indication:
                indications_text = strings[0]

            if matches_target:
                for entry in strings:
                    # Avoid capturing multi-sentence prose paragraphs as target tags.
                    if len(entry) <= _MAX_TARGET_TAG_LEN and entry not in seen_targets:
                        seen_targets.add(entry)
                        targets.append(entry)
                        if len(targets) >= _MAX_PHARM_TARGETS:
                            break

            if moa_text and indications_text and len(targets) >= _MAX_PHARM_TARGETS:
                break

        defaults = _default_pharmacology()
        return {
            "indications": indications_text or defaults["indications"],
            "mechanism_of_action": moa_text or defaults["mechanism_of_action"],
            "targets": targets,
        }

    def get_conformer_3d_with_flag(self, cid: int, mock: bool = False) -> Tuple[Optional[str], bool]:
        """
        Retrieves 3D conformer SDF (falling back to 2D SDF on 404) and returns (sdf_text, is_3d).
        """
        _require_positive_cid(cid)

        if mock:
            comp = self._get_mock_compound(str(cid))
            sdf = comp.get("conformer_3d_sdf") if comp else None
            if not sdf:
                return None, False
            return sdf, bool(comp.get("has_3d_conformer", is_sdf_3d(sdf)))

        url_3d = f"{self.PUG_REST_BASE}/compound/cid/{cid}/SDF?record_type=3d"
        try:
            resp = self._request("GET", url_3d)
            if resp.status_code == 200:
                sdf_text = resp.text
                return (sdf_text, True) if sdf_text else (None, False)
            if resp.status_code == 404:
                logger.info("3D conformer not available for CID %d; attempting 2D SDF retrieval", cid)
                resp_2d = self._request("GET", f"{self.PUG_REST_BASE}/compound/cid/{cid}/SDF")
                if resp_2d.status_code == 200:
                    sdf_2d = resp_2d.text
                    return (sdf_2d, False) if sdf_2d else (None, False)
        except PubChemNetworkError as exc:
            logger.error("Network error retrieving 3D conformer for CID %d: %s", cid, exc)
            if self.mock_fallback:
                return self.get_conformer_3d_with_flag(cid, mock=True)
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
        _require_positive_cid(cid)
        if max_records < 1:
            raise ValueError(f"max_records must be >= 1 (got {max_records})")

        if mock:
            comp = self._get_mock_compound(str(cid))
            if not comp or "bioassays" not in comp:
                return _empty_bioassays()
            bio = comp["bioassays"]
            return {**bio, "active_assays": list(bio.get("active_assays", []))[:max_records]}

        url = f"{self.PUG_REST_BASE}/compound/cid/{cid}/assaysummary/CSV"
        try:
            resp = self._request("GET", url)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching assays for CID %d: %s", cid, exc)
            if self.mock_fallback:
                return self.get_bioassays(cid, active_only=active_only, max_records=max_records, mock=True)
            raise

        if resp.status_code != 200:
            return _empty_bioassays()
        csv_text = resp.text
        return _parse_bioassays_csv(csv_text, active_only, max_records) if csv_text else _empty_bioassays()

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
        if cid is not None:
            _require_positive_cid(cid)
        elif smiles is not None and not smiles.strip():
            raise ValueError("smiles cannot be empty or whitespace")
        if not (0 <= threshold <= 100):
            raise ValueError(f"threshold must be between 0 and 100 (got {threshold})")
        if max_records < 1:
            raise ValueError(f"max_records must be >= 1 (got {max_records})")

        if mock:
            query = str(cid) if cid is not None else (smiles or "")
            comp = self._get_mock_compound(query)
            return comp["analogs"][:max_records] if comp and "analogs" in comp else []

        if cid is None and smiles is None:
            return []

        query_params = f"Threshold={threshold}&MaxRecords={max_records + 1}"
        if cid is not None:
            method = "GET"
            url = f"{self.PUG_REST_BASE}/compound/fastsimilarity_2d/cid/{cid}/cids/JSON?{query_params}"
            req_kwargs: Dict[str, Any] = {}
        else:
            method = "POST"
            url = f"{self.PUG_REST_BASE}/compound/fastsimilarity_2d/smiles/cids/JSON?{query_params}"
            req_kwargs = {"data": {"smiles": smiles.strip()}}

        try:
            resp = self._request(method, url, **req_kwargs)
        except PubChemNetworkError as exc:
            logger.error("Network error fetching similarity analogs: %s", exc)
            if self.mock_fallback:
                return self.get_similarity_analogs(
                    cid=cid, smiles=smiles, threshold=threshold, max_records=max_records, mock=True
                )
            raise

        if resp.status_code != 200:
            return []

        filtered_cids: List[int] = []
        for raw_cid in _extract_json_list(resp, "IdentifierList", "CID"):
            parsed = _safe_int(raw_cid)
            if parsed is not None and parsed >= 1 and parsed != cid:
                filtered_cids.append(parsed)
                if len(filtered_cids) >= max_records:
                    break
        return self._fetch_analog_properties(filtered_cids, threshold) if filtered_cids else []

    def _fetch_analog_properties(self, cids: List[int], base_threshold: int) -> List[Dict[str, Any]]:
        cid_str = ",".join(str(c) for c in cids)
        url = f"{self.PUG_REST_BASE}/compound/cid/{cid_str}/property/IUPACName,MolecularFormula/JSON"
        # PubChem fastsimilarity_2d guarantees hits meet >= base_threshold% without per-hit Tanimoto values.
        threshold_floor = round(base_threshold / 100.0, 2)
        try:
            resp = self._request("GET", url)
        except PubChemNetworkError:
            # Degrade optional metadata enrichment to stub CID entries once analog CIDs succeeded.
            resp = None

        if resp is not None and resp.status_code == 200:
            results: List[Dict[str, Any]] = []
            for prop in _extract_json_list(resp, "PropertyTable", "Properties"):
                if not isinstance(prop, dict):
                    continue
                p_cid = _safe_int(prop.get("CID"), 0)
                results.append({
                    "cid": p_cid,
                    "iupac_name": str(prop.get("IUPACName") or f"CID-{p_cid}"),
                    "molecular_formula": str(prop.get("MolecularFormula") or ""),
                    "similarity_score": threshold_floor,
                })
            if results:
                return results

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
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(content, encoding="utf-8")
            logger.info("Written %s to %s", label, output_path)
            return 0
        except OSError as exc:
            logger.error("Failed to write output file '%s': %s", output_path, exc)
            return 1

    _safe_print(content)
    return 0


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="PubChem API CLI Utilities for Chemical Profiling and Data Retrieval",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--mock", action="store_true", help="Force synthetic mock mode (offline)")
    subparsers = parser.add_subparsers(dest="command", required=True)

    cid_parent = argparse.ArgumentParser(add_help=False)
    cid_parent.add_argument("--cid", type=int, required=True, help="PubChem Compound ID (CID)")

    json_output_parent = argparse.ArgumentParser(add_help=False)
    json_output_parent.add_argument("-o", "--output", help="Path to write JSON output")

    cmd_res = subparsers.add_parser(
        "resolve", parents=[json_output_parent], help="Resolve chemical name/SMILES/InChI to CID"
    )
    res_group = cmd_res.add_mutually_exclusive_group(required=True)
    res_group.add_argument("--name", help="Chemical or drug name")
    res_group.add_argument("--smiles", help="SMILES string")
    res_group.add_argument("--inchi", help="InChI string")

    subparsers.add_parser(
        "properties", parents=[cid_parent, json_output_parent],
        help="Retrieve computed properties & evaluate drug-likeness",
    )
    subparsers.add_parser(
        "safety", parents=[cid_parent, json_output_parent],
        help="Retrieve GHS hazard safety classifications",
    )
    subparsers.add_parser(
        "pharmacology", parents=[cid_parent, json_output_parent],
        help="Retrieve clinical indications and mechanism of action",
    )

    cmd_conf = subparsers.add_parser(
        "conformer3d", parents=[cid_parent], help="Retrieve 3D conformer structure in SDF format"
    )
    cmd_conf.add_argument("-o", "--output", help="Path to write SDF structure output")

    cmd_assays = subparsers.add_parser(
        "assays", parents=[cid_parent, json_output_parent], help="Retrieve bioassay screening results"
    )
    cmd_assays.add_argument(
        "--active-only",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Filter for active assays only",
    )
    cmd_assays.add_argument("--max-records", type=int, default=5, help="Maximum records to retrieve")

    cmd_sim = subparsers.add_parser(
        "similarity", parents=[json_output_parent],
        help="Search for structural analogs based on 2D similarity",
    )
    sim_group = cmd_sim.add_mutually_exclusive_group(required=True)
    sim_group.add_argument("--cid", type=int, help="PubChem Compound ID (CID)")
    sim_group.add_argument("--smiles", help="SMILES string")
    cmd_sim.add_argument("--threshold", type=int, default=85, help="Tanimoto similarity threshold percentage (0-100)")
    cmd_sim.add_argument("--max-records", type=int, default=5, help="Maximum analog records")

    return parser


def _dispatch_command(client: PubChemClient, args: argparse.Namespace) -> Tuple[Optional[str], str]:
    if args.command == "resolve":
        cid = client.resolve(name=args.name, smiles=args.smiles, inchi=args.inchi, mock=args.mock)
        if cid is None:
            logger.error("Failed to resolve identifier")
            return None, "result"
        payload: Any = {"cid": cid, "query": args.name or args.smiles or args.inchi}
    elif args.command == "properties":
        prop_data = client.get_properties(args.cid, mock=args.mock)
        if not prop_data:
            logger.error("Failed to retrieve properties for CID %d", args.cid)
            return None, "result"
        prop_data["drug_likeness"] = {
            "lipinski_rule_of_five": client.evaluate_lipinski(prop_data["properties"]),
            "veber_rule": client.evaluate_veber(prop_data["properties"]),
        }
        payload = prop_data
    elif args.command == "safety":
        payload = client.get_safety(args.cid, mock=args.mock)
    elif args.command == "pharmacology":
        payload = client.get_pharmacology(args.cid, mock=args.mock)
    elif args.command == "conformer3d":
        sdf_data = client.get_conformer_3d(args.cid, mock=args.mock)
        if not sdf_data:
            logger.error("Failed to retrieve conformer SDF for CID %d", args.cid)
            return None, "3D conformer SDF"
        return sdf_data, "3D conformer SDF"
    elif args.command == "assays":
        payload = client.get_bioassays(
            args.cid,
            active_only=args.active_only,
            max_records=args.max_records,
            mock=args.mock,
        )
    else:
        payload = client.get_similarity_analogs(
            cid=args.cid,
            smiles=args.smiles,
            threshold=args.threshold,
            max_records=args.max_records,
            mock=args.mock,
        )
    return json.dumps(payload, indent=2), "result"


def main(argv: Optional[List[str]] = None) -> int:
    _configure_utf8_stdio()
    args = _build_parser().parse_args(argv)

    if args.output is not None and not args.output.strip():
        logger.error("Invalid --output: path cannot be empty or whitespace")
        return 1

    try:
        with PubChemClient(mock_fallback=False) as client:
            content, label = _dispatch_command(client, args)
    except ValueError as exc:
        logger.error("Invalid argument: %s", exc)
        return 1
    except PubChemNetworkError as exc:
        logger.error(
            "PubChem network/service error (%s). Retry later or re-run with --mock for offline mode.",
            exc,
        )
        return 2

    if content is None:
        return 1
    return _write_cli_output(args.output, content, label)


if __name__ == "__main__":
    sys.exit(main())
