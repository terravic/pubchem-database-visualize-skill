"""
Shared Pytest Fixtures and Environment Configuration
"""

import json
from pathlib import Path
import sys

import pytest

TEST_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = TEST_DIR.parent
SCRIPTS_DIR = PROJECT_ROOT / "scripts"
ASSETS_DIR = PROJECT_ROOT / "assets"

# Ensure scripts directory is in python search path
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from pubchem_api import PubChemClient
import run_pipeline

PROXY_ENV_VARS = (
    "HTTP_PROXY",
    "HTTPS_PROXY",
    "ALL_PROXY",
    "NO_PROXY",
    "http_proxy",
    "https_proxy",
    "all_proxy",
    "no_proxy",
)


@pytest.fixture(autouse=True)
def isolate_test_environment(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Strip ambient proxy env vars and redirect license path so tests stay hermetic on read-only checkouts."""
    for var in PROXY_ENV_VARS:
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setattr(
        run_pipeline,
        "LICENSE_PATH",
        tmp_path / ".licenses" / "pubchem_database_visualize_LICENSE.txt",
    )


@pytest.fixture(scope="session")
def project_root() -> Path:
    return PROJECT_ROOT


@pytest.fixture(scope="session")
def mock_dataset_path() -> Path:
    return ASSETS_DIR / "synthetic_mocks.json"


@pytest.fixture(scope="session")
def mock_data(mock_dataset_path: Path) -> dict:
    with open(mock_dataset_path, "r", encoding="utf-8") as f:
        return json.load(f)


@pytest.fixture
def mock_client() -> PubChemClient:
    return PubChemClient()
