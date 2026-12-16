"""
Shared Pytest Fixtures and Environment Configuration
"""

from collections.abc import Iterator
from pathlib import Path
import sys

import pytest

TEST_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = TEST_DIR.parent
SCRIPTS_DIR = PROJECT_ROOT / "scripts"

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


@pytest.fixture
def mock_client() -> Iterator[PubChemClient]:
    with PubChemClient() as client:
        yield client


@pytest.fixture
def live_client(monkeypatch: pytest.MonkeyPatch) -> Iterator[PubChemClient]:
    with PubChemClient() as client:
        monkeypatch.setattr(client.rate_limiter, "wait", lambda: None)
        yield client
