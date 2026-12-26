from __future__ import annotations

import pytest

pytest.importorskip("openbabel")

from custodian import Custodian

from quacc.calculators.qchem.qchem_custodian import run_custodian


def mock_custodian_run(*args, **kwargs):
    """Instead of running Custodian, we will mock it to return True when .run() is called."""

    class MockRun:
        """Mock Custodian run() function"""

        @staticmethod
        def run():
            return True

    return MockRun()


@pytest.fixture(autouse=True)
def patch_custodian_run(monkeypatch):
    """Monkeypatch the Custodian.run() function so that it doesn't actually launch Custodian during a test."""
    monkeypatch.setattr(Custodian, "run", mock_custodian_run)


def test_run_qchem_custodian(monkeypatch):
    run_custodian()

    run_custodian(
        qchem_cores=40,
        qchem_cmd="qchem -save",
        qchem_local_scratch="/not_tmp",
        qchem_custodian_max_errors=20,
    )

    run_custodian(qchem_use_error_handlers=False)


@pytest.mark.parametrize("nbo_exe", [None, "/path/to/nbo"])
def test_run_qchem_custodian_nbo_exe(monkeypatch, nbo_exe):
    from custodian.qchem.jobs import QCJob

    seen = {}
    original_init = QCJob.__init__

    def record_init(self, *args, **kwargs):
        seen.update(kwargs)
        original_init(self, *args, **kwargs)

    monkeypatch.setattr(QCJob, "__init__", record_init)

    run_custodian(qchem_nbo_exe=nbo_exe)

    # Custodian checks for None to report a missing executable
    assert seen["nboexe"] == nbo_exe
