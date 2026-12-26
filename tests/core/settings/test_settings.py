from __future__ import annotations

import os
from pathlib import Path

import pytest
from ase.build import bulk
from pydantic import ValidationError

from quacc import change_settings, get_settings
from quacc.recipes.emt.core import relax_job
from quacc.settings import QuaccSettings

FILE_DIR = Path(__file__).parent


def test_file(tmp_path, monkeypatch):
    with open(tmp_path / "quacc_test.yaml", "w") as f:
        f.write("GZIP_FILES: false\nWORKFLOW_ENGINE: None")
    monkeypatch.setenv("QUACC_CONFIG_FILE", os.path.join(tmp_path, "quacc_test.yaml"))

    assert QuaccSettings().GZIP_FILES is False
    assert QuaccSettings().WORKFLOW_ENGINE is None
    os.remove(tmp_path / "quacc_test.yaml")


def test_results_dir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    atoms = bulk("Cu")
    output = relax_job(atoms)
    assert "opt.traj.gz" in os.listdir(output["dir_name"])

    with change_settings({"GZIP_FILES": False}):
        output = relax_job(atoms)
        assert "opt.traj" in os.listdir(output["dir_name"])


def test_change_settings_rejects_workflow_engine():
    with (
        pytest.raises(
            ValueError, match="Cannot change the workflow engine in a context manager"
        ),
        change_settings({"WORKFLOW_ENGINE": "dask"}),
    ):
        pass


def test_env_var(monkeypatch, tmp_path):
    p = tmp_path / "my/scratch/dir"
    monkeypatch.setenv("QUACC_SCRATCH_DIR", p)
    assert p.expanduser().resolve() == QuaccSettings().SCRATCH_DIR


def test_custodian_log_level(monkeypatch):
    assert QuaccSettings().CUSTODIAN_LOG_LEVEL == "WARNING"

    monkeypatch.setenv("QUACC_CUSTODIAN_LOG_LEVEL", "ERROR")
    assert QuaccSettings().CUSTODIAN_LOG_LEVEL == "ERROR"


def test_env_var2(monkeypatch, tmp_path):
    with open(tmp_path / "quacc_test.yaml", "w") as f:
        f.write("")

    monkeypatch.setenv("QUACC_CONFIG_FILE", os.path.join(tmp_path, "quacc_test.yaml"))
    assert str(QuaccSettings().CONFIG_FILE) == str(
        Path(os.path.join(tmp_path, "quacc_test.yaml"))
    )

    monkeypatch.setenv("QUACC_WORKFLOW_ENGINE", "None")
    assert QuaccSettings().WORKFLOW_ENGINE is None

    monkeypatch.setenv("QUACC_WORKFLOW_ENGINE", "null")
    assert QuaccSettings().WORKFLOW_ENGINE is None

    monkeypatch.setenv("QUACC_WORKFLOW_ENGINE", "none")
    assert QuaccSettings().WORKFLOW_ENGINE is None

    monkeypatch.setenv("QUACC_GZIP_FILES", "False")
    assert QuaccSettings().GZIP_FILES is False

    monkeypatch.setenv("QUACC_GZIP_FILES", "false")
    assert QuaccSettings().GZIP_FILES is False


@pytest.mark.parametrize(
    "setting",
    [
        "AIMS_BIN",
        "AIMS_SPECIES_DEFAULTS",
        "ESPRESSO_BIN_DIR",
        "LOG_FILENAME",
        "ONETEP_PP_PATH",
        "QCHEM_NBO_EXE",
    ],
)
def test_path_settings_are_expanded(monkeypatch, tmp_path, setting):
    monkeypatch.setenv("QUACC_TEST_DIR", str(tmp_path))

    value = getattr(QuaccSettings(**{setting: "$QUACC_TEST_DIR/file"}), setting)
    assert value == tmp_path / "file"

    value = getattr(QuaccSettings(**{setting: "~/file"}), setting)
    assert value == Path("~/file").expanduser()


def test_yaml(tmp_path, monkeypatch):
    p = tmp_path / "my/new/scratch/dir"
    monkeypatch.delenv("QUACC_SCRATCH_DIR", raising=False)
    with open(tmp_path / "quacc_test.yaml", "w") as f:
        f.write(f"SCRATCH_DIR: {p}")
    monkeypatch.setenv("QUACC_CONFIG_FILE", os.path.join(tmp_path, "quacc_test.yaml"))
    assert p.expanduser().resolve() == QuaccSettings().SCRATCH_DIR


def test_change_settings_restores_after_invalid_value():
    original = get_settings().GZIP_FILES

    with (
        pytest.raises(ValidationError),
        change_settings({"GZIP_FILES": not original, "LOG_LEVEL": "NOT_A_LEVEL"}),
    ):
        pass

    assert get_settings().GZIP_FILES is original
