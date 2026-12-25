from __future__ import annotations

import os
import subprocess
import sys

import pytest


def _run(config_file, *args):
    env = {k: v for k, v in os.environ.items() if not k.startswith("QUACC_")}
    env["QUACC_CONFIG_FILE"] = str(config_file)
    return subprocess.run(
        [sys.executable, "-m", "quacc._cli.quacc", *args],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.parametrize(
    ("contents", "key"),
    [
        ("GZIP_FILE: false\n", "GZIP_FILE"),
        ("GZIP_FILES: maybe\n", "GZIP_FILES"),
        ("WORKFLOW_ENGINE: nonsense\n", "WORKFLOW_ENGINE"),
    ],
)
def test_unset_recovers_from_invalid_file(tmp_path, contents, key):
    config_file = tmp_path / "quacc.yaml"
    config_file.write_text(contents)

    response = _run(config_file, "unset", key)

    assert response.returncode == 0, response.stderr
    assert key not in config_file.read_text()


def test_missing_engine(tmp_path, monkeypatch):
    # A stand-in for an engine that is configured but not installed
    config_file = tmp_path / "quacc.yaml"
    config_file.write_text("WORKFLOW_ENGINE: parsl\n")
    (tmp_path / "run.py").write_text(
        "import importlib.util as u\n"
        "find = u.find_spec\n"
        "u.find_spec = lambda name, *a: None if name == 'parsl' else find(name, *a)\n"
        "from quacc._cli.quacc import app\n"
        "app()\n"
    )
    env = os.environ | {"QUACC_CONFIG_FILE": str(config_file)}
    env.pop("QUACC_WORKFLOW_ENGINE", None)

    def run(*args):
        return subprocess.run(
            [sys.executable, str(tmp_path / "run.py"), *args],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )

    response = run("set", "WORKFLOW_ENGINE", "parsl")
    assert response.returncode == 0, response.stderr
    assert "parsl is not installed" in response.stdout

    response = run("unset", "WORKFLOW_ENGINE")
    assert response.returncode == 0, response.stderr
    assert "WORKFLOW_ENGINE" not in config_file.read_text()
