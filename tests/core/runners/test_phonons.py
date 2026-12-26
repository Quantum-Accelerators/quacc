from __future__ import annotations

import pytest

from quacc.runners.phonons import PhonopyRunner

pytest.importorskip("phonopy")
pytest.importorskip("seekpath")


class _FailingPhonon:
    def produce_force_constants(self):
        raise RuntimeError("boom")


def test_failed_run_is_moved(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    runner = PhonopyRunner()

    with pytest.raises(RuntimeError, match="boom"):
        runner.run_phonopy(_FailingPhonon(), [])

    assert not runner.tmpdir.exists()
    assert runner.tmpdir.with_name(
        runner.tmpdir.name.replace("tmp-", "failed-")
    ).is_dir()
