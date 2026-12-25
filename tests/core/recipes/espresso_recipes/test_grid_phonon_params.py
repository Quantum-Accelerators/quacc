from __future__ import annotations

from copy import deepcopy
from typing import Any

import pytest

from quacc.recipes.espresso import phonons


@pytest.mark.parametrize("key", [None, "all", "ph_job"])
def test_grid_phonon_job_input_data(
    monkeypatch: pytest.MonkeyPatch, key: str | None
) -> None:
    """The grid jobs keep the recipe defaults alongside any user input_data."""
    calls: list[dict[str, Any]] = []

    def run_and_summarize(*, calc_swaps: dict[str, Any], **kwargs: Any) -> dict:
        calls.append(deepcopy(calc_swaps))
        return {
            "dir_name": "prev",
            "parameters": {"input_data": {"inputph": {"outdir": "out"}}},
            "results": {1: {"qpoint": (0, 0, 0), "representations": [1]}},
        }

    monkeypatch.setattr(phonons, "run_and_summarize", run_and_summarize)
    monkeypatch.setattr(phonons, "grid_copy_files", lambda *args: {})
    monkeypatch.setattr(phonons, "grid_prepare_repr", lambda *args: [[1]])
    user = {"input_data": {"inputph": {"tr2_ph": 1e-16}}}

    phonons.grid_phonon_flow(job_params={key: user} if key else None)

    inputph = calls[1]["input_data"]["inputph"]
    assert inputph["recover"] is True
    assert inputph["lqdir"] is True
    assert inputph["low_directory_check"] is True
    assert inputph.get("tr2_ph") == (1e-16 if key else None)
