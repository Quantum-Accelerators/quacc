from __future__ import annotations

from functools import lru_cache

from quacc.recipes.mlip._base import _thaw, freezeargs


def test_freezeargs_nested():
    calls = []

    @freezeargs
    @lru_cache
    def func(**kwargs):
        calls.append(kwargs)
        return {k: _thaw(v) for k, v in kwargs.items()}

    overrides = {"backbone": {"layers": [1, {"a": 2}]}}

    assert func(overrides=overrides) == {"overrides": overrides}
    func(overrides={"backbone": {"layers": [1, {"a": 2}]}})
    assert len(calls) == 1

    # A list and a tuple are different arguments
    assert func(x=[1])["x"] == [1]
    assert func(x=(1,))["x"] == (1,)
