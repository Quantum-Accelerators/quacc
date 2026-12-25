from __future__ import annotations

from functools import partial
from types import SimpleNamespace

import pytest

from quacc import job
from quacc.wflow_tools.customizers import build_jobs, update_parameters


def test_build_jobs():
    def add(a, b=1):
        return a + b

    def mult(a, b=2):
        return a * b

    jobs = build_jobs({"all": {"b": 3}, "add": {"b": 4}}, add=add, mult=mult)
    assert jobs.add(1) == 5
    assert jobs.mult(2) == 6

    with pytest.raises(ValueError, match="Invalid parameter keys"):
        build_jobs({"bad": {"b": 2}}, add=add)

    with pytest.raises(ValueError, match="reserved name"):
        build_jobs(all=add)

    with pytest.raises(ValueError, match="must be keyword arguments"):
        build_jobs(add=partial(add, 1))


def test_build_jobs_all_params_override_job_defaults():
    def static_job(kspacing=None, input_data=None, relax_cell=False):
        return {
            "kspacing": kspacing,
            "input_data": input_data,
            "relax_cell": relax_cell,
        }

    jobs = build_jobs(
        {
            "all": {"kspacing": 0.1, "input_data": {"system": {"ecutwfc": 60}}},
            "other_job": {"kspacing": 0.3},
        },
        static_job=partial(
            static_job,
            kspacing=0.2,
            input_data={"system": {"occupations": "tetrahedra"}},
        ),
        other_job=static_job,
    )
    assert jobs.static_job() == {
        "kspacing": 0.1,
        "input_data": {"system": {"occupations": "tetrahedra", "ecutwfc": 60}},
        "relax_cell": False,
    }
    assert jobs.other_job() == {
        "kspacing": 0.3,
        "input_data": {"system": {"ecutwfc": 60}},
        "relax_cell": False,
    }


def test_build_jobs_decorators():
    def add(a, b=1, c=2):
        return a + b + c

    jobs = build_jobs({"add": {"b": 2}}, {"add": job()}, add=add)
    assert jobs.add(1) == 5
    assert add(1) == 4

    with pytest.raises(ValueError, match="Invalid decorator keys"):
        build_jobs(None, {"bad": job}, add=add)

    assert build_jobs(add=add).add(1) == 4


def test_update_parameters_edge_cases(monkeypatch):
    class CallableWithoutName:
        def __call__(self, value=1):
            return value

    updated = update_parameters(CallableWithoutName(), {}, decorator=None)
    assert updated.__name__ == ""
    assert updated() == 1

    monkeypatch.setattr(
        "quacc.get_settings", lambda: SimpleNamespace(WORKFLOW_ENGINE="dask")
    )
    with pytest.raises(ValueError, match="Invalid decorator name: invalid"):
        update_parameters(lambda: None, {}, decorator="invalid")
