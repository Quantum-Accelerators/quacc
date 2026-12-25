from __future__ import annotations

import asyncio
import sys
from types import ModuleType, SimpleNamespace

from quacc import change_settings, flow, get_settings, job, subflow
from quacc.wflow_tools.context import NodeType, get_context_path, tracked


def test_decorators(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    @job
    def add(a, b):
        return a + b

    @job
    def mult(a, b):
        return a * b

    @job
    def make_more(val):
        return [val] * 3

    @subflow
    def add_distributed(vals, c):
        return [add(val, c) for val in vals]

    @flow
    def workflow(a, b, c):
        return mult(add(a, b), c)

    @flow
    def dynamic_workflow(a, b, c):
        result1 = add(a, b)
        result2 = make_more(result1)
        return add_distributed(result2, c)

    assert add(1, 2) == 3
    assert mult(1, 2) == 2
    assert workflow(1, 2, 3) == 9
    assert dynamic_workflow(1, 2, 3) == [6, 6, 6]


def test_decorators_v2(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    @job()
    def add(a, b):
        return a + b

    @job()
    def mult(a, b):
        return a * b

    @job()
    def make_more(val):
        return [val] * 3

    @subflow()
    def add_distributed(vals, c):
        return [add(val, c) for val in vals]

    @flow()
    def workflow(a, b, c):
        return mult(add(a, b), c)

    @flow()
    def dynamic_workflow(a, b, c):
        result1 = add(a, b)
        result2 = make_more(result1)
        return add_distributed(result2, c)

    assert add(1, 2) == 3
    assert mult(1, 2) == 2
    assert workflow(1, 2, 3) == 9
    assert dynamic_workflow(1, 2, 3) == [6, 6, 6]


def test_decorators_v3(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    def add(a, b):
        return a + b

    def mult(a, b):
        return a * b

    def make_more(val):
        return [val] * 3

    def add_distributed(vals, c):
        return [job(add)(val, c) for val in vals]

    def workflow(a, b, c):
        return job(mult)(job(add)(a, b), c)

    def dynamic_workflow(a, b, c):
        result1 = job(add)(a, b)
        result2 = job(make_more)(result1)
        return subflow(add_distributed)(result2, c)

    assert job(add)(1, 2) == 3
    assert job(mult)(1, 2) == 2
    assert flow(workflow)(1, 2, 3) == 9
    assert flow(dynamic_workflow)(1, 2, 3) == [6, 6, 6]


def test_tracked_async_function():
    @tracked(NodeType.JOB)
    async def add(a, b):
        return a + b

    assert asyncio.run(add(1, 2)) == 3


def test_tracked_async_function_keeps_context(tmp_path):
    @tracked(NodeType.JOB)
    async def get_path():
        await asyncio.sleep(0)
        return get_context_path()

    with change_settings({"NESTED_RESULTS": True, "RESULTS_DIR": tmp_path}):
        assert asyncio.run(get_path()).startswith("get_path-")
        assert get_context_path() == ""


def test_async_job_settings_swap():
    async def read_gzip(n_waits):
        for _ in range(n_waits):
            await asyncio.sleep(0)
        return get_settings().GZIP_FILES

    async def main():
        swapped = job(read_gzip, settings_swap={"GZIP_FILES": False})
        # The unswapped job reads the setting while the swapped one is suspended
        return await asyncio.gather(swapped(2), job(read_gzip)(1))

    # The swap applies to the decorated job only, even while the two interleave
    assert asyncio.run(main()) == [False, True]
    assert get_settings().GZIP_FILES is True


def test_ray_subflow_target_resolves_result(monkeypatch):
    class ObjectRef:
        def __init__(self, value):
            self.value = value

    class FakeRemote:
        def __init__(self, func):
            self.func = func

        def remote(self, *args, **kwargs):
            return ObjectRef(self.func(*args, **kwargs))

    fake_ray = ModuleType("ray")
    fake_ray.ObjectRef = ObjectRef
    fake_ray.get = lambda value: value.value
    fake_ray.remote = FakeRemote
    monkeypatch.setitem(sys.modules, "ray", fake_ray)
    monkeypatch.setattr(
        "quacc.get_settings", lambda: SimpleNamespace(WORKFLOW_ENGINE="ray")
    )

    @subflow
    def increment(value):
        return value + 1

    assert increment(ObjectRef(1)).result() == 2


def test_ray_job_resolves_nested_inputs(monkeypatch):
    class ObjectRef:
        def __init__(self, value):
            self.value = value

    class FakeRemote:
        def __init__(self, func):
            self.func = func

        def remote(self, *args, **kwargs):
            return ObjectRef(self.func(*args, **kwargs))

    fake_ray = ModuleType("ray")
    fake_ray.ObjectRef = ObjectRef
    fake_ray.get = lambda value: value.value
    fake_ray.remote = FakeRemote
    monkeypatch.setitem(sys.modules, "ray", fake_ray)
    monkeypatch.setattr(
        "quacc.get_settings", lambda: SimpleNamespace(WORKFLOW_ENGINE="ray")
    )

    @job
    def identity(value):
        return value

    value = {"source": ObjectRef("resolved"), "filenames": [ObjectRef("*.txt")]}
    assert identity(value).result() == {"source": "resolved", "filenames": ["*.txt"]}
