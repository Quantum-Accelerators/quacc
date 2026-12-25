"""Functions to customize workflow steps."""

from __future__ import annotations

from copy import deepcopy
from functools import partial
from types import SimpleNamespace
from typing import TYPE_CHECKING, Literal

from quacc.utils.dicts import recursive_dict_merge

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any


def strip_decorator(func: Callable) -> Callable:
    """
    Strip the decorators from a function.

    Parameters
    ----------
    func
        The function to strip decorators from.

    Returns
    -------
    Callable
        The function with all decorators removed.
    """
    from quacc import get_settings

    settings = get_settings()

    if settings.WORKFLOW_ENGINE == "dask":
        from dask.delayed import Delayed

        from quacc.wflow_tools.decorators import Delayed_

        if isinstance(func, Delayed_):
            func = func.func
        if isinstance(func, Delayed):
            func = func.__wrapped__
            if hasattr(func, "__wrapped__"):
                # Needed for custom `@subflow` decorator
                func = func.__wrapped__

    elif settings.WORKFLOW_ENGINE == "jobflow":
        if hasattr(func, "original"):
            func = func.original  # ty: ignore[invalid-assignment]

    elif settings.WORKFLOW_ENGINE == "parsl":
        from parsl.app.python import PythonApp

        if isinstance(func, PythonApp):
            func = func.func

    elif settings.WORKFLOW_ENGINE == "prefect":
        from prefect import Flow as PrefectFlow
        from prefect import Task as PrefectTask

        if isinstance(func, PrefectTask | PrefectFlow):
            func = func.fn
        elif hasattr(func, "__wrapped__"):
            func = func.__wrapped__

    elif settings.WORKFLOW_ENGINE == "redun":
        from redun import Task as RedunTask

        if isinstance(func, RedunTask):
            func = func.func

    elif settings.WORKFLOW_ENGINE == "ray" and hasattr(func, "__wrapped__"):
        func = func.__wrapped__  # ty: ignore[invalid-assignment]

    return func


def redecorate(func: Callable, decorator: Callable | None) -> Callable:
    """
    Redecorate a pre-decorated function with a custom decorator.

    Parameters
    ----------
    func
        The pre-decorated function.
    decorator
        The new decorator to apply. If `None`, the function is stripped of its
        decorators.

    Returns
    -------
    Callable
        The newly decorated function.
    """
    func = strip_decorator(func)
    return func if decorator is None else decorator(func)


def update_parameters(
    func: Callable,
    params: dict[str, Any],
    decorator: Literal["job", "flow", "subflow"] | None = "job",
) -> Callable:
    """
    Update the parameters of a (potentially decorated) function.

    Parameters
    ----------
    func
        The function to update.
    params
        The parameters and associated values to update.
    decorator
        The decorator associated with `func`.

    Returns
    -------
    Callable
        The updated function.
    """
    from quacc import flow, get_settings, job, subflow

    settings = get_settings()

    if decorator and settings.WORKFLOW_ENGINE in ("dask", "ray"):
        if decorator == "job":
            decorator_func = job
        elif decorator == "flow":
            decorator_func = flow
        elif decorator == "subflow":
            decorator_func = subflow
        else:
            raise ValueError(
                f"Invalid decorator name: {decorator}. Valid names are: 'job', 'flow', 'subflow'"
            )
        func = strip_decorator(func)
        return decorator_func(partial(func, **params))

    partial_fn = partial(func, **params)
    # Assigning a __name__ allows monty's jsanitize function to work correctly
    # with this partial function.
    if hasattr(func, "name"):
        vars(partial_fn)["__name__"] = func.name
    elif hasattr(func, "__name__"):
        vars(partial_fn)["__name__"] = func.__name__
    else:
        vars(partial_fn)["__name__"] = ""

    return partial_fn


def build_jobs(
    job_params: dict[str, dict[str, Any]] | None = None,
    job_decorators: dict[str, Callable | None] | None = None,
    /,
    **jobs: Callable,
) -> SimpleNamespace:
    """
    Name, set defaults for, and customize the jobs of a flow in one place.

    Parameters
    ----------
    job_params
        User overrides of parameters to apply to each job. The keys of this
        dictionary correspond to the names in `jobs`. If the key `"all"` is
        present, its parameters are applied to every job before job-specific
        parameters. If the value is `None`, no parameters are applied to that job.
        All overrides, including those under `"all"`, take priority over the
        recipe defaults. Parameters are merged with
        [quacc.utils.dicts.recursive_dict_merge][], so nested dictionaries are
        merged rather than replaced.
    job_decorators
        Custom decorators to apply to each job. The keys of this dictionary
        correspond to the names in `jobs`. If the key `"all"` is present, its
        decorator is applied to every job before job-specific decorators. A value
        of `None` strips the existing decorator from that job.
    **jobs
        Each step of the flow, keyed by its public name. Pass a job, or a
        `functools.partial` of a job with keyword arguments as recipe defaults.

    Returns
    -------
    SimpleNamespace
        The customized jobs, accessible as attributes by name.
    """
    job_params = job_params or {}
    job_decorators = job_decorators or {}
    names = list(jobs)

    if "all" in jobs:
        raise ValueError("Invalid function name: 'all' is a reserved name.")
    if bad_keys := [k for k in job_decorators if k not in jobs and k != "all"]:
        raise ValueError(f"Invalid decorator keys: {bad_keys}. Valid keys are: {names}")
    if bad_keys := [k for k in job_params if k not in jobs and k != "all"]:
        raise ValueError(f"Invalid parameter keys: {bad_keys}. Valid keys are: {names}")

    built = {}
    for name, job_ in jobs.items():
        func, defaults = job_, {}
        if isinstance(job_, partial):
            if job_.args:
                raise ValueError(f"Defaults for '{name}' must be keyword arguments.")
            func, defaults = job_.func, job_.keywords

        func_ = deepcopy(func)
        if "all" in job_decorators:
            func_ = redecorate(func_, job_decorators["all"])
        if name in job_decorators:
            func_ = redecorate(func_, job_decorators[name])

        # User overrides always take priority over the recipe defaults, so one
        # under "all" must also override a job-specific default.
        params = recursive_dict_merge(
            defaults, job_params.get("all"), job_params.get(name)
        )
        if params:
            func_ = update_parameters(func_, params)
        built[name] = func_

    return SimpleNamespace(**built)
