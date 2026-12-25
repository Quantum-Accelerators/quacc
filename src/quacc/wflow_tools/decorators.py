"""Workflow decorators."""

from __future__ import annotations

from collections.abc import Callable
from functools import partial, update_wrapper, wraps
from inspect import Parameter, signature
from typing import TYPE_CHECKING, Any, ParamSpec, TypeVar, overload

from monty.json import MSONable

from quacc.settings import change_settings_wrap
from quacc.wflow_tools.context import NodeType, tracked

if TYPE_CHECKING:
    from quacc.settings import QuaccSettings

Job = Callable[..., Any]
Flow = Callable[..., Any]
Subflow = Callable[..., Any]
P = ParamSpec("P")
R = TypeVar("R")


@overload
def job[**P, R](_func: Callable[P, R], **kwargs: Any) -> Callable[P, R]: ...


@overload
def job(
    _func: None = None, **kwargs: Any
) -> Callable[[Callable[P, R]], Callable[P, R]]: ...


def job(_func: Callable[..., Any] | None = None, **kwargs: Any) -> Job:
    """
    Decorator for individual compute jobs. This is a `#!Python @job` decorator. Think of
    each `#!Python @job`-decorated function as an individual SLURM job, if that helps.

    | Quacc | Parsl        | Dask      | Prefect | Redun  | Jobflow |
    | ----- | ------------ | --------- | ------- | ------ | ------- |
    | `job` | `python_app` | `delayed` | `task`  | `task` | `job`   |

    All `#!Python @job`-decorated functions are transformed into their corresponding
    decorator.

    ```python
    from quacc import job


    @job
    def add(a, b):
        return a + b


    add(1, 2)
    ```

    ... is the same as doing

    === "Dask"

        ```python
        from dask import delayed


        @delayed
        def add(a, b):
            return a + b


        add(1, 2)
        ```

    === "Parsl"

        ```python
        from parsl import python_app


        @python_app
        def add(a, b):
            return a + b


        add(1, 2)
        ```

    === "Prefect"

        ```python
        from prefect import task


        @task
        def add(a, b):
            return a + b


        add.submit(1, 2)
        ```

    === "Redun"

        ```python
        from redun import task


        @task
        def add(a, b):
            return a + b


        add(1, 2)
        ```

    === "Jobflow"

        ```python
        import jobflow as jf


        @jf.job
        def add(a, b):
            return a + b


        add(1, 2)
        ```

    Parameters
    ----------
    _func
        The function to decorate. This is not meant to be supplied by the user.
    **kwargs
        Keyword arguments to pass to the workflow engine decorator.

    Returns
    -------
    Job
        The @job-decorated function.
    """
    from quacc import get_settings

    settings = get_settings()

    if _func is None:
        return partial(job, **kwargs)

    if changes := kwargs.pop("settings_swap", {}):
        _func = change_settings_wrap(_func, changes)

    if settings.WORKFLOW_ENGINE == "dask":
        from dask import delayed

        # See https://github.com/dask/dask/issues/10733

        @wraps(_func)
        def wrapper(*f_args: Any, **f_kwargs: Any) -> Any:
            assert _func is not None
            return _func(*f_args, **f_kwargs)

        return Delayed_(delayed(wrapper, **kwargs))

    elif settings.WORKFLOW_ENGINE == "jobflow":
        if changes:
            _func = _SettingsSwap(_func.__wrapped__, changes)  # ty: ignore[missing-attribute]
        return _get_jobflow_wrapped_func(_func, **kwargs)
    elif settings.WORKFLOW_ENGINE == "parsl":
        from parsl import python_app

        wrapped_fn = _get_parsl_wrapped_func(_func, kwargs)

        return python_app(wrapped_fn, **kwargs)
    elif settings.WORKFLOW_ENGINE == "redun":
        from redun import task as redun_task

        return redun_task(namespace=_func.__module__, **kwargs)(_func)
    elif settings.WORKFLOW_ENGINE == "prefect":
        from prefect import task as prefect_task

        if settings.PREFECT_AUTO_SUBMIT:

            @wraps(_func)
            def wrapper(*f_args: Any, **f_kwargs: Any) -> Any:
                assert _func is not None
                decorated = prefect_task(_func, **kwargs)
                return decorated.submit(*f_args, **f_kwargs)

            return wrapper
        else:
            return prefect_task(_func, **kwargs)
    elif settings.WORKFLOW_ENGINE == "ray":
        import ray

        _ray_target = _wrap_ray_target(_wrap_partial_for_ray(_func), ray)

        remote_func = (
            ray.remote(**kwargs)(_ray_target) if kwargs else ray.remote(_ray_target)
        )

        @wraps(_ray_target)
        def wrapper(*f_args: Any, **f_kwargs: Any) -> RayFuture:
            f_args = tuple(_unwrap_ray_future(a) for a in f_args)
            f_kwargs = {k: _unwrap_ray_future(v) for k, v in f_kwargs.items()}
            return RayFuture(remote_func.remote(*f_args, **f_kwargs))

        return wrapper
    else:
        _func = tracked(NodeType.JOB)(_func)
        return _func


@overload
def flow[**P, R](_func: Callable[P, R], **kwargs: Any) -> Callable[P, R]: ...


@overload
def flow(
    _func: None = None, **kwargs: Any
) -> Callable[[Callable[P, R]], Callable[P, R]]: ...


def flow(_func: Callable[..., Any] | None = None, **kwargs: Any) -> Flow:
    """
    Decorator for workflows, which consist of at least one compute job. This is a
    `#!Python @flow` decorator.

    | Quacc  | Parsl     | Dask      | Prefect | Redun  | Jobflow   |
    | ------ | --------- | --------- | ------- | ------ | --------- |
    | `flow` | No effect | No effect | `flow`  | `task` | No effect |

    All `#!Python @flow`-decorated functions are transformed into their corresponding
    decorator.

    ```python
    from quacc import flow, job


    @job
    def add(a, b):
        return a + b


    @flow
    def workflow(a, b, c):
        return add(add(a, b), c)


    workflow(1, 2, 3)
    ```

    ... is the same as doing

    === "Dask"

        ```python
        from dask import delayed


        @delayed
        def add(a, b):
            return a + b


        def workflow(a, b, c):
            return add(add(a, b), c)


        workflow(1, 2, 3)
        ```

    === "Parsl"

        ```python
        from parsl import python_app


        @python_app
        def add(a, b):
            return a + b


        def workflow(a, b, c):
            return add(add(a, b), c)


        workflow(1, 2, 3)
        ```

    === "Prefect"

        ```python
        from prefect import flow, task


        @task
        def add(a, b):
            return a + b


        @flow
        def workflow(a, b, c):
            return add.submit(add.submit(a, b), c)


        workflow(1, 2, 3)
        ```

    === "Redun"

        ```python
        from redun import task


        @task
        def add(a, b):
            return a + b


        @task
        def workflow(a, b, c):
            return add(add(a, b), c)


        workflow(1, 2, 3)
        ```

    === "Jobflow"

        !!! Warning

            This decorator is not meant to be used with Jobflow at this time.

    Parameters
    ----------
    _func
        The function to decorate. This is not meant to be supplied by the user.
    **kwargs
        Keyword arguments to pass to the decorator.

    Returns
    -------
    Flow
        The `#!Python @flow`-decorated function.
    """
    from quacc import get_settings

    settings = get_settings()

    if _func is None:
        return partial(flow, **kwargs)

    elif settings.WORKFLOW_ENGINE == "redun":
        from redun import task as redun_task

        return redun_task(namespace=_func.__module__, **kwargs)(_func)
    elif settings.WORKFLOW_ENGINE == "prefect":
        return _get_prefect_wrapped_flow(_func, settings, **kwargs)
    elif settings.WORKFLOW_ENGINE == "jobflow":
        return _get_jobflow_wrapped_flow(_func)
    else:
        return tracked(NodeType.FLOW)(_func)


@overload
def subflow[**P, R](_func: Callable[P, R], **kwargs: Any) -> Callable[P, R]: ...


@overload
def subflow(
    _func: None = None, **kwargs: Any
) -> Callable[[Callable[P, R]], Callable[P, R]]: ...


def subflow(_func: Callable[..., Any] | None = None, **kwargs: Any) -> Subflow:
    """
    Decorator for (dynamic) sub-workflows. This is a `#!Python @subflow` decorator.

    | Quacc     | Parsl      | Dask      | Prefect | Redun  | Jobflow   |
    | --------- | ---------- | --------- | ------- |------- | --------- |
    | `subflow` | `join_app` | `delayed` | `flow`  | `task` | No effect |

    All `#!Python @subflow`-decorated functions are transformed into their corresponding
    decorator.

    ```python
    import random
    from quacc import flow, job, subflow


    @job
    def add(a, b):
        return a + b


    @job
    def make_more(val):
        return [val] * random.randint(2, 5)


    @subflow
    def add_distributed(vals, c):
        return [add(val, c) for val in vals]


    @flow
    def workflow(a, b, c):
        result1 = add(a, b)
        result2 = make_more(result1)
        return add_distributed(result2, c)


    workflow(1, 2, 3)
    ```

    ... is the same as doing

    === "Dask"

        It's complicated... see the source code.

    === "Parsl"

        ```python
        import random
        from parsl import join_app, python_app


        @python_app
        def add(a, b):
            return a + b


        @python_app
        def make_more(val):
            return [val] * random.randint(2, 5)


        @join_app
        def add_distributed(vals, c):
            return [add(val, c) for val in vals]


        def workflow(a, b, c):
            result1 = add(a, b)
            result2 = make_more(result1)
            return add_distributed(result2, c)


        workflow(1, 2, 3)
        ```

    === "Prefect"

        ```python
        import random
        from prefect import flow, task


        @task
        def add(a, b):
            return a + b


        @task
        def make_more(val):
            return [val] * random.randint(2, 5)


        @flow
        def add_distributed(vals, c):
            return [add.submit(val, c) for val in vals]


        @flow
        def workflow(a, b, c):
            result1 = add.submit(a, b)
            result2 = make_more.submit(result1)
            return add_distributed(result2, c)


        workflow(1, 2, 3)
        ```

    === "Redun"

        ```python
        import random
        from redun import task


        @task
        def add(a, b):
            return a + b


        @task
        def make_more(val):
            return [val] * random.randint(2, 5)


        @task
        def add_distributed(vals, c):
            return [add(val, c) for val in vals]


        @task
        def workflow(a, b, c):
            result1 = add(a, b)
            result2 = make_more(result1)
            return add_distributed(result2, c)


        workflow(1, 2, 3)
        ```

    === "Jobflow"

        !!! Warning

            This decorator is not meant to be used with Jobflow at this time.

    Parameters
    ----------
    _func
        The function to decorate. This is not meant to be supplied by the user.
    **kwargs
        Keyword arguments to pass to the decorator.

    Returns
    -------
    callable
        The decorated function.
    """
    from quacc import get_settings

    settings = get_settings()

    if _func is None:
        return partial(subflow, **kwargs)

    elif settings.WORKFLOW_ENGINE == "dask":
        from dask.delayed import delayed
        from dask.distributed import worker_client

        # See https://github.com/dask/dask/issues/10733

        @wraps(_func)
        def wrapper(*f_args: Any, **f_kwargs: Any) -> Any:
            with worker_client() as client:
                assert _func is not None
                futures = client.compute(_func(*f_args, **f_kwargs))
                return client.gather(futures)

        return delayed(wrapper, **kwargs)
    elif settings.WORKFLOW_ENGINE == "parsl":
        from parsl import join_app, python_app

        # Parsl join_app only supports returning a list (or single) future, not
        # a dict. To support dict returns, we unpack the futures as individual
        # positional args to a python_app (Parsl resolves direct args) and
        # reconstruct the dict from the resolved values.
        collect_app = python_app(
            lambda key, *values: dict(zip(key, values, strict=False))
        )

        @wraps(_func)
        def dict_aware_wrapper(*f_args: Any, **f_kwargs: Any) -> Any:
            assert _func is not None
            result = _func(*f_args, **f_kwargs)
            if isinstance(result, dict):
                keys = list(result.keys())
                value_futures = list(result.values())
                return collect_app(keys, *value_futures)
            return result

        wrapped_fn = _get_parsl_wrapped_func(dict_aware_wrapper, kwargs)

        return join_app(wrapped_fn, **kwargs)
    elif settings.WORKFLOW_ENGINE == "prefect":
        return _get_prefect_wrapped_flow(_func, settings, **kwargs)
    elif settings.WORKFLOW_ENGINE == "redun":
        from redun import task as redun_task

        return redun_task(namespace=_func.__module__, **kwargs)(_func)
    elif settings.WORKFLOW_ENGINE == "jobflow":
        return _get_jobflow_wrapped_subflow(_func, **kwargs)
    elif settings.WORKFLOW_ENGINE == "ray":
        import ray

        target_func = _wrap_ray_target(_wrap_partial_for_ray(_func), ray)

        @wraps(target_func)
        def _ray_subflow_target(*f_args: Any, **f_kwargs: Any) -> Any:
            return _resolve_ray_subflow_result(target_func(*f_args, **f_kwargs), ray)

        remote_subflow = (
            ray.remote(**kwargs)(_ray_subflow_target)
            if kwargs
            else ray.remote(_ray_subflow_target)
        )

        @wraps(target_func)
        def wrapper(*f_args: Any, **f_kwargs: Any) -> RayFuture:
            f_args = tuple(_unwrap_ray_future(a) for a in f_args)
            f_kwargs = {k: _unwrap_ray_future(v) for k, v in f_kwargs.items()}
            return RayFuture(remote_subflow.remote(*f_args, **f_kwargs))

        return wrapper
    else:
        _func = tracked(NodeType.SUBFLOW)(_func)
        return _func


def _get_parsl_wrapped_func(
    func: Callable, decorator_kwargs: dict[str, Any]
) -> Callable:
    """
    Wrap a function to handle special Parsl arguments.

    Parameters
    ----------
    func
        The function to wrap.
    decorator_kwargs
        Decorator keyword arguments, including Parsl-specific ones that
        are meant to be passed to the underlying function. The `walltime`
        and `parsl_resource_specification` arguments will be injected
        into the function call and removed from the decorator arguments.

    Returns
    -------
    callable
        The wrapped function.
    """
    walltime = decorator_kwargs.pop("walltime", None)
    parsl_resource_specification = decorator_kwargs.pop(
        "parsl_resource_specification", {}
    )

    @wraps(func)
    def wrapper(
        *f_args: object,
        walltime: object = walltime,  # noqa: ARG001
        parsl_resource_specification: object = parsl_resource_specification,  # noqa: ARG001
        **f_kwargs: Any,
    ) -> object:
        return func(*f_args, **f_kwargs)

    # Parsl reads the special arguments from the signature, which `@wraps` would
    # otherwise report as that of `func`
    sig = signature(func)
    special = {
        "walltime": walltime,
        "parsl_resource_specification": parsl_resource_specification,
    }
    params = [p for p in sig.parameters.values() if p.name not in special]
    end = len(params)
    if params and params[-1].kind == Parameter.VAR_KEYWORD:
        end -= 1
    params[end:end] = [
        Parameter(name, Parameter.KEYWORD_ONLY, default=default)
        for name, default in special.items()
    ]
    wrapper.__signature__ = sig.replace(parameters=params)  # ty: ignore[missing-attribute]
    return wrapper


def _get_prefect_wrapped_flow(
    _func: Callable, settings: QuaccSettings, **kwargs: Any
) -> Callable:
    from prefect import flow as prefect_flow
    from prefect.futures import resolve_futures_to_results
    from prefect.utilities.asyncutils import is_async_fn

    if is_async_fn(_func):
        if settings.PREFECT_RESOLVE_FLOW_RESULTS:

            @wraps(_func)
            async def async_wrapper(*f_args: Any, **f_kwargs: Any) -> Any:
                result = await _func(*f_args, **f_kwargs)
                return resolve_futures_to_results(result)

            return prefect_flow(validate_parameters=False, **kwargs)(async_wrapper)

        else:
            return prefect_flow(validate_parameters=False, **kwargs)(_func)
    else:
        if settings.PREFECT_RESOLVE_FLOW_RESULTS:

            @wraps(_func)
            def sync_wrapper(*f_args: Any, **f_kwargs: Any) -> Any:
                result = _func(*f_args, **f_kwargs)
                return resolve_futures_to_results(result)

            return prefect_flow(validate_parameters=False, **kwargs)(sync_wrapper)
        else:
            return prefect_flow(validate_parameters=False, **kwargs)(_func)


class _SettingsSwap(MSONable):
    """
    A `settings_swap` that survives Jobflow serializing the job.

    Jobflow saves a function by name, which would drop a closure holding the settings.
    """

    def __init__(self, func: Callable, changes: dict[str, Any]) -> None:
        self.func = func
        self.changes = changes
        update_wrapper(self, func)

    def __call__(self, *args: Any, **kwargs: Any) -> Any:
        from quacc.wflow_tools.customizers import strip_decorator

        # After deserialization, `func` is looked up by name and is decorated
        func = strip_decorator(self.func)
        return change_settings_wrap(func, self.changes)(*args, **kwargs)


def _get_jobflow_wrapped_func(
    method: Callable | None = None, **job_kwargs: Any
) -> Callable:
    from jobflow import job as jf_job

    return jf_job(method, **job_kwargs)


def _get_jobflow_wrapped_subflow(method: Callable, **job_kwargs: Any) -> Callable:
    from jobflow import Flow
    from jobflow import job as jf_job
    from jobflow.core.flow import flow_build_context
    from jobflow.utils import replace_job_or_flow_with_output

    @jf_job(**job_kwargs)
    @wraps(method)
    def wrapped(*args: Any, **kwargs: Any) -> Flow:
        children: list[Any] = []
        with flow_build_context(children):
            output = method(*args, **kwargs)
        return Flow(jobs=children, output=replace_job_or_flow_with_output(output))

    return wrapped


def _get_jobflow_wrapped_flow(_func: Callable) -> Callable:
    from jobflow import flow as jf_flow

    return jf_flow(_func)


class Delayed_:
    """A small Dask-compatible, serializable object to wrap delayed functions that we
    don't want to execute.
    """

    __slots__ = ("func",)

    def __init__(self, func: Callable) -> None:
        self.func = func

    def __reduce__(self) -> tuple[type[Delayed_], tuple[Callable]]:
        return (Delayed_, (self.func,))

    def __call__(self, *args: Any, **kwargs: Any) -> Any:
        return self.func(*args, **kwargs)


class RayFuture:
    """Proxy around a ``ray.ObjectRef`` that adds future-style operations
    (``__getitem__``) so that recipe code which indexes into job results works
    transparently with Ray, mirroring the behaviour of dask Delayed and
    Parsl/Prefect futures.
    """

    __slots__ = ("_ref",)

    def __init__(self, ref: Any) -> None:
        self._ref = ref

    def __reduce__(self) -> tuple[type[RayFuture], tuple[Any]]:
        return (RayFuture, (self._ref,))

    def __getitem__(self, key: Any) -> RayFuture:
        from quacc import job

        return job(_ray_getitem)(self, key)

    def result(self) -> Any:
        """Block until the underlying Ray task completes and return its result."""
        import ray

        return ray.get(self._ref)


def _unwrap_ray_future(value: Any) -> Any:
    """Recursively replace ``RayFuture`` instances with their underlying
    ``ray.ObjectRef`` so Ray can track task dependencies. Only plain ``list``,
    ``tuple`` and ``dict`` containers are traversed; subclasses pass through
    unchanged so engine-specific objects (e.g. ``DictCopy``) keep their type.
    """
    if isinstance(value, RayFuture):
        return value._ref
    if type(value) is list:
        return [_unwrap_ray_future(v) for v in value]
    if type(value) is tuple:
        return tuple(_unwrap_ray_future(v) for v in value)
    if type(value) is dict:
        return {k: _unwrap_ray_future(v) for k, v in value.items()}
    return value


def _wrap_partial_for_ray(func: Callable) -> Callable:
    """Wrap a ``functools.partial`` in a real function so Ray accepts it."""
    if not isinstance(func, partial):
        return func

    inner = func

    @wraps(inner.func)
    def _real(*f_args: Any, **f_kwargs: Any) -> Any:
        return inner(*f_args, **f_kwargs)

    return _real


def _ray_getitem(obj: Any, k: Any) -> Any:
    """Indexing helper executed remotely by ``RayFuture.__getitem__``."""
    return obj[k]


def _resolve_ray_value(value: Any, ray_mod: Any) -> Any:
    """Recursively resolve ``RayFuture``/``ObjectRef`` values."""
    if isinstance(value, RayFuture):
        return ray_mod.get(value._ref)
    if isinstance(value, ray_mod.ObjectRef):
        return ray_mod.get(value)
    if type(value) is list:
        return [_resolve_ray_value(v, ray_mod) for v in value]
    if type(value) is tuple:
        return tuple(_resolve_ray_value(v, ray_mod) for v in value)
    if type(value) is dict:
        return {k: _resolve_ray_value(v, ray_mod) for k, v in value.items()}
    return value


def _wrap_ray_target(func: Callable, ray_mod: Any) -> Callable:
    """Resolve nested Ray references before invoking a remote function."""

    @wraps(func)
    def wrapper(*f_args: Any, **f_kwargs: Any) -> Any:
        f_args = tuple(_resolve_ray_value(a, ray_mod) for a in f_args)
        f_kwargs = {k: _resolve_ray_value(v, ray_mod) for k, v in f_kwargs.items()}
        return func(*f_args, **f_kwargs)

    return wrapper


def _resolve_ray_subflow_result(result: Any, ray_mod: Any) -> Any:
    """Recursively resolve futures returned from a ray subflow body."""
    return _resolve_ray_value(result, ray_mod)
