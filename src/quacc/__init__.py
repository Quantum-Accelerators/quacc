"""Init data for quacc."""

from __future__ import annotations

import threading
from importlib.metadata import version
from importlib.util import find_spec
from logging import INFO, LogRecord, basicConfig, getLogger
from pathlib import Path
from typing import TYPE_CHECKING
from warnings import filterwarnings, warn

from ase.atoms import Atoms
from pydantic import ValidationError
from pymatgen.io.ase import MSONAtoms

from quacc.settings import QuaccSettings, change_settings
from quacc.types import DefaultSetting
from quacc.utils.dicts import Remove
from quacc.wflow_tools.customizers import redecorate, strip_decorator
from quacc.wflow_tools.decorators import Flow, Job, Subflow, flow, job, subflow

if TYPE_CHECKING:
    from typing import Any


__all__ = [
    "Flow",
    "Job",
    "JobFailure",
    "QuaccDefault",
    "Remove",
    "Subflow",
    "change_settings",
    "flow",
    "get_settings",
    "job",
    "redecorate",
    "strip_decorator",
    "subflow",
]


# Load the quacc version
__version__ = version("quacc")

# Make Atoms MSONable
Atoms.as_dict = MSONAtoms.as_dict  # ty: ignore[missing-attribute]
Atoms.from_dict = MSONAtoms.from_dict  # ty: ignore[missing-attribute]

# Load the settings
_thread_local = threading.local()


def _internally_set_settings(
    changes: dict[str, Any] | None = None, reset: bool = False
) -> None:
    """
    Set the `.settings` attribute for the current thread. This is not meant to be
    called by users. If you want to change the settings, use `from quacc import change_settings`

    Parameters
    ----------
    changes
        Changes to the settings, if any
    reset
        Reset the settings to the defaults of QuaccSettings()

    Returns
    -------
    None
    """
    changes = changes or {}
    if not hasattr(_thread_local, "settings") or reset:
        _thread_local.settings = QuaccSettings()
    for key, value in changes.items():
        setattr(_thread_local.settings, key, value)


def get_settings() -> QuaccSettings:
    """
    Get the `.settings` attribute for the current thread.

    Returns
    -------
    QuaccSettings
        The Pydantic settings model.
    """
    if not hasattr(_thread_local, "settings"):
        _internally_set_settings(reset=True)
    return _thread_local.settings


# Invalid settings must not stop `import quacc`, or `quacc unset` could not be used
# to fix them. The same error is raised again by the next call to `get_settings()`.
try:
    _settings = get_settings()
except ValidationError as err:
    warn(f"Invalid quacc settings: {err}", stacklevel=2)
    _settings = QuaccSettings.model_construct()

_engine = _settings.WORKFLOW_ENGINE
if _engine and not find_spec(_engine):
    warn(
        f"WORKFLOW_ENGINE is '{_engine}' but it is not installed. Run "
        f"`pip install quacc[{_engine}]` or `quacc unset WORKFLOW_ENGINE`.",
        stacklevel=2,
    )
    _engine = None

if _engine == "jobflow":
    filterwarnings(
        "ignore",
        message=r"@flow decorated function .* contains a Flow or\s*Job as an output\.",
        category=UserWarning,
        module=r"jobflow\.core\.flow",
    )

# Dummy value for when a default setting will be applied
QuaccDefault = DefaultSetting()

# Set logging info
basicConfig(filename=_settings.LOG_FILENAME, level=_settings.LOG_LEVEL)
getLogger("custodian").setLevel(_settings.CUSTODIAN_LOG_LEVEL)


def _filter_emmet_task_doc_log(record: LogRecord) -> bool:
    """Suppress Emmet's noisy task-document path announcement."""
    return not (
        record.levelno == INFO
        and record.getMessage().startswith("Getting task doc in:")
    )


getLogger("emmet.core.tasks").addFilter(_filter_emmet_task_doc_log)


# Custom exceptions
class JobFailure(Exception):
    """
    A custom exception for handling/catching job failures.

    Attributes
    ----------
    directory
        The directory where the calculations can be found.
    parent_error
        The Exception that caused the job to fail.
    """

    def __init__(
        self,
        directory: Path | str,
        parent_error: Exception | None = None,
        message: str = "Calculation failed!",
    ) -> None:
        """
        Initialize the JobFailure exception.

        Parameters
        ----------
        directory
            The directory where the calculations can be found.
        parent_error
            The Exception that caused the job to fail.
        message
            The message to display when the exception is raised.

        Returns
        -------
        None
        """
        self.directory = Path(directory)
        self.parent_error = parent_error
        super().__init__(message)


# Monkeypatching for Prefect
if _engine == "prefect":
    from prefect.client.schemas import State
    from prefect.futures import PrefectFuture

    def _patched_getitem(self: PrefectFuture | State, index: object) -> object:
        @job
        def _getitem(future: Any, index_: Any) -> Any:
            return future[index_]

        return _getitem(self, index)

    setattr(PrefectFuture, "__getitem__", _patched_getitem)  # noqa: B010 -- patch an external generic class.
    setattr(State, "__getitem__", _patched_getitem)  # noqa: B010 -- patch an external generic class.

if _engine == "parsl":
    from parsl.dataflow.memoization import id_for_memo

    from quacc.atoms.core import get_atoms_id_parsl

    id_for_memo.register(Atoms)(get_atoms_id_parsl)
