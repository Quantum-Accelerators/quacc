"""Base jobs for DFTB+"""

from __future__ import annotations

from typing import TYPE_CHECKING

from ase.calculators.dftb import Dftb

from quacc.atoms.trajectory import read_dftb_trajectory
from quacc.runners.ase import Runner
from quacc.schemas.ase import Summarize
from quacc.utils.dicts import recursive_dict_merge

if TYPE_CHECKING:
    from typing import Any

    from ase.atoms import Atoms

    from quacc.types import CopyFiles, RunSchema

_GEOM_FILE = "geo_end.gen"
_TRAJ_FILE = "geo_end.xyz"
_LOG_FILE = "dftb.out"


def run_and_summarize(
    atoms: Atoms,
    calc_defaults: dict[str, Any] | None = None,
    calc_swaps: dict[str, Any] | None = None,
    additional_fields: dict[str, Any] | None = None,
    copy_files: CopyFiles | None = None,
) -> RunSchema:
    """
    Base job function for DFTB+ recipes.

    Parameters
    ----------
    atoms
        Atoms object
    calc_defaults
        The default calculator parameters to use.
    calc_swaps
        Dictionary of custom kwargs for the calculator that would override the
        calculator defaults. Set a value to `quacc.Remove` to remove a pre-existing key
        entirely. For a list of available keys, refer to the
        [ase.calculators.dftb.Dftb][] calculator.
    additional_fields
        Any additional fields to supply to the summarizer.
    copy_files
        Files to copy (and decompress) from source to the runtime directory.

    Returns
    -------
    RunSchema
        Dictionary of results, specified in [quacc.schemas.ase.Summarize.run][]
    """
    calc_flags = recursive_dict_merge(calc_defaults, calc_swaps)

    calc = Dftb(**calc_flags)
    final_atoms = Runner(atoms, calc, copy_files=copy_files).run_calc(
        geom_file=_GEOM_FILE
    )

    # Only runs with a driver write a trajectory. Any other one found in the
    # directory was copied over from a previous job.
    trajectory = (
        read_dftb_trajectory(
            final_atoms.calc.directory, final_atoms, _TRAJ_FILE, _LOG_FILE
        )
        if "Driver_" in final_atoms.calc.parameters
        else None
    )

    return Summarize(additional_fields=additional_fields).run(
        final_atoms, atoms, trajectory=trajectory
    )
