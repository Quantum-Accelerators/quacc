"""Common Molecular Dynamics workflow logic."""

from __future__ import annotations

from typing import TYPE_CHECKING

from ase.md.npt import NPT
from ase.units import bar, fs

from quacc import Remove
from quacc.runners.ase import Runner
from quacc.utils.dicts import recursive_dict_merge
from quacc.utils.md import resolve_md_ensemble, upper_triangular_cell

if TYPE_CHECKING:
    from ase.atoms import Atoms
    from ase.calculators.calculator import BaseCalculator
    from ase.md.md import MolecularDynamics

    from quacc.types import CopyFiles, MDParams
    from quacc.utils.md import MDEnsemble


def run_md(
    atoms: Atoms,
    calc: BaseCalculator,
    dynamics: type[MolecularDynamics] | MDEnsemble,
    steps: int,
    timestep_fs: float,
    temperature_K: float | None = None,
    pressure_bar: float | None = None,
    md_params: MDParams | None = None,
    copy_files: CopyFiles | None = None,
) -> MolecularDynamics:
    """
    Set up and run Molecular Dynamics for an MD recipe.

    Parameters
    ----------
    atoms
        Atoms object
    calc
        The calculator to use.
    dynamics
        An ensemble name or an ASE `MolecularDynamics` class.
    steps
        Number of MD steps to run.
    timestep_fs
        Time step in fs.
    temperature_K
        Temperature in K, if applicable.
    pressure_bar
        Pressure in bar, if applicable.
    md_params
        Custom kwargs for [quacc.runners.ase.Runner.run_md][].
    copy_files
        Files to copy (and decompress) from source to the runtime directory.

    Returns
    -------
    MolecularDynamics
        The ASE MolecularDynamics object after the run.
    """
    if isinstance(dynamics, str):
        dynamics, dynamics_defaults = resolve_md_ensemble(
            dynamics,
            timestep_fs=timestep_fs,
            temperature_K=temperature_K,
            pressure_bar=pressure_bar,
        )
    else:
        dynamics_defaults = {
            "temperature_K": temperature_K if temperature_K is not None else Remove,
            "pressure_au": pressure_bar * bar if pressure_bar is not None else Remove,
        }
    dynamics_defaults["timestep"] = timestep_fs * fs

    if dynamics is NPT:
        atoms = upper_triangular_cell(atoms)

    md_defaults = {"steps": steps, "dynamics_kwargs": dynamics_defaults}
    if temperature_K is not None and not atoms.get_momenta().any():
        md_defaults["maxwell_boltzmann_kwargs"] = {"temperature_K": temperature_K}
    merged_md_params = recursive_dict_merge(md_defaults, md_params)

    return Runner(atoms, calc, copy_files=copy_files).run_md(
        dynamics, **merged_md_params
    )
