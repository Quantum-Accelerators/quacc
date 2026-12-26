"""
Molecular Dynamics recipes for EMT.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from ase.calculators.emt import EMT

from quacc import job
from quacc.recipes.common.md import run_md
from quacc.schemas.ase import Summarize

if TYPE_CHECKING:
    from typing import Any

    from ase.atoms import Atoms
    from ase.md.md import MolecularDynamics

    from quacc.types import CopyFiles, DynSchema, MDParams
    from quacc.utils.md import MDEnsemble


@job
def md_job(
    atoms: Atoms,
    dynamics: type[MolecularDynamics] | MDEnsemble = "nve",
    steps: int = 20000,
    timestep_fs: float = 0.5,
    temperature_K: float | None = None,
    pressure_bar: float | None = None,
    md_params: MDParams | None = None,
    copy_files: CopyFiles | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> DynSchema:
    """
    Carry out a Molecular Dynamics calculation.

    Parameters
    ----------
    atoms
        Atoms object
    dynamics
        Either an ensemble name from [quacc.utils.md.MDEnsemble][] (the default
        is `"nve"`), resolved to an ASE dynamics class with sensible defaults
        by [quacc.utils.md.resolve_md_ensemble][] (all of which can be
        overridden via `md_params["dynamics_kwargs"]`), or an ASE
        `MolecularDynamics` class (from `ase.md.md.MolecularDynamics`). For the
        NPT-family ensembles, `pressure_bar` is routed to the appropriate
        keyword argument of the dynamics class (`externalstress` or
        `pressure_au`) and defaults to 0 bar when not specified. If the `NPT`
        class is used, the cell is transformed to the upper-triangular form it
        requires.
    steps
        Number of MD steps to run.
    timestep_fs
        Time step in fs.
    temperature_K
        Temperature in K, if applicable for the given ensemble. Unless the
        input atoms already have nonzero momenta, a Maxwell-Boltzmann
        distribution at this temperature is also applied to initialize the
        velocities; set `md_params={"maxwell_boltzmann_kwargs": None}` to
        disable this. When `dynamics` is an ASE class, `temperature_K` is also
        passed to the class and is only compatible with classes that accept
        that keyword argument.
    pressure_bar
        Pressure in bar, if applicable for the given ensemble. When `dynamics`
        is an ASE class, this is passed as `pressure_au` and is only compatible
        with classes that accept that keyword argument (e.g. the Berendsen
        family); prefer an ensemble name for NPT runs.
    md_params
        Dictionary of custom kwargs for the MD run. For a list of available
        keys, refer to [quacc.runners.ase.Runner.run_md][].
    copy_files
        Files to copy (and decompress) from source to the runtime directory.
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Custom kwargs for the EMT calculator. Set a value to
        `quacc.Remove` to remove a pre-existing key entirely. For a list of available
        keys, refer to the `ase.calculators.emt.EMT` calculator.

    Returns
    -------
    DynSchema
        Dictionary of results, specified in [quacc.schemas.ase.Summarize.md][].
        See the type-hint for the data structure.
    """
    dyn = run_md(
        atoms,
        EMT(**calc_kwargs),
        dynamics,
        steps=steps,
        timestep_fs=timestep_fs,
        temperature_K=temperature_K,
        pressure_bar=pressure_bar,
        md_params=md_params,
        copy_files=copy_files,
    )

    return Summarize(
        additional_fields={"name": "EMT MD"} | (additional_fields or {})
    ).md(dyn)
