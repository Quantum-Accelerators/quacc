"""Base jobs for FHI-aims."""

from __future__ import annotations

import os
from pathlib import Path
from typing import TYPE_CHECKING

from ase.calculators.aims import Aims, AimsProfile

from quacc import get_settings
from quacc.runners.ase import Runner
from quacc.schemas.ase import Summarize
from quacc.utils.dicts import recursive_dict_merge
from quacc.utils.kpts import kspacing_to_kpts

if TYPE_CHECKING:
    from typing import Any

    from ase.atoms import Atoms

    from quacc.types import CopyFiles, RunSchema


def run_and_summarize(
    atoms: Atoms,
    calc_defaults: dict[str, Any] | None = None,
    calc_swaps: dict[str, Any] | None = None,
    additional_fields: dict[str, Any] | None = None,
    copy_files: CopyFiles | None = None,
) -> RunSchema:
    """
    Base function to carry out FHI-aims recipes.

    Parameters
    ----------
    atoms
        Atoms object
    calc_defaults
        The default calculator parameters.
    calc_swaps
        Custom kwargs for the FHI-aims calculator. Set a value to
        `quacc.Remove` to remove a pre-existing key entirely. For a list of available
        keys, refer to the [ase.calculators.aims.Aims][] calculator.
    additional_fields
        Any additional fields to supply to the summarizer.
    copy_files
        Files to copy (and decompress) from source to the runtime directory.

    Returns
    -------
    RunSchema
        Dictionary of results from [quacc.schemas.ase.Summarize.run][]
    """
    calc = prep_calculator(atoms, calc_defaults=calc_defaults, calc_swaps=calc_swaps)
    final_atoms = Runner(atoms, calc, copy_files=copy_files).run_calc()

    return Summarize(move_magmoms=True, additional_fields=additional_fields).run(
        final_atoms, atoms
    )


def prep_calculator(
    atoms: Atoms,
    calc_defaults: dict[str, Any] | None = None,
    calc_swaps: dict[str, Any] | None = None,
) -> Aims:
    """
    Prepare the FHI-aims calculator.

    Parameters
    ----------
    atoms
        Atoms object
    calc_defaults
        The default calculator parameters.
    calc_swaps
        Custom kwargs for the FHI-aims calculator. Set a value to
        `quacc.Remove` to remove a pre-existing key entirely. For a list of available
        keys, refer to the [ase.calculators.aims.Aims][] calculator.

    Returns
    -------
    Aims
        The FHI-aims calculator.
    """
    calc_flags = recursive_dict_merge(calc_defaults or {}, calc_swaps or {})
    settings = get_settings()
    species_dir = calc_flags.pop("species_dir", None)

    # `kspacing` is a quacc convenience, not an FHI-aims keyword, so it must never
    # reach control.in. It is only used if no native k-point keyword is set.
    kspacing = calc_flags.pop("kspacing", None)
    if not any(atoms.pbc):
        for key in ["k_grid", "k_grid_density"]:
            calc_flags.pop(key, None)
    elif (
        kspacing is not None
        and "k_grid" not in calc_flags
        and "k_grid_density" not in calc_flags
    ):
        calc_flags["k_grid"] = kspacing_to_kpts(kspacing, atoms)

    if "spin" not in calc_flags and hasattr(atoms, "get_initial_magnetic_moments"):
        magmoms = atoms.get_initial_magnetic_moments()
        if magmoms is not None and any(abs(m) > 1e-6 for m in magmoms):
            calc_flags["spin"] = "collinear"

    parallel_cmd = os.environ.get("PARSL_MPI_PREFIX", settings.AIMS_PARALLEL_CMD)
    aims_cmd = f"{parallel_cmd} {settings.AIMS_BIN}"
    species_path = settings.AIMS_SPECIES_DEFAULTS
    if species_dir:
        species_path = Path(species_path) / species_dir

    return Aims(
        profile=AimsProfile(
            command=aims_cmd.strip(), default_species_directory=str(species_path)
        ),
        **calc_flags,
    )
