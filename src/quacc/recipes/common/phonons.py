"""Common workflows for phonons."""

from __future__ import annotations

from importlib.util import find_spec
from inspect import signature
from typing import TYPE_CHECKING

import numpy as np
from ase.atoms import Atoms
from monty.dev import requires

from quacc import job, subflow
from quacc.atoms.phonons import (
    get_atoms_supercell_by_phonopy,
    get_phonopy,
    phonopy_atoms_to_ase_atoms,
)
from quacc.runners.phonons import PhonopyRunner
from quacc.schemas.phonons import summarize_phonopy
from quacc.utils.dicts import recursive_dict_merge

has_phonopy = bool(find_spec("phonopy"))
has_seekpath = bool(find_spec("seekpath"))

if TYPE_CHECKING:
    from typing import Any

    from quacc import Job
    from quacc.types import PhononSchema, PhonopyPostprocessKwargs


@subflow
@requires(has_phonopy, "Phonopy must be installed. Run `pip install quacc[phonons]`")
@requires(has_seekpath, "Seekpath must be installed. Run `pip install quacc[phonons]`")
def phonon_subflow(
    atoms: Atoms,
    force_job: Job,
    fixed_atom_indices: list[int] | None = None,
    symprec: float = 1e-4,
    min_lengths: float | tuple[float, float, float] | None = 20.0,
    supercell_matrix: (
        tuple[tuple[int, int, int], tuple[int, int, int], tuple[int, int, int]] | None
    ) = None,
    displacement: float = 0.01,
    t_step: float = 10,
    t_min: float = 0,
    t_max: float = 1000,
    phonopy_kwargs: dict[str, Any] | None = None,
    additional_fields: dict[str, Any] | None = None,
    postprocess_kwargs: PhonopyPostprocessKwargs | None = None,
) -> PhononSchema:
    """
    Calculate phonon properties using the Phonopy package.

    Parameters
    ----------
    atoms
        Atoms object with calculator attached.
    force_job
        The static job to calculate the forces.
    fixed_atom_indices
        Indices of fixed atoms. These atoms will not be displaced
        during the phonon calculation. Useful for adsorbates on
        surfaces with weak coupling etc. Important approximation,
        use with caution.
    symprec
        Precision for symmetry detection.
    min_lengths
        Minimum length of each lattice dimension (A).
    supercell_matrix
        The supercell matrix to use. If specified, it will override any
        value specified by `min_lengths`.
    displacement
        Atomic displacement (A).
    t_step
        Temperature step (K).
    t_min
        Min temperature (K).
    t_max
        Max temperature (K).
    phonopy_kwargs
        Additional kwargs to pass to the Phonopy class.
    additional_fields
        Additional fields to add to the output schema.
    postprocess_kwargs
        Keyword arguments grouped by Phonopy method (`run_mesh`, `run_total_dos`,
        or `run_thermal_properties`). For example, `{"run_mesh": {"mesh": [8, 8, 8]},
        "run_thermal_properties": {"temperatures": [0, 77, 300]}}` sets a custom
        mesh and temperature grid. Method arguments override the workflow defaults,
        including `t_min`, `t_max`, and `t_step`.

    Returns
    -------
    PhononSchema
        Dictionary of results from [quacc.schemas.phonons.summarize_phonopy][]
    """
    mask_to_fix = np.zeros(len(atoms), dtype=bool)

    if fixed_atom_indices:
        mask_to_fix[fixed_atom_indices] = True

    displaced_atoms, non_displaced_atoms = atoms[~mask_to_fix], atoms[mask_to_fix]

    get_phonopy_kwargs: dict[str, Any] = {
        "min_lengths": min_lengths,
        "supercell_matrix": supercell_matrix,
        "symprec": symprec,
        "displacement": displacement,
        "phonopy_kwargs": phonopy_kwargs,
    }
    phonopy = get_phonopy(displaced_atoms, **get_phonopy_kwargs)

    # Catch misspelled options before submitting the supercell force calculations.
    if postprocess_kwargs is None:
        postprocess_kwargs = {}
    elif not isinstance(postprocess_kwargs, dict):
        raise TypeError(
            "postprocess_kwargs must be a dictionary keyed by Phonopy method"
        )
    for method, kwargs in postprocess_kwargs.items():
        if method not in ("run_mesh", "run_total_dos", "run_thermal_properties"):
            raise ValueError(f"Unsupported Phonopy post-processing method: {method}")
        if not isinstance(kwargs, dict):
            raise TypeError(f"Expected a dictionary of keyword arguments for {method}")
        try:
            signature(getattr(phonopy, method)).bind(**kwargs)
        except TypeError as exc:
            raise TypeError(f"Phonopy.{method}: {exc}") from exc

    if non_displaced_atoms:
        non_displaced_atoms_supercell = get_atoms_supercell_by_phonopy(
            non_displaced_atoms, phonopy.supercell_matrix
        )
    else:
        non_displaced_atoms_supercell = Atoms()

    displaced_supercells = phonopy.supercells_with_displacements
    assert displaced_supercells is not None
    supercells = [
        phonopy_atoms_to_ase_atoms(s) + non_displaced_atoms_supercell
        for s in displaced_supercells
    ]

    @subflow
    def _get_forces_subflow(supercells: list[Atoms]) -> list[dict]:
        return [
            force_job(supercell) for supercell in supercells if supercell is not None
        ]

    @job
    def _thermo_job(
        atoms: Atoms,
        displaced_atoms: Atoms,
        non_displaced_atoms: Atoms,
        get_phonopy_kwargs: dict[str, Any],
        force_job_results: list[dict],
        t_step: float,
        t_min: float,
        t_max: float,
        additional_fields: dict[str, Any] | None,
        postprocess_kwargs: PhonopyPostprocessKwargs,
    ) -> PhononSchema:
        phonopy = get_phonopy(displaced_atoms, **get_phonopy_kwargs)
        parameters = force_job_results[-1].get("parameters")
        forces = [
            output["results"]["forces"][: len(phonopy.supercell)]
            for output in force_job_results
        ]
        runner = PhonopyRunner()
        runner.run_phonopy(
            phonopy,
            forces,
            symmetrize=bool(non_displaced_atoms),
            t_step=t_step,
            t_min=t_min,
            t_max=t_max,
            mesh_kwargs=postprocess_kwargs.get("run_mesh"),
            total_dos_kwargs=postprocess_kwargs.get("run_total_dos"),
            thermal_properties_kwargs=postprocess_kwargs.get("run_thermal_properties"),
        )

        return summarize_phonopy(
            phonopy,
            atoms,
            runner.job_results_dir,
            parameters=parameters,
            additional_fields=additional_fields,
        )

    if non_displaced_atoms:
        additional_fields = recursive_dict_merge(
            additional_fields,
            {
                "displaced_atoms": displaced_atoms,
                "non_displaced_atoms": non_displaced_atoms,
            },
        )

    force_job_results = _get_forces_subflow(supercells)
    return _thermo_job(
        atoms,
        displaced_atoms,
        non_displaced_atoms,
        get_phonopy_kwargs,
        force_job_results,
        t_step,
        t_min,
        t_max,
        additional_fields,
        postprocess_kwargs,
    )
