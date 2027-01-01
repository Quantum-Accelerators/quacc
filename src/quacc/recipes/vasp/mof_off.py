"""
MOF-off-compatible VASP static calculation recipe.

MOF-off was generated with the MatPES settings of pymatgen-core from before
[materialsproject/pymatgen-core#334](https://github.com/materialsproject/pymatgen-core/pull/334),
which changed the starting magnetic moments of Pr, Nd, Pm, Sm, and Tb. These
recipes use the MatPES YAML files from pymatgen-core 2026.10.31, the last release
before that change, which are bundled with quacc.
"""

from __future__ import annotations

from functools import partial
from importlib.util import find_spec
from typing import TYPE_CHECKING

from ase.units import Bohr
from monty.dev import requires

from quacc import flow, job
from quacc.recipes.vasp.matpes import matpes_static_job
from quacc.utils.dicts import recursive_dict_merge
from quacc.wflow_tools.customizers import build_jobs, strip_decorator

has_atomate2 = bool(find_spec("atomate2"))
DISPERSION_PARAMS = {
    "d3bj": {"ivdw": 15, "sdftd3_damping": "rational", "vdw_radius": 95 * Bohr},
    "d4": {"ivdw": 13},
}

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any, Literal, TypedDict

    from ase.atoms import Atoms

    from quacc.types import SourceDirectory, VaspSchema

    class MOFOffStaticFlowSchema(TypedDict):
        """Type hint associated with the MOF-off static flow."""

        pbe: VaspSchema
        r2scan: VaspSchema


@job
@requires(has_atomate2, "atomate2 is not installed. Run `pip install quacc[atomate2]`")
def mof_off_static_job(
    atoms: Atoms,
    *,
    level: Literal["PBE", "r2SCAN"],
    dispersion: Literal["D3BJ", "D4"] | None = None,
    write_large_files: bool = True,
    prev_dir: SourceDirectory | None = None,
    **calc_kwargs: Any,
) -> VaspSchema:
    """
    Function to run a MOF-Off-compatible static calculation.

    Parameters
    ----------
    atoms
        Atoms object
    level
        The level of theory: "PBE", "r2SCAN"
    dispersion
        Dispersion corrections: None, "D3BJ", "D4"
    write_large_files
        Whether to write out large output files. If False, the AECCAR*, CHG,
        CHGCAR, ELFCAR, LOCPOT, TAUCAR, and WAVECAR files are not written.
    prev_dir
        A previous directory for a prior step in the workflow.
    **calc_kwargs
        Custom kwargs for the Vasp calculator. Set a value to
        `None` to remove a pre-existing key entirely. For a list of available
        keys, refer to [quacc.calculators.vasp.vasp.Vasp][]. All of the ASE
        Vasp calculator keyword arguments are supported.

    Returns
    -------
    VaspSchema
        Dictionary of results from [quacc.schemas.vasp.VaspSummarize.run][].
        See the type-hint for the data structure.
    """
    default_parameters = {
        "kspacing": 0.4,
        "incar_copilot_mode": "critical",
        "use_improvements": True,
        "nedos": 3001,
        "pymatgen_yaml_version": "2026.10.31",
    }
    if write_large_files:
        default_parameters["lelf"] = True
    if dispersion:
        default_parameters |= DISPERSION_PARAMS[dispersion.lower()]
    calc_flags = recursive_dict_merge(default_parameters, calc_kwargs)

    # A job cannot call another job under every workflow engine
    return strip_decorator(matpes_static_job)(
        atoms,
        level=level,
        auto_ispin=True,
        write_large_files=write_large_files,
        prev_dir=prev_dir,
        **calc_flags,
    )


@flow
@requires(has_atomate2, "atomate2 is not installed. Run `pip install quacc[atomate2]`")
def mof_off_static_flow(
    atoms: Atoms,
    use_dispersion: bool = True,
    job_params: dict[str, dict[str, Any]] | None = None,
    job_decorators: dict[str, Callable | None] | None = None,
) -> MOFOffStaticFlowSchema:
    """Run consecutive MOF-off-compatible PBE and r2SCAN static calculations.

    Parameters
    ----------
    atoms
        Atoms object.
    use_dispersion
        Whether to apply dispersion corrections. If True, the PBE static
        calculation uses D3(BJ) and the r2SCAN static calculation uses D4.
    job_params
        Custom parameters for the ``pbe_static_job`` and ``r2scan_static_job``
        steps. Use the ``all`` key to customize both steps.
    job_decorators
        Custom decorators for the ``pbe_static_job`` and ``r2scan_static_job``
        steps. Use the ``all`` key to customize both steps.

    Returns
    -------
    MOFOffStaticFlowSchema
        Dictionary containing the PBE and r2SCAN results.
    """
    jobs = build_jobs(
        job_params,
        job_decorators,
        # The r2SCAN step restarts from this WAVECAR, even if write_large_files=False
        pbe_static_job=partial(
            mof_off_static_job,
            level="PBE",
            dispersion="D3BJ" if use_dispersion else None,
            lwave=True,
        ),
        r2scan_static_job=partial(
            mof_off_static_job,
            level="r2SCAN",
            dispersion="D4" if use_dispersion else None,
        ),
    )

    pbe_results = jobs.pbe_static_job(atoms)
    r2scan_results = jobs.r2scan_static_job(
        pbe_results["atoms"], prev_dir=pbe_results["dir_name"]
    )

    return {"pbe": pbe_results, "r2scan": r2scan_results}
