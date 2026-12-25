"""Core recipes for VASP."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Literal

import numpy as np
from monty.os.path import zpath
from pymatgen.io.vasp import Vasprun

from quacc import flow, job
from quacc.recipes.vasp._base import (
    run_and_summarize,
    run_and_summarize_opt,
    run_and_summarize_vib_and_thermo,
)
from quacc.utils.kpts import convert_pmg_kpts

if TYPE_CHECKING:
    from typing import Any

    from ase.atoms import Atoms

    from quacc.types import (
        CopyFiles,
        DoubleRelaxSchema,
        OptParams,
        PmgKpts,
        SourceDirectory,
        VaspASEOptSchema,
        VaspSchema,
        VibKwargs,
        VibThermoSchema,
    )


@job
def static_job(
    atoms: Atoms,
    preset: str | None = "DefaultSetGGA",
    copy_files: CopyFiles | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> VaspSchema:
    """
    Carry out a single-point calculation.

    Parameters
    ----------
    atoms
        Atoms object
    preset
        Preset to use from `quacc.calculators.vasp.presets`.
    copy_files
        Files to copy (and decompress) from source to the runtime directory.
    additional_fields
        Additional fields to add to the results dictionary.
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
    calc_defaults = {
        "laechg": True,
        "lcharg": True,
        "lreal": False,
        "lwave": True,
        "nedos": 3001,
        "nsw": 0,
    }
    return run_and_summarize(
        atoms,
        preset=preset,
        calc_defaults=calc_defaults,
        calc_swaps=calc_kwargs,
        additional_fields={"name": "VASP Static"} | (additional_fields or {}),
        copy_files=copy_files,
    )


@job
def relax_job(
    atoms: Atoms,
    preset: str | None = "DefaultSetGGA",
    relax_cell: bool = False,
    copy_files: CopyFiles | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> VaspSchema:
    """
    Relax a structure.

    Parameters
    ----------
    atoms
        Atoms object
    preset
        Preset to use from `quacc.calculators.vasp.presets`.
    relax_cell
        True if a volume relaxation (ISIF = 3) should be performed. False if
        only the positions (ISIF = 2) should be updated.
    copy_files
        Files to copy (and decompress) from source to the runtime directory.
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Custom kwargs for the Vasp calculator. Set a value to
        `None` to remove a pre-existing key entirely. For a list of available
        keys, refer to the [quacc.calculators.vasp.vasp.Vasp][] calculator.

    Returns
    -------
    VaspSchema
        Dictionary of results from [quacc.schemas.vasp.VaspSummarize.run][].
        See the type-hint for the data structure.
    """
    calc_defaults = {
        "ediffg": -0.02,
        "isif": 3 if relax_cell else 2,
        "ibrion": 2,
        "lcharg": False,
        "lwave": False,
        "nsw": 200,
    }
    return run_and_summarize(
        atoms,
        preset=preset,
        calc_defaults=calc_defaults,
        calc_swaps=calc_kwargs,
        additional_fields={"name": "VASP Relax"} | (additional_fields or {}),
        copy_files=copy_files,
    )


@job
def _restart_copy_files(summary: VaspSchema) -> CopyFiles:
    """
    Select restart files from a prior relaxation using its resolved inputs.

    This is a job because a flow cannot inspect results that are not yet known.

    Parameters
    ----------
    summary
        Results of the prior relaxation

    Returns
    -------
    CopyFiles
        Files to copy into the next calculation
    """
    filenames: list[str | Path] = ["CHGCAR*", "WAVECAR*"]
    if summary["parameters"].get("metagga"):
        filenames.append("TAUCAR*")
    return [{"source": summary["dir_name"], "filenames": filenames}]


@flow
def double_relax_flow(
    atoms: Atoms,
    preset: str | None = "DefaultSetGGA",
    relax_cell: bool = True,
    relax1_kwargs: dict[str, Any] | None = None,
    relax2_kwargs: dict[str, Any] | None = None,
) -> DoubleRelaxSchema:
    """
    Double-relax a structure. This is particularly useful for a few reasons:

    1. To carry out a cheaper pre-relaxation before the high-quality run.

    2. To carry out a GGA calculation before a meta-GGA or hybrid calculation
    that requires the GGA wavefunction.

    3. To carry out volume relaxations where large changes in volume
    can require a second relaxation to resolve forces.

    Parameters
    ----------
    atoms
        Atoms object
    preset
        Preset to use from `quacc.calculators.vasp.presets`.
    relax_cell
        True if a volume relaxation (ISIF = 3) should be performed. False if
        only the positions (ISIF = 2) should be updated.
    relax1_kwargs
        Dictionary of custom kwargs for the first relaxation. By default, the
        first relaxation writes CHGCAR (`lcharg=True`) and WAVECAR
        (`lwave=True`) for the second relaxation. Set either flag to False
        here to skip writing the corresponding file. If the first relaxation
        sets `metagga`, its TAUCAR is also copied when available.
    relax2_kwargs
        Dictionary of custom kwargs for the second relaxation.

    Returns
    -------
    DoubleRelaxSchema
        Dictionary of results from each step.
    """
    relax1_kwargs = {"lcharg": True, "lwave": True} | (relax1_kwargs or {})
    relax2_kwargs = relax2_kwargs or {}

    # Run first relaxation
    summary1 = relax_job(atoms, preset=preset, relax_cell=relax_cell, **relax1_kwargs)

    # Run second relaxation
    summary2 = relax_job(
        summary1["atoms"],
        preset=preset,
        relax_cell=relax_cell,
        copy_files=_restart_copy_files(summary1),
        **relax2_kwargs,
    )

    return {"relax1": summary1, "relax2": summary2}


@job
def ase_relax_job(
    atoms: Atoms,
    preset: str | None = "DefaultSetGGA",
    relax_cell: bool = False,
    opt_params: OptParams | None = None,
    copy_files: CopyFiles | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> VaspASEOptSchema:
    """
    Relax a structure.

    Parameters
    ----------
    atoms
        Atoms object
    preset
        Preset to use from `quacc.calculators.vasp.presets`.
    relax_cell
        True if a volume relaxation should be performed. False if only the positions
        should be updated.
    opt_params
        Dictionary of custom kwargs for the optimization process. For a list
        of available keys, refer to [quacc.runners.ase.Runner.run_opt][].
    copy_files
        Files to copy (and decompress) from source to the runtime directory.
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Custom kwargs for the Vasp calculator. Set a value to
        `None` to remove a pre-existing key entirely. For a list of available
        keys, refer to the [quacc.calculators.vasp.vasp.Vasp][] calculator.

    Returns
    -------
    VaspASEOptSchema
        Dictionary of results. See the type-hint for the data structure.
    """
    calc_defaults = {"lcharg": False, "lwave": False, "nsw": 0}
    opt_defaults = {"relax_cell": relax_cell}
    return run_and_summarize_opt(
        atoms,
        preset=preset,
        calc_defaults=calc_defaults,
        calc_swaps=calc_kwargs,
        opt_defaults=opt_defaults,
        opt_params=opt_params,
        additional_fields={"name": "VASP ASE Relax"} | (additional_fields or {}),
        copy_files=copy_files,
    )


@job
def non_scf_job(
    atoms: Atoms,
    prev_dir: SourceDirectory,
    preset: str | None = "DefaultSetGGA",
    nbands_factor: float = 1.2,
    kpts_mode: Literal["uniform", "line"] = "uniform",
    uniform_kppvol: float = 100,
    line_kpt_density: float = 20,
    calculate_optics: bool = False,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> VaspSchema:
    """
    Carry out a non-self-consistent field (NSCF) calculation.

    Parameters
    ----------
    atoms
        Atoms object.
    prev_dir
        Directory of the prior job. Must contain a CHGCAR and vasprun.xml file.
    preset
        Preset to use from `quacc.calculators.vasp.presets`.
    nbands_factor
        A multiplicative factor used to adjust NBANDS when vasprun.xml(.gz) exists in
        prev_dir
    kpts_mode
        Type of k-points mode. Options are "uniform" or "line".
    uniform_kppvol
        The k-point per volume density for the uniform k-point mode.
    line_kpt_density
        The k-point density for the line k-point mode.
    calculate_optics
        Whether to calculate optical properties.
    additional_fields
        Additional fields to add to the results dictionary.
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

    vasprun_path = zpath(str(Path(prev_dir, "vasprun.xml")))
    vasprun = Vasprun(vasprun_path)

    prior_nbands = vasprun.parameters["NBANDS"]
    calc_defaults: dict[str, Any] = {
        "icharg": 11,
        "kspacing": None,
        "lcharg": False,
        "lorbit": 11,
        "lwave": False,
        "nsw": 0,
        "nbands": int(np.ceil(prior_nbands * nbands_factor)),
    }
    if kpts_mode == "uniform":
        calc_defaults |= {
            "ismear": -5,
            "isym": 2,
            "pmg_kpts": {"kppvol": uniform_kppvol},
            "nedos": 6001,
        }
    elif kpts_mode == "line":
        is_metal = vasprun.get_band_structure().is_metal()
        calc_defaults |= {
            "ismear": 1 if is_metal else 0,
            "isym": 0,
            "pmg_kpts": {"line_density": line_kpt_density},
            "sigma": 0.2 if is_metal else 0.01,
        }
    else:
        raise ValueError("Supported kpoint modes are 'uniform' and 'line' at present")

    if calculate_optics:
        calc_defaults |= {"cshift": 1e-5, "loptics": True, "lreal": False}

    return run_and_summarize(
        atoms,
        preset=preset,
        calc_defaults=calc_defaults,
        calc_swaps=calc_kwargs,
        additional_fields={"name": "VASP Non-SCF"} | (additional_fields or {}),
        copy_files=[{"source": prev_dir, "filenames": ["CHGCAR*", "TAUCAR*"]}]
        if prev_dir
        else None,
    )


@job
def non_scf_opt_job(
    atoms: Atoms,
    preset: str | None = "DefaultSetGGA",
    kpts_mode: Literal["uniform", "line"] = "uniform",
    uniform_kppvol: float = 100,
    line_kpt_density: float = 20,
    calculate_optics: bool = False,
    copy_files: CopyFiles | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> VaspSchema:
    """
    Carry out SCF followed by NSCF using VASP's optional k-point driver.

    Requires ASE with KPOINTS_OPT support and VASP 6.3 or newer.

    Parameters
    ----------
    atoms
        Atoms object.
    preset
        Preset to use from `quacc.calculators.vasp.presets`. The preset and
        ordinary k-point kwargs control the uniform SCF grid.
    kpts_mode
        NSCF k-point mode: "uniform" or "line".
    uniform_kppvol
        The k-point per volume density for the uniform NSCF grid.
    line_kpt_density
        The k-point density for the NSCF band path.
    calculate_optics
        Whether to calculate optical properties.
    copy_files
        Files to copy (and decompress) from source to the runtime directory.
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Custom kwargs for the Vasp calculator. Override the generated NSCF
        grid with `kpts_opt` or `kspacing_opt` (VASP 6.6+). Set `nbands`
        explicitly if more empty bands are needed. For unscreened hybrid
        functionals, use `hfrcut=-1` as required by VASP for optional k points.

    Returns
    -------
    VaspSchema
        Dictionary of results from [quacc.schemas.vasp.VaspSummarize.run][].
    """
    calc_defaults: dict[str, Any] = {
        "icharg": 1,
        "lcharg": False,
        "lkpoints_opt": True,
        "lorbit": 11,
        "lwave": False,
        "nsw": 0,
    }
    pmg_kpts: PmgKpts
    if kpts_mode == "uniform":
        pmg_kpts = {"kppvol": uniform_kppvol}
        calc_defaults["nedos"] = 6001
    elif kpts_mode == "line":
        pmg_kpts = {"line_density": line_kpt_density}
    else:
        raise ValueError("Supported kpoint modes are 'uniform' and 'line' at present")

    if calc_kwargs.get("kpts_opt") is None and calc_kwargs.get("kspacing_opt") is None:
        kpts_opt, gamma_opt = convert_pmg_kpts(pmg_kpts, atoms)
        calc_defaults |= {
            "kpts_opt": kpts_opt,
            "gamma_opt": gamma_opt,
            "reciprocal_opt": True,
        }
    if calculate_optics:
        calc_defaults |= {"cshift": 1e-5, "loptics": True, "lreal": False}

    return run_and_summarize(
        atoms,
        preset=preset,
        calc_defaults=calc_defaults,
        calc_swaps=calc_kwargs,
        additional_fields={"name": "VASP Non-SCF Opt"} | (additional_fields or {}),
        copy_files=copy_files,
    )


@job
def freq_job(
    atoms: Atoms,
    preset: str | None = "DefaultSetGGA",
    energy: float = 0.0,
    temperature: float = 298.15,
    pressure: float = 1.0,
    thermo_method: Literal["harmonic", "ideal_gas"] = "harmonic",
    vib_kwargs: VibKwargs | None = None,
    copy_files: CopyFiles | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> VibThermoSchema:
    """
    Run a frequency job and calculate thermochemistry.

    Parameters
    ----------
    atoms
        Atoms object
    preset
        Preset to use from `quacc.calculators.vasp.presets`.
    energy
        Potential energy in eV. If 0, then the output is just the correction.
    temperature
        Temperature in Kelvins.
    pressure
        Pressure in bar.
    thermo_method
        Method to use for thermochemistry. Options are "harmonic" or "ideal_gas".
    vib_kwargs
        Dictionary of kwargs for the [ase.vibrations.Vibrations][] class.
    copy_files
        Files to copy (and decompress) from source to the runtime directory.
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Custom kwargs for the Vasp calculator. Set a value to
        `None` to remove a pre-existing key entirely. For a list of available
        keys, refer to [quacc.calculators.vasp.vasp.Vasp][]. All of the ASE
        Vasp calculator keyword arguments are supported.

    Returns
    -------
    VibThermoSchema
        Dictionary of results
    """
    calc_defaults = {"ediff": 1e-7, "isym": 0, "lcharg": False, "lwave": True, "nsw": 0}
    vib_kwargs = vib_kwargs or {}

    return run_and_summarize_vib_and_thermo(
        atoms,
        energy=energy,
        temperature=temperature,
        pressure=pressure,
        thermo_method=thermo_method,
        preset=preset,
        calc_defaults=calc_defaults,
        calc_swaps=calc_kwargs,
        vib_kwargs=vib_kwargs,
        copy_files=copy_files,
        additional_fields={"name": "VASP Frequency and Thermo"}
        | (additional_fields or {}),
    )
