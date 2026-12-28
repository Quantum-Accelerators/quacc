"""
Transition-state recipes for universal machine-learned interatomic potentials.

!!! Info "Analytical Hessians"

    With `use_custom_hessian=True`, these recipes use the MLIP's analytical
    Cartesian Hessian (in eV/Å^2):

    - `fairchem`: a second `FAIRChemCalculator` is loaded from the same
      `**calc_kwargs`, with Hessian prediction enabled for its `task_name`. Once
      enabled, the Hessian is computed with every energy and force evaluation,
      so the calculator that drives the optimizer keeps it off, and the second
      one is only used when a Hessian is needed. The second model takes extra
      (GPU) memory. It is loaded at the first Hessian evaluation and, like the
      calculators of [quacc.recipes.mlip._base.pick_calculator][], cached and
      shared within a process. It computes the Hessian one row at a time
      (`hessian_vmap=False`), which uses less memory than vectorizing over all
      rows, in full FP32 (`tf32=False`), and without `torch.compile`, which
      fails when the model is differentiated twice, or UMA Nitro, which does
      not predict Hessians. It also uses fairchem's general execution backend,
      because the `umas_fast_gpu` backend that fairchem selects for UMA-S on a
      GPU returns a wrong Hessian. The other settings of the `inference_settings`
      preset are kept. This calculator always runs locally, even with
      `FAIRCHEM_RAY_SERVE_BATCHING`, so `**calc_kwargs` must be valid for
      `FAIRChemCalculator.from_model_checkpoint()`.
    - `matcalc`: the calculator itself must provide the `"hessian"` property,
      or a `ValueError` is raised. For instance, a MatGL `PESCalculator` whose
      potential has `calc_hessian=True` can be passed as `name`, since
      `matcalc.load_fp()` returns a calculator unchanged. Such a calculator
      computes the Hessian with every force evaluation.
    - `rootstock`: the calculator does not provide a Hessian, so
      `use_custom_hessian=True` raises a `ValueError`.
"""

from __future__ import annotations

from functools import lru_cache
from importlib.util import find_spec
from logging import getLogger
from typing import TYPE_CHECKING, cast

import numpy as np
from ase.calculators.calculator import PropertyNotImplementedError
from ase.vibrations.data import VibrationsData
from frozendict import frozendict
from monty.dev import requires

from quacc import job, strip_decorator
from quacc.atoms.core import perturb
from quacc.recipes.mlip._base import _thaw, freezeargs, pick_calculator
from quacc.recipes.mlip.core import relax_job
from quacc.runners.ase import Runner
from quacc.schemas.ase import Summarize
from quacc.utils.dicts import recursive_dict_merge

has_sella = bool(find_spec("sella"))

LOGGER = getLogger(__name__)

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any, Literal

    from ase.atoms import Atoms
    from ase.calculators.calculator import BaseCalculator
    from fairchem.core import FAIRChemCalculator
    from numpy.typing import NDArray

    from quacc.types import MLIPQuasiIRCSchema, OptParams, OptSchema


@job
@requires(has_sella, "Sella must be installed. Refer to the quacc documentation.")
def ts_job(
    atoms: Atoms,
    library: Literal["fairchem", "matcalc", "rootstock"],
    use_custom_hessian: bool = False,
    opt_params: OptParams | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> OptSchema:
    """
    Optimize a transition state (first-order saddle point) with Sella.

    The default force tolerance of 0.01 eV/Å is tight because this job returns
    the final transition state, e.g. after a looser path search.

    Parameters
    ----------
    atoms
        Atoms object with a guess of the transition state.
    library
        MLIP library to use:
        - `fairchem` passes `**calc_kwargs` to `FAIRChemCalculator.from_model_checkpoint()`
        - `matcalc` passes `**calc_kwargs` to `matcalc.load_fp()`
        - `rootstock` passes `**calc_kwargs` to `rootstock.RootstockCalculator()`
    use_custom_hessian
        Whether to give Sella the analytical Hessian of the MLIP and
        recompute it at every step (`diag_every_n=0`). Otherwise, Sella
        estimates the lowest eigenmode iteratively and updates an
        approximate Hessian. See [quacc.recipes.mlip.ts][] for which
        calculators provide a Hessian.
    opt_params
        Dictionary of custom kwargs for the optimization process. For a list
        of available keys, refer to [quacc.runners.ase.Runner.run_opt][]. The
        optimizer must be Sella.
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Custom kwargs for the underlying MLIP library, all passed by keyword.
        `matcalc` requires `name`, `rootstock` requires `checkpoint`, and
        `fairchem` requires `name_or_path` (plus `task_name` for UMA
        checkpoints). See [quacc.recipes.mlip._base.pick_calculator][] for
        details and examples.

    Returns
    -------
    OptSchema
        Dictionary of results from [quacc.schemas.ase.Summarize.opt][].
        See the type-hint for the data structure.

    Examples
    --------
    >>> ts_job(atoms, "fairchem", name_or_path="uma-s-1p1", task_name="omol")
    >>> ts_job(
    ...     atoms,
    ...     "fairchem",
    ...     use_custom_hessian=True,
    ...     name_or_path="uma-s-1p1",
    ...     task_name="omol",
    ... )
    >>> ts_job(atoms, "matcalc", name="TensorNet-PES-MatPES-PBE-2025.2")
    """
    from sella import Sella

    if opt_params and opt_params.get("optimizer", Sella) is not Sella:
        raise ValueError("Only Sella should be used for TS optimization.")

    calc = pick_calculator(library, **calc_kwargs)

    optimizer_defaults: dict[str, Any] = {"order": 1}
    if use_custom_hessian:
        optimizer_defaults |= {
            "diag_every_n": 0,
            "hessian_function": _get_hessian_function(library, calc, **calc_kwargs),
        }
    opt_defaults = {
        "fmax": 0.01,
        "optimizer": Sella,
        "optimizer_kwargs": optimizer_defaults,
    }
    opt_flags = recursive_dict_merge(opt_defaults, opt_params)

    dyn = Runner(atoms, calc).run_opt(**opt_flags)

    return Summarize(
        additional_fields={"name": f"{library} TS"} | (additional_fields or {})
    ).opt(dyn)


@job
@requires(has_sella, "Sella must be installed. Refer to the quacc documentation.")
def irc_job(
    atoms: Atoms,
    library: Literal["fairchem", "matcalc", "rootstock"],
    direction: Literal["forward", "reverse"] = "forward",
    use_custom_hessian: bool = False,
    opt_params: OptParams | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> OptSchema:
    """
    Follow the intrinsic reaction coordinate (IRC) from a transition state
    with Sella.

    Sella's IRC is run with `keep_going=True`, so a failed inner loop near
    the end of the path gives a warning rather than an error. An IRC does not
    converge like an optimization, so its convergence is not checked; the
    `converged` field of the output still reports whether the final structure
    is a minimum within the force tolerance.

    Sella chooses the sign of the reaction mode, and thus which way is
    "forward", from the first component of the mode that is not exactly zero.
    On a symmetric transition state, that component can be zero by symmetry,
    so round-off decides the sign, e.g. through non-deterministic GPU
    kernels, and separate forward and reverse jobs can step the same way.
    Check that the forward and reverse endpoints differ.

    Parameters
    ----------
    atoms
        Atoms object of the transition state.
    library
        MLIP library to use:
        - `fairchem` passes `**calc_kwargs` to `FAIRChemCalculator.from_model_checkpoint()`
        - `matcalc` passes `**calc_kwargs` to `matcalc.load_fp()`
        - `rootstock` passes `**calc_kwargs` to `rootstock.RootstockCalculator()`
    direction
        Direction of the IRC, "forward" or "reverse".
    use_custom_hessian
        Whether to give Sella the analytical Hessian of the MLIP. The IRC
        computes the Hessian once, at the transition state, to choose the
        reaction mode and to start the quasi-Newton Hessian that it updates
        along the path. With the analytical Hessian, the mode comes from a
        deterministic eigendecomposition rather than an iterative eigensolver,
        but its sign can still be fragile on a symmetric transition state (see
        above). See [quacc.recipes.mlip.ts][] for which calculators provide a
        Hessian.
    opt_params
        Dictionary of custom kwargs for the optimization process. For a list
        of available keys, refer to [quacc.runners.ase.Runner.run_opt][]. The
        optimizer must be Sella's IRC.
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Custom kwargs for the underlying MLIP library, all passed by keyword.
        `matcalc` requires `name`, `rootstock` requires `checkpoint`, and
        `fairchem` requires `name_or_path` (plus `task_name` for UMA
        checkpoints). See [quacc.recipes.mlip._base.pick_calculator][] for
        details and examples.

    Returns
    -------
    OptSchema
        Dictionary of results from [quacc.schemas.ase.Summarize.opt][].
        See the type-hint for the data structure.

    Examples
    --------
    >>> irc_job(atoms, "fairchem", name_or_path="uma-s-1p1", task_name="omol")
    >>> irc_job(
    ...     atoms,
    ...     "fairchem",
    ...     direction="reverse",
    ...     use_custom_hessian=True,
    ...     name_or_path="uma-s-1p1",
    ...     task_name="omol",
    ... )
    """
    from sella import IRC

    if direction not in ("forward", "reverse"):
        raise ValueError('direction must be "forward" or "reverse".')
    if opt_params and opt_params.get("optimizer", IRC) is not IRC:
        raise ValueError("Only Sella's IRC should be used for IRC optimization.")

    calc = pick_calculator(library, **calc_kwargs)

    # `diag_every_n` is a Sella-only kwarg; IRC passes unknown kwargs to its
    # PES, which rejects it.
    optimizer_defaults: dict[str, Any] = {"keep_going": True}
    if use_custom_hessian:
        optimizer_defaults["hessian_function"] = _get_hessian_function(
            library, calc, **calc_kwargs
        )
    opt_defaults = {
        "fmax": 0.01,
        "optimizer": IRC,
        "optimizer_kwargs": optimizer_defaults,
        "run_kwargs": {"direction": direction},
    }
    opt_flags = recursive_dict_merge(opt_defaults, opt_params)

    dyn = Runner(atoms, calc).run_opt(**opt_flags)

    return Summarize(
        additional_fields={"name": f"{library} IRC: {direction}"}
        | (additional_fields or {})
    ).opt(dyn, check_convergence=False)


@job
def quasi_irc_job(
    atoms: Atoms,
    library: Literal["fairchem", "matcalc", "rootstock"],
    direction: Literal["forward", "reverse"] = "forward",
    perturb_magnitude: float = 0.6,
    use_custom_hessian: bool = False,
    relax_job_kwargs: dict[str, Any] | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> MLIPQuasiIRCSchema:
    """
    Find a reaction endpoint by displacing a transition state along its
    transition mode and relaxing the displaced structure.

    The transition mode is the normal mode with the lowest curvature, i.e.
    the imaginary mode of a transition state. Atoms with a `FixAtoms` or
    `FixCartesian` constraint (in any direction) are left out of it.
    Translations and rotations are not projected out, so a warning is logged
    if the curvature along the mode is above -1e-2 eV/Å^2, which suggests that
    `atoms` is not a transition state. This is a cheaper fallback for when
    the IRC fails or stalls.

    The mode is normalized to unit length in Cartesian coordinates and its
    sign is chosen so that its largest component is positive. "forward"
    displaces the structure along the mode and "reverse" against it, so two
    separate jobs on the same transition state go in opposite directions,
    unless the two largest components of the mode are equal in size and of
    opposite sign. This convention is unrelated to the one Sella uses in
    [quacc.recipes.mlip.ts.irc_job][], so a "forward" quasi-IRC and a
    "forward" IRC need not reach the same endpoint.

    Parameters
    ----------
    atoms
        Atoms object of the transition state.
    library
        MLIP library to use:
        - `fairchem` passes `**calc_kwargs` to `FAIRChemCalculator.from_model_checkpoint()`
        - `matcalc` passes `**calc_kwargs` to `matcalc.load_fp()`
        - `rootstock` passes `**calc_kwargs` to `rootstock.RootstockCalculator()`
    direction
        Direction to displace the structure, "forward" or "reverse".
    perturb_magnitude
        Length in Å of the total Cartesian displacement of all atoms. Since
        the mode is normalized, this does not depend on the masses, unlike a
        multiple of a mode from `ase.vibrations.VibrationsData.get_modes()`.
    use_custom_hessian
        Whether to get the transition mode from the analytical Hessian of the
        MLIP. Otherwise, the Hessian is computed by finite differences of the
        forces with [quacc.runners.ase.Runner.run_vib][], which works with
        any calculator. See [quacc.recipes.mlip.ts][] for which calculators
        provide a Hessian.
    relax_job_kwargs
        Keyword arguments to use for [quacc.recipes.mlip.core.relax_job][].
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Custom kwargs for the underlying MLIP library, all passed by keyword.
        `matcalc` requires `name`, `rootstock` requires `checkpoint`, and
        `fairchem` requires `name_or_path` (plus `task_name` for UMA
        checkpoints). See [quacc.recipes.mlip._base.pick_calculator][] for
        details and examples.

    Returns
    -------
    MLIPQuasiIRCSchema
        Dictionary of results from [quacc.recipes.mlip.core.relax_job][],
        plus the displacement under `perturbation`. See the type-hint for the
        data structure.

    Examples
    --------
    >>> quasi_irc_job(atoms, "fairchem", name_or_path="uma-s-1p1", task_name="omol")
    >>> quasi_irc_job(
    ...     atoms,
    ...     "matcalc",
    ...     direction="reverse",
    ...     name="TensorNet-PES-MatPES-PBE-2025.2",
    ... )
    """
    if direction not in ("forward", "reverse"):
        raise ValueError('direction must be "forward" or "reverse".')

    calc = pick_calculator(library, **calc_kwargs)

    # Leave out constrained atoms the same way for both Hessians
    indices = VibrationsData.indices_from_constraints(atoms)
    if use_custom_hessian:
        dofs = (3 * np.asarray(indices)[:, None] + np.arange(3)).ravel()
        hessian = _get_hessian_function(library, calc, **calc_kwargs)(atoms)
        vibrations = VibrationsData.from_2d(
            atoms, hessian[np.ix_(dofs, dofs)], indices=indices
        )
    else:
        vibrations = (
            Runner(atoms, calc)
            .run_vib(vib_kwargs={"indices": indices})
            .get_vibrations()
        )
    mode = _get_transition_mode(vibrations)
    scale = perturb_magnitude if direction == "forward" else -perturb_magnitude

    relax_flags = recursive_dict_merge(
        {
            "additional_fields": {
                "name": f"{library} Quasi-IRC",
                "perturbation": {
                    "direction": direction,
                    "perturb_magnitude": perturb_magnitude,
                    "mode": mode,
                },
            }
        },
        relax_job_kwargs,
        {"additional_fields": additional_fields or {}},
    )

    return cast(
        "MLIPQuasiIRCSchema",
        strip_decorator(relax_job)(
            perturb(atoms, mode, scale), library, **relax_flags, **calc_kwargs
        ),
    )


def _get_transition_mode(vibrations: VibrationsData) -> NDArray:
    """
    Get the normal mode with the lowest curvature.

    Parameters
    ----------
    vibrations
        Vibrational data of a structure with N atoms.

    Returns
    -------
    NDArray
        The (N, 3) Cartesian displacement of the mode, zero for atoms that are
        not in `vibrations`, normalized to unit length, with its largest
        component positive.
    """
    mode = vibrations.get_modes(all_atoms=True)[0]
    mode /= np.linalg.norm(mode)

    # Translations and rotations are not projected out. Their eigenvalues are
    # near zero but scale with the residual forces (up to ~1e-2 eV/Å^2 at a
    # transition state converged to 0.01 eV/Å), so a mode that is not more
    # negative than that may be one of them.
    displacement = mode[vibrations.get_indices()].ravel()
    curvature = displacement @ vibrations.get_hessian_2d() @ displacement
    if curvature > -1e-2:
        LOGGER.warning(
            f"The lowest mode has a curvature of {curvature:.3g} eV/Å^2, which "
            "is above -1e-2 eV/Å^2, so the structure may not be a transition "
            "state and the mode may be a translation or rotation."
        )

    return mode if mode.flat[np.abs(mode).argmax()] > 0 else -mode


def _get_hessian_function(
    library: Literal["fairchem", "matcalc", "rootstock"],
    calc: BaseCalculator,
    **calc_kwargs: Any,
) -> Callable[[Atoms], NDArray]:
    """
    Get a function that returns the analytical Hessian of an MLIP, e.g. for
    Sella's `hessian_function`. See [quacc.recipes.mlip.ts][] for details.

    Parameters
    ----------
    library
        MLIP library of `calc`.
    calc
        The calculator made by [quacc.recipes.mlip._base.pick_calculator][]
        from `library` and `**calc_kwargs`.
    **calc_kwargs
        The kwargs that `calc` was made from.

    Returns
    -------
    Callable[[Atoms], NDArray]
        Function that returns the (3N, 3N) Cartesian Hessian of an Atoms
        object in eV/Å^2.
    """

    def hessian_function(atoms: Atoms) -> NDArray:
        hessian_calc = calc
        if library.lower() == "fairchem":
            task_name = cast("FAIRChemCalculator", calc).task_name
            hessian_calc = _get_fairchem_hessian_calculator(
                **calc_kwargs | {"task_name": task_name}
            )
        try:
            hessian = hessian_calc.get_property("hessian", atoms.copy())
        except PropertyNotImplementedError as err:
            msg = (
                f"The {library} calculator cannot compute a Hessian, which "
                "`use_custom_hessian=True` requires."
            )
            raise ValueError(msg) from err
        hessian = np.asarray(hessian, dtype=np.float64)
        hessian = hessian.reshape(3 * len(atoms), 3 * len(atoms))
        return 0.5 * (hessian + hessian.T)

    return hessian_function


@freezeargs
@lru_cache
def _get_fairchem_hessian_calculator(**calc_kwargs: Any) -> FAIRChemCalculator:
    """
    Load a FAIRChem calculator with Hessian prediction enabled. It is cached
    like the calculators of [quacc.recipes.mlip._base.pick_calculator][].

    Parameters
    ----------
    **calc_kwargs
        Keyword arguments for `FAIRChemCalculator.from_model_checkpoint()`,
        including `task_name`. `inference_settings`, if given, must be the
        name of a preset.

    Returns
    -------
    FAIRChemCalculator
        A calculator that predicts the Hessian for `task_name`.
    """
    from dataclasses import fields, replace

    from fairchem.core import FAIRChemCalculator
    from fairchem.core.units.mlip_unit.api.inference import guess_inference_settings

    calc_kwargs = _thaw(frozendict(calc_kwargs))
    # The same default as `pick_calculator`
    settings = guess_inference_settings(
        calc_kwargs.get("inference_settings", "single_point")
    )
    changes: dict[str, Any] = {
        "predict_untrained_hessian": {calc_kwargs["task_name"]},
        "hessian_vmap": False,
        "tf32": False,
        "compile": False,
    }
    field_names = {field.name for field in fields(settings)}
    if "nitro" in field_names:  # fairchem>=2.26
        changes["nitro"] = False
    if "execution_mode" in field_names:
        # On a GPU, fairchem picks the `umas_fast_gpu` backend for UMA-S by
        # default, whose Hessian is wrong (NH3 with uma-s-1p1 and fairchem
        # 2.26 on an A100: errors of 70 eV/Å^2 and five negative eigenvalues
        # at the transition state), while the general backend matches a
        # finite-difference Hessian.
        changes["execution_mode"] = "general"
    return FAIRChemCalculator.from_model_checkpoint(
        **calc_kwargs | {"inference_settings": replace(settings, **changes)}
    )
