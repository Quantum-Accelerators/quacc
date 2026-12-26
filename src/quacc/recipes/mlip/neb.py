"""Nudged elastic band recipes for universal machine-learned interatomic potentials."""

from __future__ import annotations

from typing import TYPE_CHECKING

from ase.mep import NEB
from ase.optimize import FIRE

from quacc import job, strip_decorator
from quacc.recipes.mlip._base import pick_calculator
from quacc.recipes.mlip.core import relax_job
from quacc.runners.ase import Runner
from quacc.schemas.ase import Summarize
from quacc.utils.dicts import recursive_dict_merge

if TYPE_CHECKING:
    from typing import Any, Literal

    from ase.atoms import Atoms

    from quacc.types import NebSchema


@job
def neb_job(
    reactant_atoms: Atoms,
    product_atoms: Atoms,
    library: Literal["fairchem", "matcalc", "rootstock"],
    interpolation_method: Literal["linear", "idpp"] = "linear",
    n_images: int = 10,
    relax_job_kwargs: dict[str, Any] | None = None,
    interpolate_kwargs: dict[str, Any] | None = None,
    neb_kwargs: dict[str, Any] | None = None,
    opt_params: dict[str, Any] | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> NebSchema:
    """
    Carry out a nudged elastic band (NEB) calculation between a reactant and a
    product, consisting of:

    1. Relaxation of the reactant and the product
        - job: [quacc.recipes.mlip.core.relax_job][]

    2. Interpolation of the initial band between the relaxed endpoints

    3. Climbing-image NEB optimization of the band

    The highest-energy image of the final band (`neb_results["ts_atoms"]`)
    approximates the transition state and is a starting guess for a
    transition-state search.

    !!! Note

        All images share the one calculator from
        [quacc.recipes.mlip._base.pick_calculator][], so the model is only
        loaded once. ASE then re-evaluates the two fixed endpoints at each NEB
        step and does not store their results in the trajectory; their
        energies are in `relax_reactant` and `relax_product`. For `fairchem`,
        `neb_kwargs={"allow_shared_calculator": False}` gives each image its
        own copy of the calculator instead. The `matcalc` and `rootstock`
        calculators cannot be copied once they have run, which they have by
        the time the band is optimized.

    !!! Note

        The `fairchem` calculator compares `atoms.info` between calls, which
        fails if it holds NumPy arrays, such as the `adsorbate_info` that
        `ase.build.add_adsorbate` adds. Remove such entries (e.g.
        `atoms.info.pop("adsorbate_info", None)`) before running this job.

    Parameters
    ----------
    reactant_atoms
        Atoms object for the reactant.
    product_atoms
        Atoms object for the product, with the same atoms in the same order as
        `reactant_atoms`.
    library
        MLIP library to use:
        - `fairchem` passes `**calc_kwargs` to `FAIRChemCalculator.from_model_checkpoint()`
        - `matcalc` passes `**calc_kwargs` to `matcalc.load_fp()`
        - `rootstock` passes `**calc_kwargs` to `rootstock.RootstockCalculator()`
    interpolation_method
        Method used to interpolate the initial band between the relaxed
        endpoints: `"linear"` or `"idpp"` (image-dependent pair potential).
    n_images
        Total number of images in the band, including the two endpoints.
    relax_job_kwargs
        Keyword arguments for [quacc.recipes.mlip.core.relax_job][], used for
        both endpoints. The `library` and `**calc_kwargs` are passed for you.
    interpolate_kwargs
        Keyword arguments for `ase.mep.NEB.interpolate()`, e.g. `mic`.
    neb_kwargs
        Keyword arguments for the `ase.mep.NEB` class. Defaults to
        `{"climb": True, "method": "improvedtangent", "allow_shared_calculator": True}`.
        With `remove_rotation_and_translation=True`, the product is also
        aligned onto the reactant before the band is interpolated.
    opt_params
        Keyword arguments for [quacc.runners.ase.Runner.run_neb][]: `fmax`,
        `max_steps`, `optimizer`, `optimizer_kwargs`, and `run_kwargs`.
        Defaults to `{"fmax": 0.05, "max_steps": 1000, "optimizer": FIRE}`.
        FIRE checks the force on every moving image, including the climbing
        image; ASE's `NEBOptimizer` leaves the climbing image out of its
        convergence check. Pass the NEB settings as `neb_kwargs` instead.
    additional_fields
        Additional fields to add to the NEB results dictionary.
    **calc_kwargs
        Custom kwargs for the underlying MLIP library, all passed by keyword.
        `matcalc` requires `name`, `rootstock` requires `checkpoint`, and
        `fairchem` requires `name_or_path` (plus `task_name` for UMA
        checkpoints). See [quacc.recipes.mlip._base.pick_calculator][] for
        details and examples.

    Returns
    -------
    NebSchema
        Dictionary of results. `neb_results` is from
        [quacc.schemas.ase.Summarize.neb][]. See the type-hint for the data
        structure.

    Raises
    ------
    ValueError
        If `n_images` leaves no image between the endpoints, or if
        `opt_params` contains `neb_kwargs`.

    Examples
    --------
    >>> neb_job(
    ...     reactant, product, "fairchem", name_or_path="uma-s-1p1", task_name="omol"
    ... )
    >>> neb_job(reactant, product, "matcalc", name="TensorNet-MatPES-PBE-2025.2")
    >>> neb_job(
    ...     reactant,
    ...     product,
    ...     "rootstock",
    ...     interpolation_method="idpp",
    ...     checkpoint="mace-mp-0-medium",
    ... )
    """
    if n_images < 3:
        msg = f"n_images must be at least 3 to have an image between the endpoints, not {n_images}."
        raise ValueError(msg)
    if opt_params and "neb_kwargs" in opt_params:
        msg = "Pass the NEB settings as neb_kwargs, not in opt_params."
        raise ValueError(msg)

    neb_defaults = {
        "climb": True,
        "method": "improvedtangent",
        "allow_shared_calculator": True,
    }
    opt_defaults = {"fmax": 0.05, "max_steps": 1000, "optimizer": FIRE}
    neb_flags = recursive_dict_merge(neb_defaults, neb_kwargs)
    opt_flags = recursive_dict_merge(opt_defaults, opt_params)

    relax_job_kwargs = relax_job_kwargs or {}
    relax_reactant = strip_decorator(relax_job)(
        reactant_atoms, library, **relax_job_kwargs, **calc_kwargs
    )
    relax_product = strip_decorator(relax_job)(
        product_atoms, library, **relax_job_kwargs, **calc_kwargs
    )

    # Interior images start as copies of the reactant, so they keep its
    # atoms.info (e.g. the charge and spin read by UMA's omol task)
    reactant = relax_reactant["atoms"]
    images = [reactant.copy() for _ in range(n_images - 1)]
    images.append(relax_product["atoms"].copy())

    # Interpolate without a climbing image, which would distort IDPP, but
    # align the endpoints first if the NEB removes rotation and translation
    NEB(
        images,
        method="improvedtangent",
        remove_rotation_and_translation=neb_flags.get(
            "remove_rotation_and_translation", False
        ),
    ).interpolate(method=interpolation_method, **(interpolate_kwargs or {}))

    calc = pick_calculator(library, **calc_kwargs)
    dyn = Runner(images, calc).run_neb(neb_kwargs=neb_flags, **opt_flags)

    return {
        "relax_reactant": relax_reactant,
        "relax_product": relax_product,
        "initial_images": images,
        "neb_results": Summarize(
            additional_fields={"name": f"{library} NEB"} | (additional_fields or {})
        ).neb(dyn, n_images),
    }
