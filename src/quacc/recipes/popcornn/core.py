"""Core recipes for Popcornn."""

from __future__ import annotations

from copy import deepcopy
from importlib.util import find_spec
from pathlib import Path
from typing import TYPE_CHECKING, cast

from monty.dev import requires

from quacc import job
from quacc.runners._base import BaseRunner
from quacc.runners.prep import terminate
from quacc.schemas.ase import Summarize
from quacc.utils.dicts import clean_dict, recursive_dict_merge

has_popcornn = bool(find_spec("popcornn"))

if TYPE_CHECKING:
    from typing import Any

    from ase.atoms import Atoms

    from quacc.types import PopcornnKwargs, PopcornnSchema, PopcornnStage


@job
@requires(has_popcornn, "popcornn must be installed. Refer to the quacc documentation.")
def popcornn_job(
    images: list[Atoms],
    stages: list[PopcornnStage],
    popcornn_kwargs: PopcornnKwargs | None = None,
    additional_fields: dict[str, Any] | None = None,
) -> PopcornnSchema:
    """
    Find a reaction path and its transition state with Popcornn.

    [Popcornn](https://khegazy.github.io/popcornn/) represents the reaction path as a
    neural network and optimizes it in one or more stages. Each stage runs on a
    potential that Popcornn builds by name from the stage's `potential_params`
    (e.g. `{"name": "repel"}`, or `{"name": "uma", ...}` for a UMA model). The
    transition state is the highest energy peak along the final path, and the job
    fails if the last stage finds none (e.g. if it runs with `track_ts` turned off).
    Refer to [arXiv:2611.22272](https://arxiv.org/abs/2611.22272) for details.

    Parameters
    ----------
    images
        The reactant first, the product last, and optionally intermediate images
        (e.g. a transition state guess) that the initial path is fit through. All
        images must have the same atoms in the same order. The charge and spin are
        read from `atoms.info["charge"]` and `atoms.info["spin"]`.
    stages
        The optimization stages, passed in order to `Popcornn.optimize_path`. Each
        stage is a dictionary with the stage's `potential_params`,
        `integrator_params`, and `optimizer_params`. For a list of available keys,
        refer to the Popcornn documentation or the `PopcornnStage` type-hint.
    popcornn_kwargs
        Custom kwargs for the `Popcornn` constructor. Set a value to `quacc.Remove`
        to remove a pre-existing key entirely. The default `path_params` is
        `{"name": "mlp"}`. A relative `log_file` or `log_path` is written to the
        job's run directory and moved to the results directory with the job's other
        files. The torch default dtype is set to `dtype` (`"float32"` by default)
        while the job runs and restored afterwards. For a list of available keys,
        refer to the Popcornn documentation or the `PopcornnKwargs` type-hint.
    additional_fields
        Additional fields to add to the results dictionary.

    Returns
    -------
    PopcornnSchema
        Dictionary of results. `atoms` and `results` are the transition state and its
        energy and forces on the last stage's potential, whose `potential_params`
        are stored as `parameters`. `trajectory` and `trajectory_results` are
        `num_record_points` structures along the final path, at evenly spaced values
        of the path parameter from the reactant to the product, with their energies
        and forces on the same potential. `converged` is whether the last stage met
        its `threshold`, and `stages_converged` holds that flag for every stage. All
        returned structures keep the reactant's `atoms.info`. See the type-hint for
        the data structure.

    Examples
    --------
    A geodesic interpolation on the `repel` potential, followed by a transition
    state search on UMA:

    >>> geodesic = {
    ...     "potential_params": {"name": "repel"},
    ...     "integrator_params": {"path_integrand_names": "geodesic", "rtol": 1.0},
    ...     "optimizer_params": {
    ...         "optimizer": {"name": "adam", "lr": 0.01},
    ...         "threshold": 0.1,
    ...     },
    ...     "num_optimizer_iterations": 1000,
    ...     "track_ts": False,
    ... }
    >>> pvre = {
    ...     "potential_params": {
    ...         "name": "uma",
    ...         "model_name": "uma-s-1p1",
    ...         "task_name": "omol",
    ...     },
    ...     "integrator_params": {"path_integrand_names": "pvre", "rtol": 1.0},
    ...     "optimizer_params": {
    ...         "optimizer": {"name": "adam", "lr": 0.01},
    ...         "threshold": 0.1,
    ...     },
    ...     "num_optimizer_iterations": 1000,
    ... }
    >>> result = popcornn_job([reactant, product], [geodesic, pvre])
    >>> ts_atoms = result["atoms"]
    """
    if len(images) < 2:
        msg = "Popcornn needs at least two images: the reactant and the product."
        raise ValueError(msg)
    if not stages:
        msg = "Popcornn needs at least one optimization stage."
        raise ValueError(msg)

    popcornn_defaults = {"path_params": {"name": "mlp"}}
    popcornn_flags = recursive_dict_merge(popcornn_defaults, popcornn_kwargs)
    dtype = popcornn_flags.get("dtype", "float32")
    if dtype not in ("float32", "float64"):
        msg = f"Popcornn's dtype must be 'float32' or 'float64', not {dtype!r}."
        raise ValueError(msg)

    import torch
    from popcornn import Popcornn
    from popcornn.tools import output_to_atoms

    # Atoms.copy() drops any attached calculator
    initial_images = [image.copy() for image in images]

    runner = BaseRunner()
    runner.setup()

    # Popcornn resolves relative log names against the current working directory
    run_flags = dict(popcornn_flags)
    for key in ("log_file", "log_path"):
        if run_flags.get(key) is not None:
            run_flags[key] = str(Path(runner.tmpdir, run_flags[key]))

    # Popcornn's seed reseeds torch's global RNGs (the CPU's and every CUDA
    # device's), so restore the caller's RNG state afterwards. Naming the CUDA
    # devices avoids fork_rng's warning on hosts with several GPUs.
    with torch.random.fork_rng(
        devices=range(torch.cuda.device_count()), device_type="cuda"
    ):
        # A previous job in this process may have changed the global default dtype
        # (e.g. to float64), which breaks Popcornn's tensors of the other dtype
        previous_dtype = torch.get_default_dtype()
        torch.set_default_dtype(getattr(torch, dtype))
        try:
            # Popcornn unwraps periodic positions in place, so give it copies
            mep = Popcornn([image.copy() for image in initial_images], **run_flags)
            converged = mep.optimize_path(*stages)
            ts_atoms = mep.get_ts()

            # get_discrete_path() returns positions only, so evaluate the last
            # stage's potential at the same points along the path, at most
            # max_batch points per call like the stage's integrator
            times = torch.linspace(
                mep.path.t_init.item(),
                mep.path.t_final.item(),
                mep.num_record_points,
                device=mep.device,
                dtype=mep.dtype,
            )
            max_batch = (stages[-1].get("integrator_params") or {}).get("max_batch")
            trajectory = []
            for batch in times.split(max_batch or len(times)):
                trajectory += output_to_atoms(
                    mep.path(batch, return_energies=True, return_forces=True),
                    mep.images,
                )
        except Exception as exception:
            terminate(runner.tmpdir, exception)
        finally:
            torch.set_default_dtype(previous_dtype)
    runner.cleanup()

    # Popcornn writes its own charge and spin (0 if unset) into every structure and
    # stores the path tangent dx/dt as the transition state's velocities
    for atoms in [ts_atoms, *trajectory]:
        atoms.info = deepcopy(initial_images[0].info)
    ts_atoms.set_momenta(None)

    base_task_doc = Summarize(directory=str(runner.job_results_dir)).run(
        ts_atoms, initial_images[0]
    )
    popcornn_fields = {
        # The results are from the last stage's potential
        "parameters": stages[-1].get("potential_params"),
        "parameters_popcornn": popcornn_flags,
        "stages": stages,
        "converged": converged[-1],
        "stages_converged": converged,
        "initial_images": initial_images,
        "trajectory": trajectory,
        "trajectory_results": [atoms.calc.results for atoms in trajectory],
    }
    unsorted_task_doc = (
        base_task_doc
        | popcornn_fields
        | {"name": "Popcornn"}
        | (additional_fields or {})
    )
    return cast("PopcornnSchema", clean_dict(unsorted_task_doc))
