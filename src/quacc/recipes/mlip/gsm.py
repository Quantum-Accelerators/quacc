"""Growing string method recipes for universal machine-learned interatomic potentials."""

from __future__ import annotations

from contextlib import chdir
from importlib.util import find_spec
from logging import getLogger
from typing import TYPE_CHECKING, cast, override

from ase.atoms import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.units import Bohr, Hartree
from monty.dev import requires

from quacc import get_settings, job
from quacc.recipes.mlip._base import pick_calculator
from quacc.runners._base import BaseRunner
from quacc.runners.prep import terminate
from quacc.schemas.ase import Summarize
from quacc.utils.dicts import clean_dict, recursive_dict_merge

has_pygsm = bool(find_spec("pyGSM"))

if TYPE_CHECKING:
    from typing import Any, Literal

    from ase.calculators.calculator import BaseCalculator, Calculator
    from numpy.typing import NDArray
    from pyGSM.growing_string_methods import DE_GSM

    from quacc.types import GsmParams, GsmSchema

LOGGER = getLogger(__name__)

_ALLOWED_GSM_VALUES = {
    "optimizer_method": ("eigenvector_follow", "lbfgs"),
    "coordinate_type": ("TRIC", "DLC", "HDLC"),
    "line_search": ("NoLineSearch", "backtrack"),
}


@job
@requires(has_pygsm, "pyGSM must be installed. Refer to the quacc documentation.")
def gsm_job(
    reactant_atoms: Atoms,
    product_atoms: Atoms,
    library: Literal["fairchem", "matcalc", "rootstock"],
    gsm_params: GsmParams | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> GsmSchema:
    """
    Find a reaction path and transition-state guess with the double-ended growing
    string method (DE-GSM), as implemented in
    [pyGSM](https://github.com/ZimmermanGroup/pyGSM).

    Only molecules (no periodic boundary conditions) are supported. The endpoints
    are held fixed, so relax them first (e.g. with
    [quacc.recipes.mlip.core.relax_job][]). The reactant's `info` (without quacc's
    `_id` and `_old_ids`) is copied unchanged to every structure that the
    calculator evaluates and to the returned Atoms objects, so charge- and
    spin-aware models see `info["charge"]` and `info["spin"]` if they are set.
    pyGSM itself reads the total charge and spin multiplicity from the same keys,
    defaulting to 0 and 1.

    !!! Warning "This job changes the working directory of the whole process"

        pyGSM writes its scratch files relative to the current working directory,
        so this job changes the working directory of the Python process to its
        temporary directory while the string is grown and optimized. No other
        quacc job of any kind may run concurrently in another thread of the same
        process. Run GSM jobs in their own process instead (e.g. with a
        process-based executor). pyGSM also calls `mkdir -p` through the shell, so
        this job only runs on Linux and macOS.

    Parameters
    ----------
    reactant_atoms
        Reactant Atoms object.
    product_atoms
        Product Atoms object, with the same atoms in the same order as the reactant.
    library
        MLIP library to use:
        - `fairchem` passes `**calc_kwargs` to `FAIRChemCalculator.from_model_checkpoint()`
        - `matcalc` passes `**calc_kwargs` to `matcalc.load_fp()`
        - `rootstock` passes `**calc_kwargs` to `rootstock.RootstockCalculator()`
    gsm_params
        Dictionary of custom kwargs for the growing string method. Keys that are not
        given take the defaults below. Where the default differs from that of
        pyGSM's command-line driver, the latter is given as well. Gradients and
        steps are measured in pyGSM's delocalized internal coordinates, whose
        lengths are in Angstrom and angles in radians.

        - `num_nodes` (9; pyGSM: 11): Number of nodes in the string, including
          the endpoints. pyGSM may add a node next to the transition state while
          optimizing.
        - `optimizer_method` (`"eigenvector_follow"`): Node optimizer, either
          `"eigenvector_follow"` or `"lbfgs"`. Only `"eigenvector_follow"` builds
          the Hessian for the exact transition-state search, so `"lbfgs"` requires
          `only_climb=True`.
        - `coordinate_type` (`"TRIC"`): Internal coordinates, one of `"TRIC"`,
          `"DLC"`, or `"HDLC"`.
        - `line_search` (`"NoLineSearch"`): Either `"NoLineSearch"` or `"backtrack"`.
        - `only_climb` (False): Climb the highest-energy node without the exact
          transition-state search.
        - `step_size_cap` (0.1): Maximum optimization step, in Angstrom (pyGSM's
          `DMAX`).
        - `add_node_tol` (0.1; pyGSM: 0.01): Gradient RMS, in Hartree/Angstrom,
          below which the frontier nodes are considered converged and a new node
          is added while growing the string (pyGSM's `ADD_NODE_TOL`).
        - `conv_tol` (0.001; pyGSM: 0.0005): Gradient RMS convergence tolerance
          for the string, in Hartree/Angstrom (pyGSM's `CONV_TOL`).
        - `conv_Ediff` (100.0): Energy-change convergence criterion, in kcal/mol
          (pyGSM's `CONV_Ediff`).
        - `conv_gmax` (100.0): Maximum-gradient convergence criterion, in
          Hartree/Angstrom (pyGSM's `CONV_gmax`).
        - `max_gsm_iterations` (100): Maximum number of cycles for growing the
          string, and again for optimizing it.
        - `max_opt_steps` (5; pyGSM: 3): Maximum number of optimization steps per
          node in each cycle.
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
    GsmSchema
        Dictionary of results. The `atoms` and `results` keys hold the
        transition-state guess (the highest-energy interior node) and its energy
        and forces, and `trajectory` and `trajectory_results` hold the final string
        from reactant to product. `converged` and `end_early` are pyGSM's flags.
        pyGSM catches any error raised while optimizing the string and sets
        `end_early`. Errors from the calculator are re-raised, so `end_early`
        mostly indicates an error inside pyGSM (it is also set if the string
        develops an intermediate more than 100 kcal/mol deep). If the
        `CHECK_CONVERGENCE` setting is True (the default), a `RuntimeError` is
        raised unless `converged` is True and `end_early` is False; set it to False
        to get unconverged strings. `ts_search_active` is False, and a warning is
        logged, if pyGSM turned off the transition-state search because the
        energy profile has no barrier or if the highest interior node is not above
        both endpoints. In that case, `atoms` is not a transition-state guess. See
        the type-hint for the data structure.

    Examples
    --------
    >>> gsm_job(
    ...     reactant, product, "fairchem", name_or_path="uma-s-1p1", task_name="omol"
    ... )
    >>> gsm_job(
    ...     reactant,
    ...     product,
    ...     "matcalc",
    ...     name="TensorNet-MatPES-PBE-2025.2",
    ...     gsm_params={
    ...         "num_nodes": 11,
    ...         "optimizer_method": "lbfgs",
    ...         "only_climb": True,
    ...     },
    ... )
    """
    gsm_defaults = {
        "num_nodes": 9,
        "optimizer_method": "eigenvector_follow",
        "coordinate_type": "TRIC",
        "line_search": "NoLineSearch",
        "only_climb": False,
        "step_size_cap": 0.1,
        "add_node_tol": 0.1,
        "conv_tol": 0.001,
        "conv_Ediff": 100.0,
        "conv_gmax": 100.0,
        "max_gsm_iterations": 100,
        "max_opt_steps": 5,
    }
    gsm_flags = recursive_dict_merge(gsm_defaults, gsm_params)
    if unknown := sorted(gsm_flags.keys() - gsm_defaults.keys()):
        msg = f"Unknown gsm_params: {unknown}."
        raise ValueError(msg)
    for key, allowed in _ALLOWED_GSM_VALUES.items():
        if gsm_flags[key] not in allowed:
            msg = f"Unsupported {key} {gsm_flags[key]!r}. Choose from {allowed}."
            raise ValueError(msg)
    if gsm_flags["optimizer_method"] == "lbfgs" and not gsm_flags["only_climb"]:
        msg = (
            "optimizer_method='lbfgs' requires only_climb=True: pyGSM's exact "
            "transition-state search needs the Hessian that only "
            "eigenvector_follow builds."
        )
        raise ValueError(msg)
    if reactant_atoms.get_chemical_symbols() != product_atoms.get_chemical_symbols():
        msg = "The reactant and product must have the same atoms in the same order."
        raise ValueError(msg)
    if reactant_atoms.pbc.any() or product_atoms.pbc.any():
        msg = (
            "gsm_job only supports molecules: pyGSM's internal coordinates do not "
            "account for periodic boundary conditions."
        )
        raise ValueError(msg)

    # Every structure the calculator sees is a copy of this template, which keeps
    # the reactant's info (e.g. charge and spin) but not its quacc IDs
    info = {
        key: value
        for key, value in reactant_atoms.info.items()
        if key not in ("_id", "_old_ids")
    }
    template = Atoms(
        numbers=reactant_atoms.numbers,
        positions=reactant_atoms.positions,
        cell=reactant_atoms.cell,
        info=info,
    )
    calc = pick_calculator(library, **calc_kwargs)

    # pyGSM writes scratch/ and *.xyz files relative to the working directory, so
    # run it from inside the job's tmpdir rather than wherever the job was launched.
    runner = BaseRunner()
    runner.setup()
    try:
        with chdir(runner.tmpdir):
            gsm = _run_de_gsm(
                template,
                product_atoms.get_positions(),
                calc,
                charge=int(info.get("charge", 0)),
                multiplicity=int(info.get("spin", 1)),
                **gsm_flags,
            )
    except Exception as exception:
        terminate(runner.tmpdir, exception)
    runner.cleanup()

    # isConverged is only set once pyGSM starts optimizing the grown string
    converged = bool(getattr(gsm, "isConverged", False))
    end_early = bool(gsm.end_early)
    if get_settings().CHECK_CONVERGENCE and (not converged or end_early):
        msg = (
            f"GSM did not converge (converged={converged}, end_early={end_early}). "
            f"Refer to {runner.job_results_dir}"
        )
        raise RuntimeError(msg)

    trajectory, energies = [], []
    for geometry in gsm.geometries:
        frame = _attach_calculator(template, geometry, calc)
        energies.append(frame.get_potential_energy())
        frame.calc = SinglePointCalculator(
            frame, energy=energies[-1], forces=frame.get_forces()
        )
        trajectory.append(frame)

    ts_index = gsm.TSnode
    ts_search_active = bool(gsm.climber) and energies[ts_index] > max(
        energies[0], energies[-1]
    )
    if not ts_search_active:
        LOGGER.warning(
            "pyGSM found no barrier between the reactant and product, so the "
            "highest-energy node is not a transition-state guess. Refer to "
            f"{runner.job_results_dir}"
        )

    base_task_doc = Summarize(directory=runner.job_results_dir).run(
        trajectory[ts_index], reactant_atoms
    )
    gsm_fields = {
        # The frames carry SinglePointCalculators, so record the MLIP's parameters
        "parameters": calc.parameters,
        "parameters_gsm": gsm_flags,
        "converged": converged,
        "end_early": end_early,
        "ts_search_active": ts_search_active,
        "trajectory": trajectory,
        "trajectory_results": [frame.calc.results for frame in trajectory],
    }
    unsorted_task_doc = (
        base_task_doc
        | gsm_fields
        | {"name": f"{library} GSM"}
        | (additional_fields or {})
    )
    return cast("GsmSchema", clean_dict(unsorted_task_doc))


def _attach_calculator(
    template: Atoms, geometry: list[list[Any]], calculator: BaseCalculator
) -> Atoms:
    """
    Copy the template to the positions of a pyGSM geometry and attach a calculator.

    Parameters
    ----------
    template
        Atoms object whose atoms, cell, and `info` are copied.
    geometry
        pyGSM geometry, i.e. a list of `[symbol, x, y, z]` entries in Angstrom.
    calculator
        Calculator to attach.

    Returns
    -------
    Atoms
        The copied Atoms object with the calculator attached.
    """
    atoms = template.copy()
    atoms.positions = [coords[1:4] for coords in geometry]
    atoms.calc = calculator
    return atoms


def _run_de_gsm(
    template: Atoms,
    product_positions: NDArray,
    calculator: BaseCalculator,
    *,
    charge: int,
    multiplicity: int,
    num_nodes: int,
    optimizer_method: Literal["eigenvector_follow", "lbfgs"],
    coordinate_type: Literal["TRIC", "DLC", "HDLC"],
    line_search: Literal["NoLineSearch", "backtrack"],
    only_climb: bool,
    step_size_cap: float,
    add_node_tol: float,
    conv_tol: float,
    conv_Ediff: float,
    conv_gmax: float,
    max_gsm_iterations: int,
    max_opt_steps: int,
) -> DE_GSM:
    """
    Set up and run a DE-GSM calculation with pyGSM in the current working
    directory. The setup follows pyGSM's command-line driver, with fixed
    endpoints. See [quacc.recipes.mlip.gsm.gsm_job][] for the parameters.

    Parameters
    ----------
    template
        Reactant Atoms object.
    product_positions
        Product positions, in the same atom order as the template.
    calculator
        Calculator to evaluate the nodes with.
    charge
        Total charge, for pyGSM's bookkeeping.
    multiplicity
        Spin multiplicity, for pyGSM's bookkeeping.
    num_nodes
        Number of nodes in the string.
    optimizer_method
        Node optimizer.
    coordinate_type
        Internal coordinate system.
    line_search
        Line search for the node optimizer.
    only_climb
        Climb without the exact transition-state search.
    step_size_cap
        Maximum optimization step.
    add_node_tol
        Gradient RMS tolerance for adding a node while growing the string.
    conv_tol
        Gradient RMS convergence tolerance.
    conv_Ediff
        Energy-change convergence criterion.
    conv_gmax
        Maximum-gradient convergence criterion.
    max_gsm_iterations
        Maximum number of cycles for growing the string, and again for optimizing it.
    max_opt_steps
        Maximum number of optimization steps per node in each cycle.

    Returns
    -------
    DE_GSM
        The pyGSM string after `go_gsm()` has returned.

    Raises
    ------
    RuntimeError
        If the string could not be grown within `max_gsm_iterations` cycles.
    Exception
        The first error raised by the calculator, including errors that pyGSM
        caught while optimizing the string.
    """
    from pyGSM.coordinate_systems import (
        DelocalizedInternalCoordinates,
        PrimitiveInternalCoordinates,
        Topology,
    )
    from pyGSM.growing_string_methods import DE_GSM
    from pyGSM.level_of_theories.ase import ASELoT
    from pyGSM.molecule import Molecule
    from pyGSM.optimizers import eigenvector_follow, lbfgs
    from pyGSM.potential_energy_surfaces import PES
    from pyGSM.utilities.elements import ElementData

    calculator_errors: list[Exception] = []

    class _TemplateASELoT(ASELoT):
        """
        pyGSM's ASE level of theory, evaluated on copies of the template.

        pyGSM's `ASELoT` rebuilds a bare Atoms object from the symbols and
        positions, so the reactant's `info` (e.g. charge and spin) never reaches
        the calculator, and older pyGSM versions attach the calculator with the
        deprecated `Atoms.set_calculator`. Energies and forces are always computed
        together, and calculator errors are recorded because pyGSM swallows
        errors raised while optimizing the string.
        """

        @override
        def run(
            self,
            geom: list[list[Any]],
            mult: int,
            ad_idx: int,
            runtype: str = "gradient",
        ) -> None:
            atoms = _attach_calculator(template, geom, self.ase_calculator)
            try:
                forces = atoms.get_forces()
                energy = atoms.get_potential_energy()
            except Exception as exception:
                calculator_errors.append(exception)
                raise
            self._Gradients[(mult, ad_idx)] = self.Gradient(
                -forces * Bohr / Hartree, "Hartree/Bohr"
            )
            self._Energies[(mult, ad_idx)] = self.Energy(energy / Hartree, "Hartree")
            self.write_E_to_file()
            self.hasRanForCurrentCoords = True

    geom = [[atom.symbol, *atom.position] for atom in template]
    lot = _TemplateASELoT.from_options(
        # pyGSM annotates this as Calculator, but any BaseCalculator works
        cast("Calculator", calculator),
        geom=geom,
        charge=charge,
        states=[(multiplicity, 0)],
        gradient_states=[(multiplicity, 0)],
    )
    pes = PES.from_options(lot=lot, ad_idx=0, multiplicity=multiplicity)

    # Internal coordinates built from the union of the reactant and product bonds
    element_data = ElementData()
    elements = [element_data.from_symbol(symbol) for symbol in template.symbols]
    coordinate_flags = {
        "connect": coordinate_type == "DLC",
        "addtr": coordinate_type == "TRIC",
        "addcart": coordinate_type == "HDLC",
    }
    topology = Topology.build_topology(xyz=template.positions, atoms=elements)
    topology.add_edges_from(
        Topology.build_topology(xyz=product_positions, atoms=elements).edges()
    )
    primitives = PrimitiveInternalCoordinates.from_options(
        xyz=template.positions, atoms=elements, topology=topology, **coordinate_flags
    )
    primitives.add_union_primitives(
        PrimitiveInternalCoordinates.from_options(
            xyz=product_positions, atoms=elements, topology=topology, **coordinate_flags
        )
    )
    coord_obj = DelocalizedInternalCoordinates.from_options(
        xyz=template.positions,
        atoms=elements,
        primitives=primitives,
        **coordinate_flags,
    )

    reactant = Molecule.from_options(
        geom=geom,
        PES=pes,
        coord_obj=coord_obj,
        Form_Hessian=optimizer_method == "eigenvector_follow",
    )
    product = Molecule.copy_from_options(
        reactant,
        xyz=product_positions,
        new_node_id=num_nodes - 1,
        copy_wavefunction=False,
    )

    # pyGSM type-checks its options, so pass floats even if ints were given
    optimizer_class = (
        eigenvector_follow if optimizer_method == "eigenvector_follow" else lbfgs
    )
    optimizer = optimizer_class.from_options(
        print_level=1,
        Linesearch=line_search,
        update_hess_in_bg=not (only_climb or optimizer_method == "lbfgs"),
        conv_Ediff=float(conv_Ediff),
        conv_gmax=float(conv_gmax),
        DMAX=float(step_size_cap),
        opt_climb=only_climb,
    )
    gsm = DE_GSM.from_options(
        reactant=reactant,
        product=product,
        nnodes=num_nodes,
        CONV_TOL=float(conv_tol),
        CONV_gmax=float(conv_gmax),
        CONV_Ediff=float(conv_Ediff),
        ADD_NODE_TOL=float(add_node_tol),
        growth_direction=0,
        optimizer=optimizer,
        print_level=1,
        mp_cores=1,
        interp_method="DLC",
    )
    try:
        gsm.go_gsm(max_gsm_iterations, max_opt_steps, rtype=1 if only_climb else 2)
    except Exception as exception:
        # When growth runs out of cycles, pyGSM returns a partial string and then
        # fails on it with an opaque AssertionError
        if isinstance(exception, AssertionError) and any(
            node is None for node in gsm.nodes
        ):
            msg = (
                "pyGSM could not grow the string within "
                f"max_gsm_iterations={max_gsm_iterations} cycles."
            )
            raise RuntimeError(msg) from exception
        raise
    if calculator_errors:
        raise calculator_errors[0]
    return gsm
