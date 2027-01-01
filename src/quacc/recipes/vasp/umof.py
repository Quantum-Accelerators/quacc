"""
uMOF-compatible VASP static calculation recipe.

uMOF was generated with the MatPES settings of pymatgen from before
[materialsproject/pymatgen#3916](https://github.com/materialsproject/pymatgen/pull/3916),
which changed the default PAW potentials of several elements. This recipe runs
an r2SCAN [quacc.recipes.vasp.matpes.matpes_static_job][] with the MatPES YAML files from
pymatgen 2024.11.13, the last release before that change, which are bundled with quacc.

!!! Important

    Make sure that you use the PBE .64 pseudopotentials.
"""

from __future__ import annotations

from importlib.util import find_spec
from pathlib import Path
from typing import TYPE_CHECKING

from monty.dev import requires
from monty.serialization import loadfn

from quacc import job
from quacc.calculators.vasp import pymatgen_yamls
from quacc.calculators.vasp.params import MPtoASEConverter
from quacc.recipes.vasp.matpes import matpes_static_job
from quacc.utils.dicts import recursive_dict_merge
from quacc.wflow_tools.customizers import strip_decorator

has_atomate2 = bool(find_spec("atomate2"))

if TYPE_CHECKING:
    from typing import Any

    from ase.atoms import Atoms

    from quacc.types import SourceDirectory, VaspSchema


@job
@requires(has_atomate2, "atomate2 is not installed. Run `pip install quacc[atomate2]`")
def umof_static_job(
    atoms: Atoms,
    *,
    auto_ispin: bool = False,
    prev_dir: SourceDirectory | None = None,
    **calc_kwargs: Any,
) -> VaspSchema:
    """
    Function to run a uMOF-compatible r2SCAN static calculation.

    Parameters
    ----------
    atoms
        Atoms object
    auto_ispin
        If generating input set from a previous calculation, this controls whether
        to disable magnetisation (ISPIN = 1) if the absolute value of all magnetic
        moments are less than 0.02.
    prev_dir
        A previous directory for a prior step in the workflow.
    **calc_kwargs
        Keyword arguments for [quacc.recipes.vasp.matpes.matpes_static_job][],
        such as `kspacing`, `use_improvements`, and `write_large_files`, or
        custom kwargs for the Vasp calculator. For a list of available
        calculator keys, refer to [quacc.calculators.vasp.vasp.Vasp][]. All of
        the ASE Vasp calculator keyword arguments are supported.

    Returns
    -------
    VaspSchema
        Dictionary of results from [quacc.schemas.vasp.VaspSummarize.run][].
        See the type-hint for the data structure.
    """
    from pymatgen.io.vasp.sets import MatPESStaticSet

    class Pre3916MatPESStaticSet(MatPESStaticSet):
        CONFIG = _load_pymatgen_yaml("MatPESStaticSet", "2024.11.13")

    converter = MPtoASEConverter(atoms=atoms, prev_dir=prev_dir)
    old_params = converter.convert_input_set(
        Pre3916MatPESStaticSet(auto_ispin=auto_ispin)
    )
    new_params = converter.convert_input_set(MatPESStaticSet(auto_ispin=auto_ispin))

    # Pass on only what the old YAMLs change, so that matpes_static_job still
    # applies its level-of-theory and other settings on top
    calc_defaults = {
        key: value for key, value in old_params.items() if new_params.get(key) != value
    }
    calc_flags = recursive_dict_merge(calc_defaults, calc_kwargs)

    # A job cannot call another job under every workflow engine
    return strip_decorator(matpes_static_job)(
        atoms, level="r2SCAN", auto_ispin=auto_ispin, prev_dir=prev_dir, **calc_flags
    )


def _load_pymatgen_yaml(name: str, version: str) -> dict[str, Any]:
    """
    Load a bundled pymatgen YAML file, merged onto its parents from the same
    pymatgen version.

    Parameters
    ----------
    name
        The name of the YAML file, without the version or extension.
    version
        The pymatgen version in the filename.

    Returns
    -------
    dict[str, Any]
        The pymatgen input set configuration.
    """
    yaml_dir = Path(pymatgen_yamls.__file__).parent
    config = loadfn(yaml_dir / f"{name}_{version}.yaml")
    if "PARENT" in config:
        config = recursive_dict_merge(
            _load_pymatgen_yaml(config["PARENT"], version), config
        )
    return config
