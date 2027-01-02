"""
uMOF-compatible VASP static calculation recipe.

uMOF was generated with the MatPES settings of pymatgen from before
[materialsproject/pymatgen#3916](https://github.com/materialsproject/pymatgen/pull/3916),
which changed the default PAW potentials of several elements. This recipe runs
an r2SCAN [quacc.recipes.vasp.matpes.matpes_static_job][] with the PAW potentials
from before that change and the D4 dispersion correction, since uMOF is an
r2SCAN-D4 dataset.
"""

from __future__ import annotations

from importlib.util import find_spec
from typing import TYPE_CHECKING

from monty.dev import requires

from quacc import job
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
    write_large_files: bool = True,
    prev_dir: SourceDirectory | None = None,
    additional_fields: dict[str, Any] | None = None,
    **calc_kwargs: Any,
) -> VaspSchema:
    """
    Function to run a uMOF-compatible r2SCAN-D4 static calculation.

    Parameters
    ----------
    atoms
        Atoms object
    write_large_files
        Whether to write out large output files. If False, the AECCAR*, CHG,
        CHGCAR, ELFCAR, LOCPOT, TAUCAR, and WAVECAR files are not written.
    prev_dir
        A previous directory for a prior step in the workflow.
    additional_fields
        Additional fields to add to the results dictionary.
    **calc_kwargs
        Keyword arguments for [quacc.recipes.vasp.matpes.matpes_static_job][],
        such as `kspacing` and `use_improvements`, or
        custom kwargs for the Vasp calculator. For a list of available
        calculator keys, refer to [quacc.calculators.vasp.vasp.Vasp][]. All of
        the ASE Vasp calculator keyword arguments are supported.

    Returns
    -------
    VaspSchema
        Dictionary of results from [quacc.schemas.vasp.VaspSummarize.run][].
        See the type-hint for the data structure.
    """
    calc_defaults = {
        "ivdw": 13,
        "setups": {
            symbol: _umof_paw[symbol]
            for symbol in set(atoms.symbols)
            if symbol in _umof_paw
        },
    }
    calc_flags = recursive_dict_merge(calc_defaults, calc_kwargs)

    # A job cannot call another job under every workflow engine
    return strip_decorator(matpes_static_job)(
        atoms,
        level="r2SCAN",
        write_large_files=write_large_files,
        prev_dir=prev_dir,
        additional_fields={"name": "uMOF Static"} | (additional_fields or {}),
        **calc_flags,
    )


# The PAW potentials that materialsproject/pymatgen#3916 changed, as they were before
_umof_paw = {
    "Ba": "_sv",
    "Dy": "_3",
    "Er": "_3",
    "Ho": "_3",
    "Nd": "_3",
    "Pm": "_3",
    "Pr": "_3",
    "Sm": "_3",
    "Tb": "_3",
    "Tm": "_3",
    "Xe": "",
    "Yb": "_3",
}
