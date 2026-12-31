"""MP-ALOE-compatible VASP recipes."""

from __future__ import annotations

from typing import TYPE_CHECKING

from quacc import job
from quacc.calculators.vasp.params import MPtoASEConverter
from quacc.recipes.vasp._base import run_and_summarize

if TYPE_CHECKING:
    from typing import Any

    from ase.atoms import Atoms

    from quacc.types import SourceDirectory, VaspSchema


@job
def mp_aloe_static_job(
    atoms: Atoms,
    prev_dir: SourceDirectory | None = None,
    additional_fields: dict[str, Any] | None = None,
    write_large_files: bool = True,
    **calc_kwargs: Any,
) -> VaspSchema:
    """
    Run a static calculation with MP-ALOE settings.

    The recipe uses the pymatgen MP24 relaxation settings with a plane-wave
    cutoff of 680 eV and ``KSPACING = 0.2``.

    Parameters
    ----------
    atoms
        Atoms object.
    prev_dir
        A previous directory for a prior step in the workflow.
    additional_fields
        Additional fields to add to the results dictionary.
    write_large_files
        Whether to write out large output files. If False, LAECHG, LCHARG, LELF,
        LVTOT, and LWAVE are set to False so that the AECCAR*, CHG, CHGCAR,
        ELFCAR, LOCPOT, TAUCAR, and WAVECAR files are not written.
    **calc_kwargs
        Custom kwargs for the Vasp calculator. Set a value to ``None`` to
        remove a pre-existing key entirely. User values take precedence over
        the MP-ALOE defaults.

    Returns
    -------
    VaspSchema
        Dictionary of results from [quacc.schemas.vasp.VaspSummarize.run][].
    """
    from pymatgen.io.vasp.sets import MP24RelaxSet

    calc_defaults = MPtoASEConverter(atoms=atoms, prev_dir=prev_dir).convert_input_set(
        MP24RelaxSet()
    )
    calc_defaults |= {"kspacing": 0.2, "nsw": 0, "incar_copilot_mode": "critical"}
    if not write_large_files:
        calc_defaults |= {
            "laechg": False,
            "lcharg": False,
            "lelf": False,
            "lvtot": False,
            "lwave": False,
        }

    return run_and_summarize(
        atoms,
        calc_defaults=calc_defaults,
        calc_swaps=calc_kwargs,
        additional_fields={"name": "MP-ALOE Static"} | (additional_fields or {}),
        copy_files=[{"source": prev_dir, "filenames": ["CHGCAR*", "WAVECAR*"]}]
        if prev_dir
        else None,
    )
