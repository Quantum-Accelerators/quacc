"""
Base class for runners.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, TypeVar

from quacc.runners.prep import calc_cleanup, calc_setup

if TYPE_CHECKING:
    from ase.atoms import Atoms

    from quacc.types import CopyFiles


AtomsT = TypeVar("AtomsT", "Atoms", "list[Atoms]")


@dataclass
class BaseRunner[AtomsT: ("Atoms", "list[Atoms]")]:
    """
    A base class for runners that sets up the calculation and cleans up the scratch directory.

    Attributes
    ----------
    atoms
        Atoms object with calculator attached (or no Atoms object at all).
    """

    atoms: AtomsT | None = None

    def setup(self: BaseRunner[Atoms], copy_files: CopyFiles | None = None) -> None:
        """
        Perform setup operations on the runtime directory.

        Parameters
        ----------
        copy_files
            Files to copy to runtime directory.

        Returns
        -------
        None
        """
        self.tmpdir, self.job_results_dir = calc_setup(
            self.atoms, copy_files=copy_files
        )

    def cleanup(self: BaseRunner[Atoms]) -> None:
        """
        Perform cleanup operations on the runtime directory.

        Returns
        -------
        None
        """
        calc_cleanup(self.atoms, self.tmpdir, self.job_results_dir)
