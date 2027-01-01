from __future__ import annotations

from contextlib import suppress
from importlib.util import find_spec
from pathlib import Path
from typing import TYPE_CHECKING

from monty.dev import requires

from quacc import JobFailure
from quacc.runners.ase import BaseRunner
from quacc.runners.prep import terminate

has_phonopy = bool(find_spec("phonopy"))
has_seekpath = bool(find_spec("seekpath"))


if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from numpy.typing import NDArray

    if has_phonopy:
        from phonopy import Phonopy


class PhonopyRunner(BaseRunner):
    def __init__(self) -> None:
        """
        Initialize the PhonopyRunner.

        Returns
        -------
        None
        """
        self.setup()

    @requires(has_phonopy, "Phonopy is not installed.")
    @requires(has_seekpath, "Seekpath is not installed")
    def run_phonopy(
        self,
        phonon: Phonopy,
        forces: NDArray | Sequence[NDArray] | Sequence[Sequence[Sequence[float]]],
        symmetrize: bool = False,
        t_step: float = 10,
        t_min: float = 0,
        t_max: float = 1000,
        mesh_kwargs: dict[str, Any] | None = None,
        total_dos_kwargs: dict[str, Any] | None = None,
        thermal_properties_kwargs: dict[str, Any] | None = None,
    ) -> Phonopy:
        """
        Run a phonopy calculation in a temporary directory and
        copy the results to the job results directory.

        Parameters
        ----------
        phonon
            Phonopy object
        forces
            Forces on the atoms
        symmetrize
            Whether to symmetrize the force constants
        t_step
            Temperature step
        t_min
            Minimum temperature
        t_max
            Maximum temperature
        mesh_kwargs
            Keyword arguments for `Phonopy.run_mesh`. Eigenvectors are included
            unless `with_eigenvectors` is set to False.
        total_dos_kwargs
            Keyword arguments for `Phonopy.run_total_dos`.
        thermal_properties_kwargs
            Keyword arguments for `Phonopy.run_thermal_properties`. These override
            `t_min`, `t_max`, and `t_step`. Explicit `temperatures` take precedence
            over the temperature range.

        Returns
        -------
        Phonopy
            The phonopy object with the results.
        """

        try:
            # Run phonopy
            phonon.forces = forces
            phonon.produce_force_constants()

            if symmetrize:
                phonon.symmetrize_force_constants()
                phonon.symmetrize_force_constants_by_space_group()

            mesh_params = {"with_eigenvectors": True} | (mesh_kwargs or {})
            thermal_params = {"t_step": t_step, "t_max": t_max, "t_min": t_min} | (
                thermal_properties_kwargs or {}
            )
            phonon.run_mesh(**mesh_params)
            phonon.run_total_dos(**(total_dos_kwargs or {}))
            phonon.run_thermal_properties(**thermal_params)
            phonon.auto_band_structure(
                write_yaml=True,
                filename=Path(self.tmpdir, "phonopy_auto_band_structure.yaml"),
            )
            phonon.save(
                Path(self.tmpdir, "phonopy.yaml"), settings={"force_constants": True}
            )
            vars(phonon)["directory"] = self.job_results_dir
        except Exception as exception:
            # Move the files to a `failed-` directory, as the other runners do,
            # but keep raising the original exception
            with suppress(JobFailure):
                terminate(self.tmpdir, exception)
            raise

        # Perform cleanup operations
        self.cleanup()

        return phonon
