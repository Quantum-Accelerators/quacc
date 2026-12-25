"""
Utilities for reading the trajectory of a run that was carried out internally by a
code (i.e. without an ASE optimizer).
"""

from __future__ import annotations

import re
from logging import getLogger
from pathlib import Path
from typing import TYPE_CHECKING, cast

import numpy as np
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io import read
from ase.units import Hartree
from monty.io import zopen
from monty.os.path import zpath

if TYPE_CHECKING:
    from ase.atoms import Atoms

LOGGER = getLogger(__name__)


def read_trajectory(
    directory: Path | str, filename: str, file_format: str
) -> list[Atoms] | None:
    """
    Read every frame from a file that ASE can parse, such as a pw.x or Gaussian
    output file.

    Parameters
    ----------
    directory
        Directory containing the file.
    filename
        Name of the file, which may be compressed.
    file_format
        ASE file format.

    Returns
    -------
    list[Atoms] | None
        The frames, or None if the file is missing or cannot be parsed.
    """
    path = Path(zpath(str(Path(directory, filename))))
    if not path.exists():
        return None
    try:
        return cast("list[Atoms]", read(path, index=":", format=file_format))
    except Exception:
        LOGGER.warning(f"Could not read a trajectory from {path}", exc_info=True)
        return None


def read_orca_trajectory(directory: Path | str, filename: str) -> list[Atoms] | None:
    """
    Read the `<label>_trj.xyz` file written by an ORCA geometry optimization.

    Parameters
    ----------
    directory
        Directory containing the file.
    filename
        Name of the file, which may be compressed.

    Returns
    -------
    list[Atoms] | None
        The frames, with the energy of each one if it is in the comment line, or
        None if the file is missing or cannot be parsed.
    """
    frames = read_trajectory(directory, filename, "xyz")
    if not frames:
        return None

    with zopen(zpath(str(Path(directory, filename))), "rt", encoding="utf-8") as f:
        energies = re.findall(
            r"^Coordinates from ORCA-job .* E\s+(-?\d+\.\d+)", f.read(), re.MULTILINE
        )
    if len(energies) == len(frames):
        for atoms, energy in zip(frames, energies, strict=True):
            atoms.calc = SinglePointCalculator(atoms, energy=float(energy) * Hartree)

    return frames


def read_dftb_trajectory(
    directory: Path | str, final_atoms: Atoms, xyz_filename: str, log_filename: str
) -> list[Atoms] | None:
    """
    Read the trajectory of a DFTB+ geometry optimization. The positions come from
    the .xyz file (requires `Driver_AppendGeometries`), while the energy and, for
    periodic systems, the lattice vectors of each step come from the standard output.

    Parameters
    ----------
    directory
        Directory containing the files.
    final_atoms
        The final Atoms object, used for the periodicity and a fixed unit cell.
    xyz_filename
        Name of the .xyz file, which may be compressed.
    log_filename
        Name of the standard output file, which may be compressed.

    Returns
    -------
    list[Atoms] | None
        The frames, or None if the files are missing or do not agree.
    """
    frames = read_trajectory(directory, xyz_filename, "xyz")
    log_path = Path(zpath(str(Path(directory, log_filename))))
    if not frames or not log_path.exists():
        return None

    with zopen(log_path, "rt", encoding="utf-8") as f:
        steps = re.split(r"^\*+\s+Geometry step:\s+\d+", f.read(), flags=re.MULTILINE)
    steps = steps[1:]
    if len(steps) != len(frames):
        LOGGER.warning(f"{xyz_filename} and {log_filename} have different steps")
        return None

    for atoms, step in zip(frames, steps, strict=True):
        atoms.pbc = final_atoms.pbc
        atoms.cell = final_atoms.cell
        if lattice := re.search(r"Lattice vectors \(.*\)\n((?:.+\n){3})", step):
            atoms.cell = np.array(
                [line.split()[:3] for line in lattice[1].splitlines()], dtype=float
            )
        if energy := re.search(r"^Total Energy:.*?(-?\d+\.\d+) eV", step, re.MULTILINE):
            atoms.calc = SinglePointCalculator(atoms, energy=float(energy[1]))

    return frames
