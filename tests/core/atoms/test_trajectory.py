from __future__ import annotations

from pathlib import Path

import numpy as np
from ase.build import molecule
from ase.units import Hartree

from quacc.atoms.trajectory import (
    read_dftb_trajectory,
    read_orca_trajectory,
    read_trajectory,
)

GAUSSIAN_DIR = Path(__file__).parents[1] / "recipes/gaussian_recipes/gaussian_run"


def test_read_trajectory(tmp_path):
    frames = read_trajectory(GAUSSIAN_DIR, "Gaussian.log", "gaussian-out")
    assert len(frames) == 6
    assert all("energy" in atoms.calc.results for atoms in frames)

    assert read_trajectory(tmp_path, "missing.log", "gaussian-out") is None

    (tmp_path / "bad.xyz").write_text("not an xyz file\n")
    assert read_trajectory(tmp_path, "bad.xyz", "xyz") is None


def test_read_orca_trajectory(tmp_path):
    (tmp_path / "orca_trj.xyz").write_text(
        "2\nCoordinates from ORCA-job orca E -1.100000000000\n"
        "H 0.0 0.0 0.0\nH 0.0 0.0 0.8\n"
        "2\nCoordinates from ORCA-job orca E -1.200000000000\n"
        "H 0.0 0.0 0.0\nH 0.0 0.0 0.74\n"
    )
    frames = read_orca_trajectory(tmp_path, "orca_trj.xyz")
    assert len(frames) == 2
    assert frames[-1].positions[1, 2] == 0.74
    assert np.isclose(frames[-1].calc.results["energy"], -1.2 * Hartree)
    assert read_orca_trajectory(tmp_path, "missing_trj.xyz") is None


def test_read_dftb_trajectory(tmp_path):
    atoms = molecule("H2")
    atoms.pbc = True
    atoms.cell = [5, 5, 5]
    xyz = "2\nGeometry Step: {}\nH 0.0 0.0 0.0 1.0\nH 0.0 0.0 0.8 1.0\n"
    (tmp_path / "geo_end.xyz").write_text(xyz.format(0) + xyz.format(1))
    step = (
        "***  Geometry step: {}\n\nLattice vectors (AA)\n"
        " {a} 0.0 0.0 : 1.0\n 0.0 {a} 0.0 : 1.0\n 0.0 0.0 {a} : 1.0\n\n"
        "Total Energy:        -1.0 H      {e} eV\n"
    )
    (tmp_path / "dftb.out").write_text(
        step.format(0, a=5.0, e=-27.0) + step.format(1, a=4.5, e=-28.0)
    )

    frames = read_dftb_trajectory(tmp_path, atoms, "geo_end.xyz", "dftb.out")
    assert [frame.cell[0, 0] for frame in frames] == [5.0, 4.5]
    assert [frame.calc.results["energy"] for frame in frames] == [-27.0, -28.0]
    assert all(frame.pbc.all() for frame in frames)

    (tmp_path / "dftb.out").write_text(step.format(0, a=5.0, e=-27.0))
    assert read_dftb_trajectory(tmp_path, atoms, "geo_end.xyz", "dftb.out") is None
