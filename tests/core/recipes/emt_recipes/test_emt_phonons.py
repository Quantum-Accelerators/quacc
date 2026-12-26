from __future__ import annotations

from pathlib import Path

import pytest

pytest.importorskip("phonopy")
pytest.importorskip("seekpath")

from ase.build import bulk, molecule

from quacc.recipes.common.phonons import phonon_subflow
from quacc.recipes.emt.phonons import phonon_flow


def test_phonon_flow(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    atoms = bulk("Cu")
    output = phonon_flow(atoms, min_lengths=5.0)
    assert output["results"]["thermal_properties"]["temperatures"].shape == (101,)
    assert output["results"]["thermal_properties"]["temperatures"][0] == 0
    assert output["results"]["thermal_properties"]["temperatures"][-1] == 1000
    assert output["results"]["force_constants"].shape == (8, 8, 3, 3)
    assert "mesh_properties" in output["results"]
    assert "eigenvectors" in output["results"]["mesh_properties"]
    assert "total_dos" in output["results"]
    results_dir = Path(output["dir_name"])
    assert Path(results_dir / "phonopy.yaml.gz").is_file()
    assert Path(results_dir, "phonopy_auto_band_structure.yaml.gz").is_file()

    atoms = bulk("Cu")
    output = phonon_flow(atoms, supercell_matrix=((2, 0, 0), (0, 2, 0), (0, 0, 2)))
    assert output["results"]["thermal_properties"]["temperatures"].shape == (101,)
    assert output["results"]["thermal_properties"]["temperatures"][0] == 0
    assert output["results"]["thermal_properties"]["temperatures"][-1] == 1000
    assert output["results"]["force_constants"].shape == (8, 8, 3, 3)
    assert "mesh_properties" in output["results"]
    assert "total_dos" in output["results"]


def test_phonon_flow_postprocess_kwargs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    output = phonon_flow(
        bulk("Cu"),
        min_lengths=5.0,
        postprocess_kwargs={
            "run_mesh": {"mesh": [4, 4, 4], "with_eigenvectors": False},
            "run_total_dos": {"freq_min": 0, "freq_max": 2, "freq_pitch": 0.5},
            "run_thermal_properties": {"temperatures": [0, 77, 300]},
        },
    )
    results = output["results"]
    assert results["mesh_properties"]["weights"].sum() == 64
    assert "eigenvectors" not in results["mesh_properties"]
    assert results["total_dos"]["frequency_points"] == pytest.approx(
        [0, 0.5, 1, 1.5, 2]
    )
    assert results["thermal_properties"]["temperatures"] == pytest.approx([0, 77, 300])


def test_phonon_flow_postprocess_defaults(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    options = {"run_mesh": {"mesh": [4, 4, 4]}, "run_thermal_properties": {"t_step": 5}}
    output = phonon_flow(
        bulk("Cu"), min_lengths=5.0, t_min=10, t_max=20, postprocess_kwargs=options
    )
    assert "eigenvectors" in output["results"]["mesh_properties"]
    assert output["results"]["thermal_properties"]["temperatures"] == pytest.approx(
        [10, 15, 20]
    )
    assert options == {
        "run_mesh": {"mesh": [4, 4, 4]},
        "run_thermal_properties": {"t_step": 5},
    }


@pytest.mark.parametrize(
    ("options", "error", "match"),
    [
        ([], TypeError, "postprocess_kwargs"),
        ({"run_dos": {}}, ValueError, "run_dos"),
        ({"run_mesh": [4, 4, 4]}, TypeError, "run_mesh"),
        ({"run_total_dos": {"frequency_pitch": 0.5}}, TypeError, "frequency_pitch"),
    ],
)
def test_invalid_postprocess_kwargs_before_forces(options, error, match):
    def force_job(atoms):
        pytest.fail("Invalid options should be caught before calculating forces")

    with pytest.raises(error, match=match):
        phonon_subflow(
            bulk("Cu"), force_job, min_lengths=5.0, postprocess_kwargs=options
        )


def test_phonon_flow_v2(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    atoms = bulk("Cu") * (2, 2, 2)
    output = phonon_flow(atoms, min_lengths=None, t_min=10, t_max=20, t_step=5)
    assert output["results"]["thermal_properties"]["temperatures"].shape == (3,)
    assert output["results"]["thermal_properties"]["temperatures"][0] == 10
    assert output["results"]["thermal_properties"]["temperatures"][-1] == 20
    assert output["results"]["force_constants"].shape == (8, 8, 3, 3)
    assert "mesh_properties" in output["results"]


def test_phonon_flow_v3(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].position += 0.2
    output = phonon_flow(atoms, min_lengths=5.0)
    assert output["results"]["thermal_properties"]["temperatures"].shape == (101,)
    assert output["results"]["thermal_properties"]["temperatures"][0] == 0
    assert output["results"]["thermal_properties"]["temperatures"][-1] == 1000
    assert output["results"]["force_constants"].shape == (8, 8, 3, 3)
    assert "mesh_properties" in output["results"]
    assert output["atoms"] == atoms


def test_phonon_flow_fixed(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    atoms = molecule("H2", vacuum=20.0)
    output = phonon_flow(atoms, min_lengths=5.0)

    atoms1 = molecule("H2", vacuum=20.0)
    atoms2 = molecule("H2", vacuum=20.0)

    atoms2.positions += [10, 10, 10]

    atoms = atoms1 + atoms2

    output_fixed = phonon_flow(atoms, fixed_atom_indices=[2, 3], min_lengths=1.0)
    # Should be very close but not exactly the same, also check the size is correct
    assert output["results"]["mesh_properties"]["frequencies"] == pytest.approx(
        output_fixed["results"]["mesh_properties"]["frequencies"], rel=0.0, abs=1e-5
    )

    assert len(output_fixed["displaced_atoms"]) == 2
    assert len(output_fixed["non_displaced_atoms"]) == 2

    output_fixed_wrong = phonon_flow(atoms, fixed_atom_indices=[0, 2], min_lengths=1.0)

    assert output_fixed_wrong["results"]["mesh_properties"][
        "frequencies"
    ] != pytest.approx(
        output_fixed["results"]["mesh_properties"]["frequencies"], rel=0.0, abs=1e-5
    )
