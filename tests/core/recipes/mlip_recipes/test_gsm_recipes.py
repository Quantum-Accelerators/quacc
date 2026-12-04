from __future__ import annotations

import pytest

pytest.importorskip("pyGSM")
pytest.importorskip("matcalc")
pytest.importorskip("matgl")

from pathlib import Path

import numpy as np
from ase.atoms import Atoms
from pyGSM.growing_string_methods import DE_GSM

from quacc import JobFailure
from quacc.recipes.mlip._base import pick_calculator
from quacc.recipes.mlip.gsm import gsm_job

CALC_KWARGS = {"name": "TensorNet-PES-MatPES-PBE-2025.2"}


@pytest.fixture
def reactant():
    # Formaldehyde, relaxed with TensorNet-PES-MatPES-PBE-2025.2
    return Atoms(
        "COH2",
        positions=[
            [0.0, 0.0, 0.0118],
            [0.0, 0.0, 1.2252],
            [0.0, 0.9345, -0.5935],
            [0.0, -0.9345, -0.5935],
        ],
    )


@pytest.fixture
def product():
    # trans-Hydroxycarbene, relaxed with TensorNet-PES-MatPES-PBE-2025.2
    return Atoms(
        "COH2",
        positions=[
            [0.0, -0.0877, -0.0719],
            [0.0, 0.0346, 1.2323],
            [0.0, 0.9984, -0.4032],
            [0.0, -0.8653, 1.6328],
        ],
    )


@pytest.fixture
def evaluated_infos(monkeypatch):
    """Record the info of every structure that the calculator evaluates."""
    calc = pick_calculator("matcalc", **CALC_KWARGS)
    calculate = calc.calculate
    infos = []

    def recording_calculate(atoms=None, *args, **kwargs):
        infos.append(dict(atoms.info))
        return calculate(atoms, *args, **kwargs)

    monkeypatch.setattr(calc, "calculate", recording_calculate)
    return infos


def test_gsm_job(tmp_path, monkeypatch, reactant, product, evaluated_infos):
    monkeypatch.chdir(tmp_path)

    output = gsm_job(
        reactant,
        product,
        "matcalc",
        gsm_params={"num_nodes": 7},
        additional_fields={"tag": "h2co"},
        **CALC_KWARGS,
    )

    assert output["name"] == "matcalc GSM"
    assert output["tag"] == "h2co"
    assert output["parameters"]["version"]
    assert output["parameters_gsm"]["num_nodes"] == 7
    assert output["parameters_gsm"]["optimizer_method"] == "eigenvector_follow"
    assert output["converged"] is True
    assert output["end_early"] is False
    assert output["input_atoms"]["atoms"] == reactant

    # The endpoints are fixed and every node has its own results
    trajectory = output["trajectory"]
    assert len(trajectory) >= 7
    assert len(output["trajectory_results"]) == len(trajectory)
    np.testing.assert_allclose(trajectory[0].positions, reactant.positions)
    np.testing.assert_allclose(trajectory[-1].positions, product.positions)
    energies = [frame.get_potential_energy() for frame in trajectory]
    assert energies == [results["energy"] for results in output["trajectory_results"]]
    assert len(set(energies)) == len(energies)

    # The transition state is the highest-energy node, which is an interior node
    ts_index = int(np.argmax(energies))
    assert 0 < ts_index < len(trajectory) - 1
    np.testing.assert_allclose(
        output["atoms"].positions, trajectory[ts_index].positions
    )
    assert output["results"]["energy"] == pytest.approx(energies[ts_index])
    assert np.shape(output["results"]["forces"]) == (4, 3)

    # No charge or spin is invented when the reactant has none
    assert evaluated_infos
    assert all(info == {} for info in evaluated_infos)
    assert all(frame.info == {} for frame in trajectory)
    assert "charge" not in output["atoms"].info
    assert "spin" not in output["atoms"].info

    # pyGSM wrote its files to the job directory, not the working directory
    assert not any(tmp_path.iterdir())
    assert list(Path(output["dir_name"]).glob("opt_converged_000.xyz*"))
    assert (Path(output["dir_name"]) / "scratch").is_dir()


def test_gsm_job_lbfgs_info(tmp_path, monkeypatch, reactant, product, evaluated_infos):
    monkeypatch.chdir(tmp_path)

    reactant.info = {"charge": 1, "spin": 2, "_id": "abc", "_old_ids": ["xyz"]}
    output = gsm_job(
        reactant,
        product,
        "matcalc",
        gsm_params={
            "num_nodes": 5,
            "optimizer_method": "lbfgs",
            "only_climb": True,
            "max_gsm_iterations": 5,
        },
        **CALC_KWARGS,
    )

    assert output["parameters_gsm"]["optimizer_method"] == "lbfgs"
    assert output["parameters_gsm"]["only_climb"] is True
    assert isinstance(output["converged"], bool)
    assert output["end_early"] is False
    assert len(output["trajectory"]) >= 5

    # The reactant's info reaches the calculator and every node, without its IDs
    assert evaluated_infos
    assert all(info == {"charge": 1, "spin": 2} for info in evaluated_infos)
    assert all(frame.info == {"charge": 1, "spin": 2} for frame in output["trajectory"])
    assert output["atoms"].info["charge"] == 1
    assert output["atoms"].info["spin"] == 2
    assert output["atoms"].info["_id"] != "abc"
    assert "_old_ids" not in output["atoms"].info
    assert not any(tmp_path.iterdir())


def test_gsm_job_failure(tmp_path, monkeypatch, reactant, product):
    monkeypatch.chdir(tmp_path)

    def raise_error(*args, **kwargs):
        raise RuntimeError("GSM failed")

    monkeypatch.setattr(DE_GSM, "go_gsm", raise_error)

    with pytest.raises(JobFailure, match="Calculation failed") as err:
        gsm_job(reactant, product, "matcalc", **CALC_KWARGS)
    assert isinstance(err.value.parent_error, RuntimeError)
    assert Path(err.value.directory).is_dir()
    assert Path.cwd() == tmp_path.resolve()
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize(
    ("gsm_params", "match"),
    [
        ({"optimizer_method": "bfgs"}, "Unsupported optimizer_method 'bfgs'"),
        ({"coordinate_type": "cartesian"}, "Unsupported coordinate_type 'cartesian'"),
        ({"line_search": "wolfe"}, "Unsupported line_search 'wolfe'"),
        ({"optimizer_method": "lbfgs"}, "requires only_climb=True"),
        ({"nodes": 9}, r"Unknown gsm_params: \['nodes'\]"),
    ],
)
def test_gsm_job_bad_params(reactant, product, gsm_params, match):
    with pytest.raises(ValueError, match=match):
        gsm_job(reactant, product, "matcalc", gsm_params=gsm_params, **CALC_KWARGS)


def test_gsm_job_mismatched_atoms(reactant):
    with pytest.raises(ValueError, match="same atoms in the same order"):
        gsm_job(reactant, reactant[[1, 0, 2, 3]], "matcalc", **CALC_KWARGS)
