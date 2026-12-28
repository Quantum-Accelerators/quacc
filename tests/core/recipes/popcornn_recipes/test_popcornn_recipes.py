from __future__ import annotations

import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("popcornn")

from importlib.util import find_spec
from pathlib import Path

import numpy as np
from ase.build import molecule
from monty.json import MontyDecoder, jsanitize

from quacc import JobFailure
from quacc.recipes.popcornn.core import popcornn_job

has_hf_token = False
if find_spec("fairchem"):
    from huggingface_hub.utils._auth import get_token

    has_hf_token = bool(get_token())


@pytest.fixture
def images():
    # HCN -> HNC: the H moves from the C end to the N end of the molecule
    reactant = molecule("HCN")  # C, N, H along z
    product = reactant.copy()
    product.positions[2] = product.positions[1] + [0.0, 0.0, 1.0]
    return [reactant, product]


@pytest.fixture
def stages():
    integrator_params = {"rtol": 1e-2, "max_batch": 100}
    geodesic = {
        "potential_params": {"name": "repel"},
        "integrator_params": {"path_integrand_names": "geodesic"} | integrator_params,
        "optimizer_params": {"optimizer": {"name": "adam", "lr": 0.01}},
        "num_optimizer_iterations": 3,
        "track_ts": False,
    }
    pvre = {
        "potential_params": {"name": "repel"},
        "integrator_params": {"path_integrand_names": "pvre"} | integrator_params,
        # A threshold this loose converges at the first iteration
        "optimizer_params": {
            "optimizer": {"name": "adam", "lr": 0.01},
            "threshold": 1e3,
        },
        "num_optimizer_iterations": 3,
    }
    return [geodesic, pvre]


@pytest.fixture
def default_float64():
    previous_dtype = torch.get_default_dtype()
    torch.set_default_dtype(torch.float64)
    yield
    torch.set_default_dtype(previous_dtype)


def test_popcornn_job(tmp_path, monkeypatch, images, stages, default_float64):
    monkeypatch.chdir(tmp_path)

    input_positions = [image.get_positions() for image in images]
    output = popcornn_job(
        images,
        stages,
        popcornn_kwargs={"num_record_points": 5, "device": "cpu", "quiet": True},
        additional_fields={"test": "hi"},
    )

    # The float64 default would break Popcornn's float32 tensors, so the job pins
    # the default to float32 while it runs and restores it afterwards
    assert torch.get_default_dtype() == torch.float64

    assert output["name"] == "Popcornn"
    assert output["test"] == "hi"
    assert output["converged"] is True
    assert output["stages_converged"] == [False, True]
    assert output["parameters"] == {"name": "repel"}
    assert output["parameters_popcornn"] == {
        "path_params": {"name": "mlp"},
        "num_record_points": 5,
        "device": "cpu",
        "quiet": True,
    }
    assert output["stages"] == stages
    assert output["molecule_metadata"]["natoms"] == 3
    assert output["input_atoms"]["atoms"] == images[0]
    assert Path(output["dir_name"]).is_dir()

    # The inputs are stored as given and are not modified
    assert output["initial_images"] == images
    assert all(image.calc is None for image in output["initial_images"])
    for image, positions in zip(images, input_positions, strict=True):
        np.testing.assert_array_equal(image.get_positions(), positions)

    # The final path runs from the reactant to the product, with results per frame
    trajectory = output["trajectory"]
    assert len(trajectory) == len(output["trajectory_results"]) == 5
    np.testing.assert_allclose(trajectory[0].positions, images[0].positions, atol=1e-5)
    np.testing.assert_allclose(trajectory[-1].positions, images[1].positions, atol=1e-5)
    for frame, results in zip(trajectory, output["trajectory_results"], strict=True):
        assert frame.calc.results == results
        assert isinstance(results["energy"], float)
        assert isinstance(results["forces"], np.ndarray)
        assert results["forces"].shape == (3, 3)

    # The transition state is a peak strictly between the reactant and the product
    ts_atoms = output["atoms"]
    assert ts_atoms.calc is None
    assert not ts_atoms.has("momenta")
    assert "spin" not in ts_atoms.info
    assert output["results"]["energy"] > output["trajectory_results"][0]["energy"]
    assert output["results"]["energy"] > output["trajectory_results"][-1]["energy"]
    assert isinstance(output["results"]["energy"], float)
    assert output["results"]["forces"].shape == (3, 3)
    assert not np.allclose(ts_atoms.positions, images[0].positions)
    assert not np.allclose(ts_atoms.positions, images[1].positions)

    # No log was requested, so nothing is written to the working directory
    assert not any(tmp_path.iterdir())

    # The document can be serialized and decoded
    MontyDecoder().process_decoded(jsanitize(output, strict=True, enum_values=True))


def test_popcornn_job_logs(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    output = popcornn_job(
        images,
        stages,
        popcornn_kwargs={
            "num_record_points": 3,
            "device": "cpu",
            "quiet": True,
            "log_file": "popcornn.log",
            "log_path": "metrics",
        },
    )

    # The logs are moved to the results directory, not the working directory
    results_dir = Path(output["dir_name"])
    assert (results_dir / "popcornn.log.gz").is_file()
    assert (results_dir / "metrics" / "stage_0_metrics.jsonl.gz").is_file()
    assert (results_dir / "metrics" / "stage_1_metrics.jsonl.gz").is_file()
    assert not any(tmp_path.iterdir())
    assert output["parameters_popcornn"]["log_file"] == "popcornn.log"
    assert output["parameters_popcornn"]["log_path"] == "metrics"


def test_popcornn_job_last_stage_not_converged(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    # converged follows the last stage, even when an earlier stage converged
    stages[0]["optimizer_params"]["threshold"] = 1e3
    del stages[1]["optimizer_params"]["threshold"]
    output = popcornn_job(
        images,
        stages,
        popcornn_kwargs={"num_record_points": 3, "device": "cpu", "quiet": True},
    )
    assert output["converged"] is False
    assert output["stages_converged"] == [True, False]


def test_popcornn_job_absolute_logs(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    log_dir = tmp_path / "logs"
    output = popcornn_job(
        images,
        stages,
        popcornn_kwargs={
            "num_record_points": 3,
            "device": "cpu",
            "quiet": True,
            "log_file": str(log_dir / "popcornn.log"),
            "log_path": log_dir / "metrics",
        },
    )

    # Absolute log names are written where they point and are not moved
    assert (log_dir / "popcornn.log").is_file()
    assert (log_dir / "metrics" / "stage_1_metrics.jsonl").is_file()
    assert not any(Path(output["dir_name"]).iterdir())


def test_popcornn_job_max_batch(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    from popcornn.potentials.repel import RepelPotential

    batch_sizes = []
    forward = RepelPotential.forward

    def recording_forward(self, positions):
        batch_sizes.append(positions.shape[0])
        return forward(self, positions)

    monkeypatch.setattr(RepelPotential, "forward", recording_forward)
    for stage in stages:
        stage["integrator_params"]["max_batch"] = 20

    # The final path has more points than max_batch, so it is evaluated in batches
    output = popcornn_job(
        images,
        stages,
        popcornn_kwargs={"num_record_points": 51, "device": "cpu", "quiet": True},
    )
    assert len(output["trajectory"]) == 51
    assert max(batch_sizes) <= 20
    np.testing.assert_allclose(
        output["trajectory"][-1].positions, images[1].positions, atol=1e-5
    )


def test_popcornn_job_intermediate_image(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    # Seed the path through a guess with the H bridging the C and N atoms
    guess = images[0].copy()
    guess.positions[2] = [1.2, 0.0, 0.0]
    output = popcornn_job(
        [images[0], guess, images[1]],
        stages,
        popcornn_kwargs={"num_record_points": 3, "device": "cpu", "quiet": True},
    )
    assert len(output["initial_images"]) == 3
    assert len(output["trajectory"]) == 3

    # The t = 0.5 frame stays near the guess (about 0.25 Å away after these few
    # iterations) instead of near the straight line (about 1.4 Å away)
    np.testing.assert_allclose(
        output["trajectory"][1].positions, guess.positions, atol=0.5
    )


def test_popcornn_job_charge_spin(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    for image in images:
        image.info = {"charge": 0, "spin": 1}
    output = popcornn_job(
        images,
        stages,
        popcornn_kwargs={"num_record_points": 3, "device": "cpu", "quiet": True},
    )
    assert output["atoms"].info["charge"] == 0
    assert output["atoms"].info["spin"] == 1
    assert all(frame.info["spin"] == 1 for frame in output["trajectory"])


def test_popcornn_job_rng_state(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    # Popcornn reseeds torch's RNG with its seed, which must not leak to the caller
    torch.manual_seed(1234)
    rng_state = torch.random.get_rng_state()
    popcornn_job(
        images,
        stages,
        popcornn_kwargs={"num_record_points": 3, "device": "cpu", "quiet": True},
    )
    assert torch.equal(torch.random.get_rng_state(), rng_state)


def test_popcornn_job_failure(tmp_path, monkeypatch, images, stages, default_float64):
    monkeypatch.chdir(tmp_path)

    torch.manual_seed(1234)
    rng_state = torch.random.get_rng_state()
    stages[-1]["potential_params"] = {"name": "not_a_potential"}
    with pytest.raises(JobFailure, match="Calculation failed") as exc_info:
        popcornn_job(images, stages, popcornn_kwargs={"device": "cpu", "quiet": True})
    assert isinstance(exc_info.value.parent_error, ValueError)
    assert Path(exc_info.value.directory).name.startswith("failed-")
    assert torch.get_default_dtype() == torch.float64
    assert torch.equal(torch.random.get_rng_state(), rng_state)


def test_popcornn_job_no_ts(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    # A last stage with track_ts off clears the transition state
    stages[-1]["track_ts"] = False
    with pytest.raises(JobFailure) as exc_info:
        popcornn_job(images, stages, popcornn_kwargs={"device": "cpu", "quiet": True})
    assert isinstance(exc_info.value.parent_error, ValueError)
    assert "No transition state" in str(exc_info.value.parent_error)


def test_popcornn_job_errors(images, stages):
    with pytest.raises(ValueError, match="at least two images"):
        popcornn_job(images[:1], stages)
    with pytest.raises(ValueError, match="at least one optimization stage"):
        popcornn_job(images, [])
    with pytest.raises(ValueError, match="'float32' or 'float64'"):
        popcornn_job(images, stages, popcornn_kwargs={"dtype": "float16"})


@pytest.mark.skipif(not has_hf_token, reason="UMA needs a Hugging Face token")
def test_popcornn_job_uma(tmp_path, monkeypatch, images, stages):
    monkeypatch.chdir(tmp_path)

    for image in images:
        image.info = {"charge": 0, "spin": 1}
    stages[-1]["potential_params"] = {
        "name": "uma",
        "model_name": "uma-s-1p1",
        "task_name": "omol",
    }
    output = popcornn_job(
        images,
        stages,
        popcornn_kwargs={"num_record_points": 3, "device": "cpu", "quiet": True},
    )
    assert output["parameters"]["name"] == "uma"
    assert output["results"]["energy"] > output["trajectory_results"][0]["energy"]
    assert output["results"]["energy"] > output["trajectory_results"][-1]["energy"]
