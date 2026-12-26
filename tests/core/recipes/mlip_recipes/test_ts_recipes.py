from __future__ import annotations

from dataclasses import asdict
from importlib.util import find_spec
from unittest.mock import patch

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms, FixCartesian
from ase.optimize import FIRE
from ase.vibrations.data import VibrationsData

from quacc import JobFailure
from quacc.recipes.mlip import ts
from quacc.recipes.mlip._base import pick_calculator
from quacc.recipes.mlip.ts import (
    _get_hessian_function,
    _get_transition_mode,
    irc_job,
    quasi_irc_job,
    ts_job,
)

has_sella = bool(find_spec("sella"))
has_matcalc = bool(find_spec("matcalc") and find_spec("matgl"))
has_fairchem = bool(find_spec("fairchem"))
has_hf_token = False
if has_fairchem:
    from huggingface_hub.utils._auth import get_token

    has_hf_token = bool(get_token())

needs_sella = pytest.mark.skipif(not has_sella, reason="Sella is not installed")
needs_matcalc = pytest.mark.skipif(not has_matcalc, reason="matcalc is not installed")
needs_uma = pytest.mark.skipif(
    not has_hf_token, reason="fairchem and a Hugging Face token are required"
)

MATCALC_NAME = "TensorNet-PES-MatPES-PBE-2025.2"
UMA_KWARGS = {"name_or_path": "uma-s-1p1", "task_name": "omol"}


def make_nh3(height: float = 0.05) -> Atoms:
    """NH3 with its N atom `height` Å above the plane of the H atoms."""
    angles = np.radians([0, 120, 240])
    positions = [[0, 0, height]] + [[np.cos(a), np.sin(a), 0] for a in angles]
    atoms = Atoms("NH3", positions=positions)
    atoms.info = {"charge": 0, "spin": 1}
    return atoms


def get_height(atoms: Atoms) -> float:
    """Height of the N atom above the plane of the H atoms in NH3."""
    return atoms.positions[0, 2] - atoms.positions[1:, 2].mean()


def make_fake_hessian(n_atoms: int) -> np.ndarray:
    """A float32 (3N, 3N) matrix that is not symmetric."""
    return np.triu(np.arange(9 * n_atoms**2).reshape(3 * n_atoms, -1)).astype(
        np.float32
    )


class FakeHessianCalculator(Calculator):
    """Calculator that returns `make_fake_hessian` in ASE's (N, 3, N, 3) shape."""

    implemented_properties = ["hessian"]  # noqa: RUF012

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        n_atoms = len(self.atoms)
        self.results["hessian"] = make_fake_hessian(n_atoms).reshape(
            n_atoms, 3, n_atoms, 3
        )


class FakeFAIRChemCalculator:
    """Stand-in for the FAIRChem calculator that `pick_calculator` returns."""

    def __init__(self, task_name: str) -> None:
        self.task_name = task_name


@pytest.fixture
def clear_hessian_calculators():
    """Empty the cache of FAIRChem Hessian calculators before and after a test."""
    ts._get_fairchem_hessian_calculator.__wrapped__.cache_clear()
    yield
    ts._get_fairchem_hessian_calculator.__wrapped__.cache_clear()


@pytest.fixture(scope="module")
def hessian_calc():
    """TensorNet calculator that also returns its analytical Hessian."""
    if not has_matcalc:
        pytest.skip("matcalc is not installed")
    import matgl
    from matgl.ext.ase import PESCalculator

    potential = matgl.load_model(MATCALC_NAME)
    potential.calc_hessian = True
    return PESCalculator(potential, stress_unit="eV/A3")


@pytest.fixture(scope="module")
def matcalc_ts(hessian_calc):
    """TensorNet transition state of the NH3 inversion."""
    if not has_sella:
        pytest.skip("Sella is not installed")
    return ts_job(make_nh3(), "matcalc", use_custom_hessian=True, name=hessian_calc)


@pytest.fixture(scope="module")
def uma_ts():
    """UMA transition state of the NH3 inversion."""
    if not (has_sella and has_hf_token):
        pytest.skip("Sella, fairchem, and a Hugging Face token are required")
    # A tight fmax keeps the translation and rotation eigenvalues of the
    # Hessian, which scale with the residual forces, well above -1e-2 eV/Å^2
    return ts_job(
        make_nh3(),
        "fairchem",
        use_custom_hessian=True,
        opt_params={"fmax": 1e-3},
        **UMA_KWARGS,
    )


def test_get_transition_mode(caplog):
    atoms = Atoms("H3", positions=[[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    direction = np.zeros(9)
    direction[[1, 4]] = [0.6, -0.8]

    hessian = np.eye(9) - 2 * np.outer(direction, direction)

    with caplog.at_level("WARNING"):
        mode = _get_transition_mode(VibrationsData.from_2d(atoms, hessian))
        assert mode.shape == (3, 3)
        assert mode.flatten() == pytest.approx(-direction)

        mode = _get_transition_mode(
            VibrationsData.from_2d(atoms, hessian[:6, :6], [0, 1])
        )
        assert mode.shape == (3, 3)
        assert mode.flatten() == pytest.approx(-direction)
    assert "may not be a transition state" not in caplog.text

    # A curvature that is not clearly negative gives a warning
    hessian = np.eye(9) - 1.005 * np.outer(direction, direction)
    with caplog.at_level("WARNING"):
        mode = _get_transition_mode(VibrationsData.from_2d(atoms, hessian))
    assert mode.flatten() == pytest.approx(-direction)
    assert "curvature of -0.005 eV/Å^2" in caplog.text
    assert "may not be a transition state" in caplog.text


def test_hessian_function_without_hessian():
    with pytest.raises(ValueError, match="cannot compute a Hessian"):
        _get_hessian_function("matcalc", EMT())(make_nh3())


def test_hessian_function_shape():
    atoms = make_nh3()
    hessian = _get_hessian_function("matcalc", FakeHessianCalculator())(atoms)
    fake_hessian = make_fake_hessian(4).astype(np.float64)
    assert hessian.dtype == np.float64
    assert hessian == pytest.approx(0.5 * (fake_hessian + fake_hessian.T))
    assert atoms.calc is None


@pytest.mark.skipif(not has_fairchem, reason="fairchem is not installed")
@pytest.mark.usefixtures("clear_hessian_calculators")
def test_fairchem_hessian_function():
    from fairchem.core.units.mlip_unit.api.inference import guess_inference_settings

    changed = {
        "predict_untrained_hessian",
        "hessian_vmap",
        "tf32",
        "compile",
        "nitro",
        "execution_mode",
    }

    def check_settings(settings, preset, task_name):
        assert settings.predict_untrained_hessian == {task_name}
        assert settings.hessian_vmap is False
        assert settings.tf32 is False
        assert settings.compile is False
        assert getattr(settings, "nitro", False) is False
        assert getattr(settings, "execution_mode", "general") == "general"
        kept = {k: v for k, v in asdict(settings).items() if k not in changed}
        assert kept == {k: v for k, v in asdict(preset).items() if k not in changed}
        assert preset.predict_untrained_hessian == set()

    expected_hessian = make_fake_hessian(4).astype(np.float64)
    expected_hessian = 0.5 * (expected_hessian + expected_hessian.T)
    with patch(
        "fairchem.core.FAIRChemCalculator.from_model_checkpoint",
        side_effect=lambda **_: FakeHessianCalculator(),
    ) as mock_load:
        hessian_function = _get_hessian_function(
            "fairchem", FakeFAIRChemCalculator("omol"), **UMA_KWARGS, device="cpu"
        )
        mock_load.assert_not_called()
        assert hessian_function(make_nh3()) == pytest.approx(expected_hessian)
        hessian_function(make_nh3(0.1))

        # The Hessian calculator is shared by later jobs in the same process
        _get_hessian_function(
            "fairchem", FakeFAIRChemCalculator("omol"), **UMA_KWARGS, device="cpu"
        )(make_nh3())
        mock_load.assert_called_once()

        # The task comes from the calculator and another preset is kept
        _get_hessian_function(
            "fairchem",
            FakeFAIRChemCalculator("omat"),
            name_or_path="uma-s-1p1",
            inference_settings="single_point_fp64",
            overrides={"backbone": {"layers": [1, 2]}},
        )(make_nh3())
        assert mock_load.call_count == 2

    kwargs = mock_load.call_args_list[0].kwargs
    check_settings(
        kwargs.pop("inference_settings"),
        guess_inference_settings("single_point"),
        "omol",
    )
    assert kwargs == UMA_KWARGS | {"device": "cpu"}

    kwargs = mock_load.call_args_list[1].kwargs
    check_settings(
        kwargs.pop("inference_settings"),
        guess_inference_settings("single_point_fp64"),
        "omat",
    )
    assert kwargs == {
        "name_or_path": "uma-s-1p1",
        "task_name": "omat",
        "overrides": {"backbone": {"layers": [1, 2]}},
    }


@needs_sella
def test_ts_job_bad_optimizer():
    with pytest.raises(ValueError, match="Only Sella should be used"):
        ts_job(make_nh3(), "matcalc", opt_params={"optimizer": FIRE}, name=EMT())


@needs_sella
def test_irc_job_bad_inputs():
    with pytest.raises(ValueError, match="Only Sella's IRC should be used"):
        irc_job(make_nh3(), "matcalc", opt_params={"optimizer": FIRE}, name=EMT())
    with pytest.raises(ValueError, match='direction must be "forward" or "reverse"'):
        irc_job(make_nh3(), "matcalc", direction="sideways", name=EMT())


def test_quasi_irc_job_bad_direction():
    with pytest.raises(ValueError, match='direction must be "forward" or "reverse"'):
        quasi_irc_job(make_nh3(), "matcalc", direction="sideways", name=EMT())


@needs_sella
@needs_matcalc
def test_ts_job(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    output = ts_job(make_nh3(), "matcalc", name=MATCALC_NAME)
    assert output["name"] == "matcalc TS"
    assert output["converged"]
    assert output["parameters_opt"]["optimizer"] == "Sella"
    assert output["parameters_opt"]["fmax"] == 0.01
    assert output["results"]["energy"] == pytest.approx(-19.1348, abs=1e-3)
    assert get_height(output["atoms"]) == pytest.approx(0, abs=1e-2)


@needs_sella
@needs_matcalc
def test_ts_job_custom_hessian(tmp_path, monkeypatch, hessian_calc):
    monkeypatch.chdir(tmp_path)

    n_hessians = 0
    get_hessian_function = ts._get_hessian_function

    def counting_get_hessian_function(*args, **kwargs):
        hessian_function = get_hessian_function(*args, **kwargs)

        def counting_hessian_function(atoms):
            nonlocal n_hessians
            n_hessians += 1
            return hessian_function(atoms)

        return counting_hessian_function

    monkeypatch.setattr(ts, "_get_hessian_function", counting_get_hessian_function)

    # A tight fmax keeps the translation and rotation eigenvalues of the
    # Hessian, which scale with the residual forces, well above -1e-2 eV/Å^2
    output = ts_job(
        make_nh3(),
        "matcalc",
        use_custom_hessian=True,
        opt_params={"fmax": 1e-3},
        name=hessian_calc,
    )
    n_steps = len(output["trajectory"]) - 1
    assert output["converged"]
    assert n_steps <= 5
    assert n_hessians == n_steps  # one at the start and one per step but the first
    assert output["results"]["energy"] == pytest.approx(-19.1348, abs=1e-3)

    hessian = get_hessian_function("matcalc", hessian_calc)(output["atoms"])
    assert np.sum(np.linalg.eigvalsh(hessian) < -1e-2) == 1


@needs_sella
@needs_matcalc
def test_ts_job_custom_hessian_unavailable(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    with pytest.raises(JobFailure) as err:
        ts_job(make_nh3(), "matcalc", use_custom_hessian=True, name=MATCALC_NAME)
    with pytest.raises(ValueError, match="matcalc calculator cannot compute a Hessian"):
        raise err.value.parent_error


@needs_sella
@needs_matcalc
def test_irc_job(tmp_path, monkeypatch, matcalc_ts, hessian_calc):
    monkeypatch.chdir(tmp_path)

    ts_atoms = matcalc_ts["atoms"]
    ts_energy = matcalc_ts["results"]["energy"]
    outputs = {
        direction: irc_job(
            ts_atoms,
            "matcalc",
            direction=direction,
            use_custom_hessian=True,
            name=hessian_calc,
        )
        for direction in ("forward", "reverse")
    }

    # The two directions reach the two mirror-image minima
    forward, reverse = outputs["forward"], outputs["reverse"]
    assert forward["name"] == "matcalc IRC: forward"
    assert reverse["name"] == "matcalc IRC: reverse"
    assert forward["parameters_opt"]["optimizer"] == "IRC"
    for output in outputs.values():
        assert output["converged"]
        assert output["results"]["energy"] == pytest.approx(
            ts_energy - 0.0606, abs=2e-3
        )
        assert abs(get_height(output["atoms"])) == pytest.approx(0.3305, abs=1e-2)
    assert get_height(forward["atoms"]) == pytest.approx(
        -get_height(reverse["atoms"]), abs=1e-4
    )


@needs_sella
@needs_matcalc
def test_irc_job_default(tmp_path, monkeypatch, matcalc_ts):
    monkeypatch.chdir(tmp_path)

    output = irc_job(
        matcalc_ts["atoms"], "matcalc", opt_params={"max_steps": 500}, name=MATCALC_NAME
    )
    assert output["converged"]
    assert output["parameters_opt"]["max_steps"] == 500
    assert abs(get_height(output["atoms"])) == pytest.approx(0.3305, abs=1e-2)


@needs_matcalc
def test_quasi_irc_job(tmp_path, monkeypatch, matcalc_ts):
    monkeypatch.chdir(tmp_path)

    ts_atoms = matcalc_ts["atoms"]
    forward = quasi_irc_job(ts_atoms, "matcalc", name=MATCALC_NAME)
    reverse = quasi_irc_job(
        ts_atoms,
        "matcalc",
        direction="reverse",
        perturb_magnitude=0.5,
        relax_job_kwargs={
            "opt_params": {"fmax": 0.005},
            "additional_fields": {"note": "relax"},
        },
        additional_fields={"tag": "test"},
        name=MATCALC_NAME,
    )

    assert forward["name"] == "matcalc Quasi-IRC"
    assert forward["perturbation"]["direction"] == "forward"
    assert forward["perturbation"]["perturb_magnitude"] == 0.6
    assert reverse["perturbation"]["direction"] == "reverse"
    assert reverse["perturbation"]["perturb_magnitude"] == 0.5
    assert reverse["parameters_opt"]["fmax"] == 0.005
    assert reverse["tag"] == "test"
    assert reverse["note"] == "relax"

    # The mode is normalized with its largest component, the z of an H atom, positive
    mode = forward["perturbation"]["mode"]
    assert np.linalg.norm(mode) == pytest.approx(1)
    assert mode[1:, 2] == pytest.approx(np.full(3, 0.572), abs=1e-2)
    assert mode == pytest.approx(reverse["perturbation"]["mode"])

    # The displacements are opposite, so the H atoms go up in "forward"
    displacements = {
        output["perturbation"]["direction"]: output["input_atoms"]["atoms"].positions
        - ts_atoms.positions
        for output in (forward, reverse)
    }
    assert displacements["forward"] == pytest.approx(0.6 * mode)
    assert displacements["reverse"] == pytest.approx(-0.5 * mode)

    for output in (forward, reverse):
        assert output["converged"]
        assert output["results"]["energy"] == pytest.approx(
            matcalc_ts["results"]["energy"] - 0.0606, abs=2e-3
        )
    assert get_height(forward["atoms"]) == pytest.approx(-0.3305, abs=1e-2)
    assert get_height(reverse["atoms"]) == pytest.approx(0.3305, abs=1e-2)


@needs_matcalc
def test_quasi_irc_job_custom_hessian(tmp_path, monkeypatch, matcalc_ts, hessian_calc):
    monkeypatch.chdir(tmp_path)

    ts_atoms = matcalc_ts["atoms"]
    analytical = quasi_irc_job(
        ts_atoms, "matcalc", use_custom_hessian=True, name=hessian_calc
    )
    finite_difference = quasi_irc_job(ts_atoms, "matcalc", name=MATCALC_NAME)
    assert analytical["perturbation"]["mode"] == pytest.approx(
        finite_difference["perturbation"]["mode"], abs=1e-2
    )
    assert get_height(analytical["atoms"]) == pytest.approx(-0.3305, abs=1e-2)

    # The fixed N atom is left out of the mode and stays in place
    ts_atoms = ts_atoms.copy()
    ts_atoms.set_constraint(FixAtoms([0]))
    analytical = quasi_irc_job(
        ts_atoms, "matcalc", use_custom_hessian=True, name=hessian_calc
    )
    finite_difference = quasi_irc_job(ts_atoms, "matcalc", name=MATCALC_NAME)
    mode = analytical["perturbation"]["mode"]
    assert mode == pytest.approx(finite_difference["perturbation"]["mode"], abs=1e-2)
    assert mode[0] == pytest.approx(np.zeros(3))
    assert np.linalg.norm(mode) == pytest.approx(1)
    for output in (analytical, finite_difference):
        assert output["atoms"].positions[0] == pytest.approx(ts_atoms.positions[0])
        assert get_height(output["atoms"]) < -0.25

    # An atom with a FixCartesian constraint in any direction is left out of
    # the mode by both Hessians
    ts_atoms = matcalc_ts["atoms"].copy()
    ts_atoms.set_constraint(FixCartesian(1, mask=(False, False, True)))
    analytical = quasi_irc_job(
        ts_atoms, "matcalc", use_custom_hessian=True, name=hessian_calc
    )
    finite_difference = quasi_irc_job(ts_atoms, "matcalc", name=MATCALC_NAME)
    mode = analytical["perturbation"]["mode"]
    assert mode == pytest.approx(finite_difference["perturbation"]["mode"], abs=1e-2)
    assert mode[1] == pytest.approx(np.zeros(3))
    assert np.abs(mode[[0, 2, 3]]).max() > 0.1
    for output in (analytical, finite_difference):
        assert output["atoms"].positions[1, 2] == pytest.approx(
            ts_atoms.positions[1, 2]
        )

    with pytest.raises(ValueError, match="matcalc calculator cannot compute a Hessian"):
        quasi_irc_job(ts_atoms, "matcalc", use_custom_hessian=True, name=MATCALC_NAME)


@needs_uma
def test_ts_job_uma(uma_ts):
    assert uma_ts["converged"]
    # With the exact Hessian this takes 3 steps on a CPU. On a GPU, UMA's
    # default inference settings leave about 1e-3 eV/Å of noise in the forces,
    # the size of fmax here, so it takes a few more. A wrong Hessian makes
    # Sella wander for hundreds of steps.
    assert len(uma_ts["trajectory"]) <= 20
    assert get_height(uma_ts["atoms"]) == pytest.approx(0, abs=1e-2)

    calc = pick_calculator("fairchem", **UMA_KWARGS)
    hessian = _get_hessian_function("fairchem", calc, **UMA_KWARGS)(uma_ts["atoms"])
    assert np.sum(np.linalg.eigvalsh(hessian) < -1e-2) == 1


@needs_uma
def test_irc_job_uma(tmp_path, monkeypatch, uma_ts):
    monkeypatch.chdir(tmp_path)

    heights = []
    for direction in ("forward", "reverse"):
        output = irc_job(
            uma_ts["atoms"],
            "fairchem",
            direction=direction,
            use_custom_hessian=True,
            **UMA_KWARGS,
        )
        assert output["results"]["energy"] < uma_ts["results"]["energy"] - 0.15
        heights.append(get_height(output["atoms"]))
    assert abs(heights[0]) == pytest.approx(0.3756, abs=1e-2)
    assert heights[0] == pytest.approx(-heights[1], abs=1e-3)


@needs_uma
def test_quasi_irc_job_uma(tmp_path, monkeypatch, uma_ts):
    monkeypatch.chdir(tmp_path)

    heights = []
    for direction in ("forward", "reverse"):
        output = quasi_irc_job(
            uma_ts["atoms"],
            "fairchem",
            direction=direction,
            use_custom_hessian=True,
            **UMA_KWARGS,
        )
        assert output["converged"]
        heights.append(get_height(output["atoms"]))
    assert heights[0] == pytest.approx(-0.3756, abs=1e-2)
    assert heights[1] == pytest.approx(0.3756, abs=1e-2)
