from __future__ import annotations

import pytest

torch = pytest.importorskip("torch")

from importlib.util import find_spec

import numpy as np
from ase.build import add_adsorbate, fcc100, molecule
from ase.constraints import FixAtoms
from ase.optimize import FIRE

from quacc.recipes.mlip._base import pick_calculator
from quacc.recipes.mlip.neb import neb_job
from quacc.runners.ase import Runner

libraries = []
if find_spec("matcalc") and find_spec("matgl"):
    libraries.append("matcalc")


if find_spec("fairchem"):
    from huggingface_hub.utils._auth import get_token

    if get_token():
        libraries.append("fairchem")


def _calc_kwargs(library):
    if library == "fairchem":
        # Note that for this to work, you need HF_TOKEN env variable set!
        return {"name_or_path": "uma-s-1p1", "task_name": "omat"}
    if library == "matcalc":
        return {"name": "TensorNet-PES-MatPES-PBE-2025.2"}
    return {}


@pytest.fixture
def adatom_hop():
    # A Cu adatom moving between diagonal hollow sites of Cu(100). The sites are
    # equivalent, so the band is symmetric about its middle image, and the
    # straight line between them runs over a top site.
    reactant = fcc100("Cu", size=(2, 2, 2), vacuum=5.0)
    add_adsorbate(reactant, "Cu", 1.8, "hollow")
    reactant.pbc = True
    reactant.set_constraint(FixAtoms(indices=[a.index for a in reactant if a.tag == 2]))
    # This also drops the adsorbate_info that add_adsorbate stores, whose NumPy
    # arrays the fairchem calculator cannot compare between calls
    reactant.info = {"charge": 0, "spin": 1}

    product = reactant.copy()
    product.positions[-1, :2] += reactant.cell[0, 0] / 2
    reactant.positions[-1, 2] += 0.1
    product.positions[-1, 2] += 0.1
    return reactant, product


@pytest.mark.parametrize("library", libraries)
@pytest.mark.parametrize("interpolation_method", ["linear", "idpp"])
def test_neb_job(tmp_path, monkeypatch, adatom_hop, library, interpolation_method):
    monkeypatch.chdir(tmp_path)
    reactant, product = adatom_hop
    n_images = 5

    output = neb_job(
        reactant,
        product,
        library,
        interpolation_method=interpolation_method,
        n_images=n_images,
        opt_params={"max_steps": 10},
        additional_fields={"foo": "bar"},
        **_calc_kwargs(library),
    )
    assert set(output) == {
        "relax_reactant",
        "relax_product",
        "initial_images",
        "neb_results",
    }

    # The endpoints are relaxed before the band is built from them
    for key, atoms in (("relax_reactant", reactant), ("relax_product", product)):
        relaxed = output[key]["atoms"]
        assert relaxed.positions[-1, 2] != pytest.approx(atoms.positions[-1, 2])
        assert np.linalg.norm(output[key]["results"]["forces"][-1]) < 0.01
    initial_images = output["initial_images"]
    assert len(initial_images) == n_images
    assert initial_images[0].positions == pytest.approx(
        output["relax_reactant"]["atoms"].positions
    )
    assert initial_images[-1].positions == pytest.approx(
        output["relax_product"]["atoms"].positions
    )

    # The interior images keep the reactant's info and constraints
    for image in initial_images[1:-1]:
        assert image.info["charge"] == 0
        assert image.info["spin"] == 1
        assert image.constraints[0].index.tolist() == [0, 1, 2, 3]

    # IDPP lifts the adatom over the top site instead of the straight line
    linear_midpoint = (initial_images[0].positions + initial_images[-1].positions) / 2
    if interpolation_method == "linear":
        assert initial_images[2].positions == pytest.approx(linear_midpoint)
    else:
        assert initial_images[2].positions[-1, 2] > linear_midpoint[-1, 2] + 0.1

    neb_results = output["neb_results"]
    assert neb_results["name"] == f"{library} NEB"
    assert neb_results["foo"] == "bar"
    assert neb_results["parameters_opt"]["max_steps"] == 10
    assert neb_results["parameters_opt"]["optimizer"] == "FIRE"
    assert len(neb_results["trajectory"]) == n_images
    assert neb_results["trajectory"][1].info["charge"] == 0

    # The endpoints stay fixed and the transition state is the middle image
    final_images = neb_results["trajectory"]
    assert final_images[0].positions == pytest.approx(initial_images[0].positions)
    assert final_images[-1].positions == pytest.approx(initial_images[-1].positions)
    energies = [result["energy"] for result in neb_results["trajectory_results"][1:-1]]
    assert np.argmax(energies) + 1 == 2
    assert neb_results["ts_atoms"].positions == pytest.approx(final_images[2].positions)
    assert neb_results["ts_atoms"].get_potential_energy() == pytest.approx(
        max(energies)
    )
    assert max(energies) > output["relax_reactant"]["results"]["energy"]


@pytest.mark.parametrize("library", libraries)
def test_neb_job_defaults(tmp_path, monkeypatch, adatom_hop, library):
    monkeypatch.chdir(tmp_path)
    reactant, product = adatom_hop
    run_neb = Runner.run_neb
    calls = []

    def spy_run_neb(self, **kwargs):
        calls.append((self, kwargs))
        return run_neb(self, **(kwargs | {"max_steps": 2}))

    monkeypatch.setattr(Runner, "run_neb", spy_run_neb)
    output = neb_job(reactant, product, library, **_calc_kwargs(library))

    runner, kwargs = calls[0]
    assert kwargs == {
        "neb_kwargs": {
            "climb": True,
            "method": "improvedtangent",
            "allow_shared_calculator": True,
        },
        "fmax": 0.05,
        "max_steps": 1000,
        "optimizer": FIRE,
    }
    assert len(output["initial_images"]) == 10
    assert len(output["neb_results"]["trajectory"]) == 10

    # All images use the one cached calculator
    calc = pick_calculator(library, **_calc_kwargs(library))
    assert len(runner.atoms) == 10
    assert all(image.calc is calc for image in runner.atoms)


@pytest.mark.parametrize("library", libraries)
def test_neb_job_kwargs(tmp_path, monkeypatch, library):
    monkeypatch.chdir(tmp_path)

    # A Cu adatom hopping one site in +x on Cu(100), with the product written
    # two sites in -x, i.e. across the periodic boundary of the 3x2 cell
    reactant = fcc100("Cu", size=(3, 2, 2), vacuum=5.0)
    add_adsorbate(reactant, "Cu", 1.8, "hollow")
    reactant.pbc = True
    reactant.set_constraint(FixAtoms(mask=reactant.get_tags() == 2))
    reactant.info = {}
    site_spacing = reactant.cell[0, 0] / 3
    product = reactant.copy()
    product.positions[-1, 0] -= 2 * site_spacing

    output = neb_job(
        reactant,
        product,
        library,
        n_images=3,
        relax_job_kwargs={"opt_params": {"fmax": 0.005}},
        interpolate_kwargs={"mic": True},
        opt_params={"max_steps": 1},
        **_calc_kwargs(library),
    )

    # The endpoints are relaxed with the given settings
    for key in ("relax_reactant", "relax_product"):
        assert output[key]["parameters_opt"]["fmax"] == 0.005
        assert np.linalg.norm(output[key]["results"]["forces"][-1]) < 0.005

    # With the minimum-image convention, the band takes the one-site hop in +x
    # instead of the two-site hop in -x
    reactant_image, middle_image, _ = output["initial_images"]
    shift = middle_image.positions[-1, 0] - reactant_image.positions[-1, 0]
    assert shift == pytest.approx(site_spacing / 2, abs=0.01)


@pytest.mark.parametrize("library", libraries)
def test_neb_job_removes_rotation_and_translation(tmp_path, monkeypatch, library):
    monkeypatch.chdir(tmp_path)

    # Ammonia inversion, with the product also rotated and shifted
    reactant = molecule("NH3")
    reactant.center(vacuum=5.0)
    product = reactant.copy()
    product.positions[:, 2] = 2 * product.positions[0, 2] - product.positions[:, 2]
    product.rotate(90, "x", center="COP")
    product.translate([1.0, 2.0, 0.5])

    output = neb_job(
        reactant,
        product,
        library,
        n_images=3,
        neb_kwargs={"remove_rotation_and_translation": True},
        opt_params={"max_steps": 1},
        **_calc_kwargs(library),
    )

    # The product is aligned onto the reactant before the band is interpolated
    reactant_image, _, product_image = output["initial_images"]
    relaxed_product = output["relax_product"]["atoms"]
    assert relaxed_product.positions.mean(axis=0) != pytest.approx(
        reactant_image.positions.mean(axis=0), abs=0.1
    )
    assert product_image.positions.mean(axis=0) == pytest.approx(
        reactant_image.positions.mean(axis=0)
    )
    assert product_image.get_all_distances() == pytest.approx(
        relaxed_product.get_all_distances()
    )


def test_neb_job_too_few_images(adatom_hop):
    reactant, product = adatom_hop

    with pytest.raises(ValueError, match="n_images must be at least 3"):
        neb_job(reactant, product, "matcalc", n_images=2)


def test_neb_job_neb_kwargs_in_opt_params(adatom_hop):
    reactant, product = adatom_hop

    with pytest.raises(ValueError, match="Pass the NEB settings as neb_kwargs"):
        neb_job(reactant, product, "matcalc", opt_params={"neb_kwargs": {"k": 1.0}})
