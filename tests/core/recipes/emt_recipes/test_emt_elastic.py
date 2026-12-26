from __future__ import annotations

import pytest
from ase.build import bulk

from quacc.recipes.emt.elastic import elastic_tensor_flow


def test_elastic_jobs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    atoms = bulk("Cu")

    outputs = elastic_tensor_flow(atoms, run_static=False)
    assert outputs["undeformed_result"]["atoms"].get_volume() != pytest.approx(
        atoms.get_volume()
    )
    assert outputs["deformed_results"]["relax"][0][
        "atoms"
    ].get_volume() != pytest.approx(atoms.get_volume())
    assert outputs["elasticity_doc"].bulk_modulus.voigt == pytest.approx(134.579)
    for output in outputs["deformed_results"]["relax"]:
        assert output["parameters"]["asap_cutoff"] is False
        assert output["name"] == "EMT Relax"
        assert output["structure_metadata"]["nelements"] == 1
        assert output["structure_metadata"]["nsites"] == 1
    assert len(outputs["deformed_results"]["relax"]) == 24

    outputs = elastic_tensor_flow(
        atoms, run_static=True, job_params={"static_job": {"asap_cutoff": True}}
    )
    assert outputs["undeformed_result"]["atoms"].get_volume() != pytest.approx(
        atoms.get_volume()
    )
    assert outputs["deformed_results"]["static"][0][
        "atoms"
    ].get_volume() != pytest.approx(atoms.get_volume())
    for output in outputs["deformed_results"]["static"]:
        assert output["parameters"]["asap_cutoff"] is True
        assert output["structure_metadata"]["nelements"] == 1
        assert output["structure_metadata"]["nsites"] == 1
    assert len(outputs["deformed_results"]["static"]) == 24


def test_elastic_tensor_uses_deformed_statics(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    atoms = bulk("Cu")

    default = elastic_tensor_flow(atoms, run_static=True)
    asap = elastic_tensor_flow(
        atoms, run_static=True, job_params={"static_job": {"asap_cutoff": True}}
    )

    # The relaxations are identical, so only the statics can change the tensor
    assert asap["elasticity_doc"].bulk_modulus.voigt != pytest.approx(
        default["elasticity_doc"].bulk_modulus.voigt
    )
