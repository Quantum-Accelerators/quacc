from __future__ import annotations

from importlib import util
from pathlib import Path

import numpy as np
import pytest
from ase.build import bulk, molecule
from monty.shutil import copy_r

from quacc import change_settings, get_settings
from quacc.recipes.vasp.core import (
    ase_relax_job,
    double_relax_flow,
    freq_job,
    non_scf_job,
    non_scf_opt_job,
    relax_job,
    static_job,
)
from quacc.recipes.vasp.matpes import (
    fastpes_static_job,
    matpes_static_flow,
    matpes_static_job,
)
from quacc.recipes.vasp.md import md_job
from quacc.recipes.vasp.mof_off import mof_off_static_flow, mof_off_static_job
from quacc.recipes.vasp.mp24 import (
    mp_metagga_relax_flow,
    mp_metagga_relax_job,
    mp_metagga_static_job,
    mp_prerelax_job,
)
from quacc.recipes.vasp.mp_aloe import mp_aloe_static_job
from quacc.recipes.vasp.mp_legacy import (
    mp_gga_relax_flow,
    mp_gga_relax_job,
    mp_gga_static_job,
    mp_relax_set_job,
)
from quacc.recipes.vasp.mp_legacy import (
    mp_metagga_relax_flow as legacy_mp_metagga_relax_flow,
)
from quacc.recipes.vasp.mp_legacy import (
    mp_metagga_relax_job as legacy_mp_metagga_relax_job,
)
from quacc.recipes.vasp.mp_legacy import (
    mp_metagga_static_job as legacy_mp_metagga_static_job,
)
from quacc.recipes.vasp.mp_legacy import mp_prerelax_job as legacy_mp_prerelax_job
from quacc.recipes.vasp.qmof import qmof_relax_job
from quacc.recipes.vasp.slabs import bulk_to_slabs_flow, slab_to_ads_flow
from quacc.recipes.vasp.slabs import relax_job as slab_relax_job
from quacc.recipes.vasp.slabs import static_job as slab_static_job
from quacc.recipes.vasp.umof import umof_static_job
from quacc.utils.kpts import convert_pmg_kpts

has_atomate2 = util.find_spec("atomate2") is not None
has_fairchem = util.find_spec("fairchem") is not None
has_fairchem_omat = (
    has_fairchem
    and util.find_spec("fairchem.data") is not None
    and util.find_spec("fairchem.data.omat") is not None
)
has_fairchem_oc = (
    has_fairchem
    and util.find_spec("fairchem.data") is not None
    and util.find_spec("fairchem.data.oc") is not None
)
FILE_DIR = Path(__file__).parent
MOCKED_DIR = FILE_DIR / "mocked_vasp_runs"


def test_mp_aloe_static_job(patch_metallic_taskdoc):
    atoms = bulk("Al")
    ref_parameters = {
        "algo": "normal",
        "ediff": 1e-5,
        "ediffg": -0.02,
        "encut": 680.0,
        "gga_compat": False,
        "ibrion": 2,
        "isif": 3,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.2,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": False,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lvtot": True,
        "lwave": False,
        "magmom": [0.6],
        "metagga": "r2scan",
        "nelm": 200,
        "nsw": 0,
        "prec": "accurate",
        "sigma": 0.05,
        "pp": "pbe",
        "pp_version": "64",
        "setups": {"Al": ""},
    }

    output = mp_aloe_static_job(atoms, ncore=None)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert isinstance(output["parameters"].pop("ncore"), int)
    assert output["parameters"] == ref_parameters

    output = mp_aloe_static_job(atoms, encut=700, kspacing=0.25, ncore=None, nsw=1)
    assert isinstance(output["parameters"].pop("ncore"), int)
    assert output["parameters"] == ref_parameters | {
        "ediffg": -0.02,
        "encut": 700,
        "ibrion": 2,
        "kspacing": 0.25,
        "nsw": 1,
    }


def test_mp_aloe_static_job_no_large_files(patch_metallic_taskdoc):
    output = mp_aloe_static_job(bulk("Al"), write_large_files=False, ncore=None)
    for key in ("laechg", "lcharg", "lelf", "lvtot", "lwave"):
        assert output["parameters"][key] is False


def test_static_job(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = static_job(atoms)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["parameters"]
    assert "symprec" not in output["parameters"]
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["lwave"] is True
    assert output["parameters"]["encut"] == 520
    assert output["parameters"]["efermi"] == "midgap"
    assert output["parameters"]["pp_version"] == "64"
    assert output["parameters"]["pp"] == "PBE"

    output = static_job(atoms, ncore=2, kpar=4)
    assert output["parameters"]["encut"] == 520
    assert output["parameters"]["ncore"] == 2
    assert output["parameters"]["kpar"] == 4

    output = static_job(atoms, preset="QMOFSet", ismear=0, sigma=0.01, nedos=None)
    assert output["parameters"]["encut"] == 520
    assert output["parameters"]["isym"] == 0
    assert output["parameters"]["symprec"] == 1e-8
    assert output["parameters"]["ismear"] == 0
    assert output["parameters"]["sigma"] == 0.01
    assert output["parameters"]["pp_version"] == "54"
    assert output["parameters"]["pp"] == "PBE"

    output = static_job(atoms, ivdw=11, lasph=False, prec=None, lwave=None, efermi=None)
    assert output["parameters"]["ivdw"] == 11
    assert output["parameters"]["lasph"] is False
    assert "prec" not in output["parameters"]
    assert "lwave" not in output["parameters"]
    assert "efermi" not in output["parameters"]


def test_relax_job(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = relax_job(atoms, relax_cell=True)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["parameters"]
    assert "symprec" not in output["parameters"]
    assert output["parameters"]["nsw"] > 0
    assert output["parameters"]["isif"] == 3
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["encut"] == 520

    output = relax_job(atoms, nelmin=6, isym=2, symprec=1e-5, relax_cell=True)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["isym"] == 2
    assert output["parameters"]["symprec"] == 1e-5
    assert output["parameters"]["nsw"] > 0
    assert output["parameters"]["isif"] == 3
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["encut"] == 520
    assert output["parameters"]["nelmin"] == 6

    output = relax_job(atoms)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["parameters"]
    assert output["parameters"]["nsw"] > 0
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["encut"] == 520
    assert output["parameters"]["isif"] == 2


def test_doublerelax_flow(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = double_relax_flow(atoms)
    assert output["relax1"]["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["relax1"]["parameters"]
    assert output["relax1"]["parameters"]["nsw"] > 0
    assert output["relax1"]["parameters"]["isif"] == 3
    assert output["relax1"]["parameters"]["lwave"] is True
    assert output["relax1"]["parameters"]["encut"] == 520
    assert output["relax2"]["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["relax2"]["parameters"]
    assert output["relax2"]["parameters"]["nsw"] > 0
    assert output["relax2"]["parameters"]["isif"] == 3
    assert output["relax2"]["parameters"]["lwave"] is False
    assert output["relax2"]["parameters"]["encut"] == 520

    output = double_relax_flow(atoms, relax2_kwargs={"nelmin": 6})
    assert output["relax1"]["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["relax1"]["parameters"]
    assert output["relax1"]["parameters"]["nsw"] > 0
    assert output["relax1"]["parameters"]["isif"] == 3
    assert output["relax1"]["parameters"]["lwave"] is True
    assert output["relax1"]["parameters"]["encut"] == 520
    assert output["relax2"]["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["relax2"]["parameters"]
    assert output["relax2"]["parameters"]["nsw"] > 0
    assert output["relax2"]["parameters"]["isif"] == 3
    assert output["relax2"]["parameters"]["lwave"] is False
    assert output["relax2"]["parameters"]["encut"] == 520
    assert output["relax2"]["parameters"]["nelmin"] == 6

    output = double_relax_flow(atoms, relax_cell=False)
    assert output["relax1"]["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["relax1"]["parameters"]
    assert output["relax1"]["parameters"]["nsw"] > 0
    assert output["relax1"]["parameters"]["lwave"] is True
    assert output["relax1"]["parameters"]["isif"] == 2
    assert output["relax1"]["parameters"]["encut"] == 520
    assert output["relax2"]["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["relax2"]["parameters"]
    assert output["relax2"]["parameters"]["nsw"] > 0
    assert output["relax2"]["parameters"]["lwave"] is False
    assert output["relax2"]["parameters"]["encut"] == 520
    assert output["relax2"]["parameters"]["isif"] == 2

    assert double_relax_flow(atoms, relax1_kwargs={"kpts": [1, 1, 1]})

    output = double_relax_flow(atoms, relax1_kwargs={"lcharg": False, "lwave": False})
    assert output["relax1"]["parameters"]["lcharg"] is False
    assert output["relax1"]["parameters"]["lwave"] is False


@pytest.mark.parametrize(
    ("preset", "relax1_kwargs", "expect_taucar"),
    [
        ("DefaultSetGGA", {}, False),
        ("DefaultSetGGA", {"metagga": "r2scan"}, True),
        ("DefaultSetMetaGGA", {}, True),
    ],
)
def test_doublerelax_flow_copies_restart_files(
    patch_metallic_taskdoc, monkeypatch, preset, relax1_kwargs, expect_taucar
):
    from quacc.calculators.vasp.vasp import Vasp

    def mock_run_with_restart_files(self, *args, **kwargs):
        from ase.io import write

        write(Path(self.directory, "CONTCAR"), self.atoms)
        if self.bool_params.get("lwave"):
            Path(self.directory, "WAVECAR").write_text("wavecar")
        if self.bool_params.get("lcharg"):
            Path(self.directory, "CHGCAR").write_text("chgcar")
            if self.string_params.get("metagga"):
                Path(self.directory, "TAUCAR").write_text("taucar")
        return None, None

    monkeypatch.setattr(Vasp, "_run", mock_run_with_restart_files)

    with change_settings({"GZIP_FILES": False}):
        output = double_relax_flow(
            bulk("Al"), preset=preset, relax1_kwargs=relax1_kwargs
        )
    assert Path(output["relax2"]["dir_name"], "TAUCAR").exists() == expect_taucar
    for filename in ("WAVECAR", "CHGCAR"):
        assert (
            Path(output["relax2"]["dir_name"], filename).read_text() == filename.lower()
        )


def test_ase_relax_job(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = ase_relax_job(atoms, relax_cell=True)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["lcharg"] is False
    assert output["parameters"]["encut"] == 520
    assert output["parameters_opt"]["fmax"] == 0.01
    assert len(output["trajectory_results"]) > 1


def test_ase_relax_job2(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = ase_relax_job(
        atoms, relax_cell=True, opt_params={"store_intermediate_results": True}
    )
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["lcharg"] is False
    assert output["parameters"]["encut"] == 520
    assert output["parameters_opt"]["fmax"] == 0.01
    assert len(output["trajectory_results"]) > 1
    assert len(output["steps"]) == len(output["trajectory_results"])


def test_non_scf_job1(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = non_scf_job(atoms, MOCKED_DIR / "metallic")

    assert "nsites" in output
    assert "parameters" in output
    assert "results" in output

    assert output["parameters"]["lorbit"] == 11
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["lcharg"] is False
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["isym"] == 2
    assert output["parameters"]["icharg"] == 11
    assert output["parameters"].get("kspacing") is None
    assert output["parameters"]["nedos"] == 6001
    assert output["parameters"]["kpts"] == [11, 11, 11]
    assert output["parameters"]["ismear"] == -5
    assert output["parameters"]["nbands"] == 99


def test_non_scf_job2(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = non_scf_job(
        atoms,
        MOCKED_DIR / "metallic",
        preset="DefaultSetGGA",
        nbands_factor=1,
        calculate_optics=True,
    )

    assert "nsites" in output
    assert "parameters" in output
    assert "results" in output

    assert output["parameters"]["loptics"] is True
    assert output["parameters"]["lreal"] is False
    assert output["parameters"]["cshift"] == 1e-5
    assert output["parameters"]["nbands"] == 82
    assert output["parameters"]["ismear"] == -5
    assert output["parameters"]["lorbit"] == 11
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["lcharg"] is False
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["isym"] == 2
    assert output["parameters"]["icharg"] == 11
    assert output["parameters"].get("kspacing") is None


def test_non_scf_job3(patch_metallic_taskdoc):
    atoms = bulk("Al")
    output = non_scf_job(
        atoms, MOCKED_DIR / "metallic", preset="DefaultSetGGA", kpts_mode="line"
    )
    assert np.shape(output["parameters"]["kpts"]) == (250, 3)
    assert output["parameters"]["sigma"] == 0.2
    assert output["parameters"]["ismear"] == 1


def test_non_scf_job4(patch_nonmetallic_taskdoc):
    atoms = bulk("Si")
    output = non_scf_job(
        atoms, MOCKED_DIR / "nonmetallic", preset="DefaultSetGGA", kpts_mode="line"
    )
    assert np.shape(output["parameters"]["kpts"]) == (193, 3)
    assert output["parameters"]["sigma"] == 0.01
    assert output["parameters"]["ismear"] == 0


def test_non_scf_job5(patch_metallic_taskdoc):
    with pytest.raises(
        ValueError, match="Supported kpoint modes are 'uniform' and 'line' at present"
    ):
        non_scf_job(bulk("Al"), MOCKED_DIR / "metallic", kpts_mode="dummy")


@pytest.mark.parametrize("kpts_mode", ["uniform", "line"])
def test_non_scf_kpoints_opt(patch_metallic_taskdoc, kpts_mode):
    output = non_scf_opt_job(bulk("Al"), kpts_mode=kpts_mode, kpts=(3, 3, 3))
    params = output["parameters"]
    assert params["kpts"] == (3, 3, 3)
    assert params["lkpoints_opt"] is True
    assert params["icharg"] == 1
    assert params["reciprocal_opt"] is True
    if kpts_mode == "uniform":
        assert params["kpts_opt"] == [11, 11, 11]
    else:
        assert np.shape(params["kpts_opt"]) == (250, 3)


@pytest.mark.parametrize("opt_kwargs", [{"kpts_opt": (8, 8, 8)}, {"kspacing_opt": 0.1}])
def test_non_scf_kpoints_opt_override(patch_metallic_taskdoc, opt_kwargs):
    output = non_scf_opt_job(bulk("Al"), kspacing=0.3, **opt_kwargs)
    params = output["parameters"]
    assert params["kspacing"] == 0.3
    for key, value in opt_kwargs.items():
        assert params[key] == value
    if "kspacing_opt" in opt_kwargs:
        assert "kpts_opt" not in params


def test_non_scf_kpoints_opt_nbands(patch_metallic_taskdoc):
    output = non_scf_opt_job(bulk("Al"), nbands=99, calculate_optics=True)
    assert output["parameters"]["nbands"] == 99
    assert output["parameters"]["icharg"] == 1
    assert output["parameters"]["loptics"] is True
    assert output["parameters"]["cshift"] == 1e-5
    assert output["parameters"]["lreal"] is False


def test_non_scf_opt_invalid_mode():
    with pytest.raises(ValueError, match="Supported kpoint modes"):
        non_scf_opt_job(bulk("Al"), kpts_mode="dummy")


def test_slab_static_job(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = slab_static_job(atoms)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert "isym" not in output["parameters"]
    assert "symprec" not in output["parameters"]
    assert output["parameters"]["idipol"] == 3
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["lvhar"] is True
    assert output["parameters"]["encut"] == 520

    output = slab_static_job(atoms, nelmin=6)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["idipol"] == 3
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["lvhar"] is True
    assert output["parameters"]["encut"] == 520
    assert output["parameters"]["nelmin"] == 6

    output = slab_static_job(atoms, encut=None)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["idipol"] == 3
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["lvhar"] is True
    assert "encut" not in output["parameters"]


def test_slab_relax_job(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = slab_relax_job(atoms)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["isif"] == 2
    assert output["parameters"]["nsw"] > 0
    assert "isym" not in output["parameters"]
    assert "symprec" not in output["parameters"]
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["encut"] == 520

    output = slab_relax_job(atoms, nelmin=6, isym=2, symprec=1e-5)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["isif"] == 2
    assert output["parameters"]["nsw"] > 0
    assert output["parameters"]["isym"] == 2
    assert output["parameters"]["symprec"] == 1e-5
    assert output["parameters"]["lwave"] is False
    assert output["parameters"]["encut"] == 520
    assert output["parameters"]["nelmin"] == 6


@pytest.mark.parametrize("slab_job", [slab_static_job, slab_relax_job])
def test_slab_kpts_length_densities(patch_metallic_taskdoc, slab_job):
    atoms = bulk("Al")

    def _kpts(pmg_kpts):
        return list(convert_pmg_kpts(pmg_kpts, atoms)[0])

    output = slab_job(atoms)
    assert output["parameters"]["kpts"] == _kpts({"length_densities": [50, 50, 1]})
    assert output["parameters"]["kpts"][2] == 1

    output = slab_job(atoms, kpts_length_densities=(25, 25, 25))
    assert output["parameters"]["kpts"] == _kpts({"length_densities": [25, 25, 25]})

    # None falls back to the k-points of the preset (DefaultSetGGA)
    output = slab_job(atoms, kpts_length_densities=None)
    assert output["parameters"]["kpts"] == _kpts({"kppvol": 100})

    # A user-provided k-point scheme replaces the default
    output = slab_job(atoms, kpts_length_densities=None, pmg_kpts={"kppa": 1000})
    assert output["parameters"]["kpts"] == _kpts({"kppa": 1000})

    output = slab_job(atoms, kpts=[3, 3, 1], kpts_length_densities=(25, 25, 25))
    assert list(output["parameters"]["kpts"]) == [3, 3, 1]


def test_slab_dynamic_jobs(patch_metallic_taskdoc):
    atoms = bulk("Al")
    expected_nsites = [42, 45, 45, 54]

    ### --------- Test bulk_to_slabs_flow --------- ###

    outputs = bulk_to_slabs_flow(atoms, run_static=False)["relax"]
    assert len(outputs) == 4
    assert (
        sorted(output["structure_metadata"]["nsites"] for output in outputs)
        == expected_nsites
    )
    assert [output["parameters"]["isif"] == 2 for output in outputs]

    outputs = bulk_to_slabs_flow(atoms)["static"]
    assert len(outputs) == 4
    assert (
        sorted(output["structure_metadata"]["nsites"] for output in outputs)
        == expected_nsites
    )
    assert [output["parameters"]["nsw"] == 0 for output in outputs]

    outputs = bulk_to_slabs_flow(
        atoms, job_params={"relax_job": {"nelmin": 6}}, run_static=False
    )["relax"]
    assert len(outputs) == 4
    assert (
        sorted(output["structure_metadata"]["nsites"] for output in outputs)
        == expected_nsites
    )
    assert [output["parameters"]["isif"] == 2 for output in outputs]
    assert [output["parameters"]["nelmin"] == 6 for output in outputs]
    assert [output["parameters"]["encut"] == 520 for output in outputs]

    outputs = bulk_to_slabs_flow(atoms, job_params={"relax_job": {"nelmin": 6}})[
        "static"
    ]
    assert len(outputs) == 4
    assert (
        sorted(output["structure_metadata"]["nsites"] for output in outputs)
        == expected_nsites
    )
    assert [output["parameters"]["nsw"] == 0 for output in outputs]
    assert [output["parameters"]["nelmin"] == 6 for output in outputs]
    assert [output["parameters"]["encut"] == 520 for output in outputs]

    ### --------- Test slab_to_ads_flow --------- ###
    atoms = outputs[0]["atoms"]
    adsorbate = molecule("H2")

    outputs = slab_to_ads_flow(atoms, adsorbate, run_static=False)["relax"]

    assert [output["structure_metadata"]["nsites"] == 82 for output in outputs]
    assert [output["parameters"]["isif"] == 2 for output in outputs]

    outputs = slab_to_ads_flow(atoms, adsorbate)["static"]
    assert [output["structure_metadata"]["nsites"] == 82 for output in outputs]
    assert [output["parameters"]["nsw"] == 0 for output in outputs]

    outputs = slab_to_ads_flow(
        atoms, adsorbate, job_params={"relax_job": {"nelmin": 6}}, run_static=False
    )["relax"]

    assert [output["structure_metadata"]["nsites"] == 82 for output in outputs]
    assert [output["parameters"]["isif"] == 2 for output in outputs]
    assert [output["parameters"]["nelmin"] == 6 for output in outputs]
    assert [output["parameters"]["encut"] == 520 for output in outputs]

    outputs = slab_to_ads_flow(
        atoms, adsorbate, job_params={"relax_job": {"nelmin": 6}}
    )["static"]

    assert [output["structure_metadata"]["nsites"] == 82 for output in outputs]
    assert [output["parameters"]["nsw"] == 0 for output in outputs]
    assert [output["parameters"]["nelmin"] == 6 for output in outputs]
    assert [output["parameters"]["encut"] == 520 for output in outputs]

    adsorbate2 = molecule("CH3")
    adsorbate2.set_initial_magnetic_moments([1, 0, 0, 0])
    outputs = slab_to_ads_flow(atoms, adsorbate2)["static"]
    assert [output["structure_metadata"]["nsites"] == 84 for output in outputs]
    assert [output["parameters"]["nsw"] == 0 for output in outputs]


def test_qmof(patch_nonmetallic_taskdoc):
    atoms = bulk("Si")
    output = qmof_relax_job(atoms)
    assert output["prerelax_lowacc"]["structure_metadata"]["nsites"] == len(atoms)
    assert output["prerelax_lowacc"]["parameters"]["sigma"] == 0.01
    assert output["prerelax_lowacc"]["parameters"]["isym"] == 0
    assert output["prerelax_lowacc"]["parameters"]["nsw"] == 0
    assert "isif" not in output["prerelax_lowacc"]["parameters"]
    assert "encut" not in output["prerelax_lowacc"]["parameters"]

    assert output["position_relax_lowacc"]["structure_metadata"]["nsites"] == len(atoms)
    assert output["position_relax_lowacc"]["parameters"]["sigma"] == 0.01
    assert output["position_relax_lowacc"]["parameters"]["isym"] == 0
    assert output["position_relax_lowacc"]["parameters"]["nsw"] > 0
    assert output["position_relax_lowacc"]["parameters"]["isif"] == 2
    assert "encut" not in output["prerelax_lowacc"]["parameters"]

    assert output["volume_relax_lowacc"]["structure_metadata"]["nsites"] == len(atoms)
    assert output["volume_relax_lowacc"]["parameters"]["encut"] == 520
    assert output["volume_relax_lowacc"]["parameters"]["sigma"] == 0.01
    assert output["volume_relax_lowacc"]["parameters"]["isym"] == 0
    assert output["volume_relax_lowacc"]["parameters"]["nsw"] > 0
    assert output["volume_relax_lowacc"]["parameters"]["isif"] == 3

    assert output["double_relax"][0]["structure_metadata"]["nsites"] == len(atoms)
    assert output["double_relax"][0]["parameters"]["encut"] == 520
    assert output["double_relax"][0]["parameters"]["sigma"] == 0.01
    assert output["double_relax"][0]["parameters"]["isym"] == 0
    assert output["double_relax"][0]["parameters"]["nsw"] > 0
    assert output["double_relax"][0]["parameters"]["isif"] == 3

    assert output["double_relax"][1]["structure_metadata"]["nsites"] == len(atoms)
    assert output["double_relax"][1]["parameters"]["encut"] == 520
    assert output["double_relax"][1]["parameters"]["isym"] == 0
    assert output["double_relax"][1]["parameters"]["nsw"] > 0
    assert output["double_relax"][1]["parameters"]["isif"] == 3

    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["encut"] == 520
    assert output["parameters"]["sigma"] == 0.01
    assert output["parameters"]["isym"] == 0
    assert output["parameters"]["nsw"] == 0
    assert output["parameters"]["laechg"] is True

    output = qmof_relax_job(atoms, run_prerelax=False)
    assert output["prerelax_lowacc"] is None

    output = qmof_relax_job(atoms, nelmin=6)
    assert output["double_relax"][0]["parameters"]["nelmin"] == 6
    assert output["double_relax"][1]["parameters"]["nelmin"] == 6
    assert output["parameters"]["nelmin"] == 6

    output = qmof_relax_job(atoms, relax_cell=False)
    assert "volume-relax" not in output

    assert output["double_relax"][0]["parameters"]["isif"] == 2
    assert output["double_relax"][1]["parameters"]["isif"] == 2


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_prerelax_job_metallic(patch_metallic_taskdoc):
    atoms = bulk("Al")
    output = mp_prerelax_job(atoms, ncore=None)
    assert output["structure_metadata"]["nsites"] == len(atoms)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "normal",
        "ediff": 1e-5,
        "ediffg": -0.02,
        "encut": 680.0,
        "gga": "ps",
        "gga_compat": False,
        "ibrion": 2,
        "isif": 3,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": False,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lvtot": True,
        "lwave": True,
        "magmom": [0.6],
        "nelm": 200,
        "nsw": 99,
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "pp": "pbe",
        "pp_version": "64",
    }

    output = mp_prerelax_job(atoms, prev_dir=MOCKED_DIR / "metallic")
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["gga"] == "ps"
    assert output["parameters"]["ediffg"] == -0.02
    assert output["parameters"]["encut"] == 680.0
    assert output["parameters"]["kspacing"] == 0.22
    assert output["parameters"]["ismear"] == 0
    assert output["parameters"]["sigma"] == 0.05
    assert output["parameters"]["pp"] == "pbe"
    assert output["parameters"]["pp_version"] == "64"
    assert "metagga" not in output["parameters"]


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_prerelax_job_nonmetallic(patch_nonmetallic_taskdoc):
    atoms = bulk("Si")
    output = mp_prerelax_job(atoms, prev_dir=MOCKED_DIR / "nonmetallic")
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["gga"] == "ps"
    assert output["parameters"]["ediffg"] == -0.02
    assert output["parameters"]["encut"] == 680.0
    assert output["parameters"]["kspacing"] == pytest.approx(0.22007848304887767)
    assert output["parameters"]["ismear"] == 0
    assert output["parameters"]["sigma"] == 0.05
    assert output["parameters"]["pp"] == "pbe"
    assert output["parameters"]["pp_version"] == "64"
    assert "metagga" not in output["parameters"]


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_metagga_relax_job_metallic(patch_metallic_taskdoc):
    atoms = bulk("Al")
    ref_parameters = {
        "algo": "normal",
        "ediff": 1e-5,
        "ediffg": -0.02,
        "encut": 680.0,
        "gga_compat": False,
        "ibrion": 2,
        "isif": 3,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": False,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lvtot": True,
        "lwave": True,
        "magmom": [0.6],
        "metagga": "r2scan",
        "nelm": 200,
        "nsw": 99,
        "prec": "accurate",
        "sigma": 0.05,
        "pp": "pbe",
        "pp_version": "64",
        "setups": {"Al": ""},
    }
    ref_parameters2 = ref_parameters.copy()
    ref_parameters2["magmom"] = [0.0]

    output = mp_metagga_relax_job(atoms, ncore=None)
    output["parameters"].pop("ncore")
    assert output["parameters"] == ref_parameters
    assert output["structure_metadata"]["nsites"] == len(atoms)

    output = mp_metagga_relax_job(atoms, prev_dir=MOCKED_DIR / "metallic")
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["metagga"].lower() == "r2scan"
    assert output["parameters"]["ediffg"] == -0.02
    assert output["parameters"]["encut"] == 680
    assert output["parameters"]["kspacing"] == 0.22
    assert output["parameters"]["ismear"] == 0
    assert output["parameters"]["sigma"] == 0.05
    assert output["parameters"]["pp"] == "pbe"
    assert output["parameters"]["pp_version"] == "64"


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_metagga_relax_job_nonmetallic(patch_nonmetallic_taskdoc):
    atoms = bulk("Si")
    output = mp_metagga_relax_job(atoms, prev_dir=MOCKED_DIR / "nonmetallic")
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"]["metagga"].lower() == "r2scan"
    assert output["parameters"]["ediffg"] == -0.02
    assert output["parameters"]["encut"] == 680
    assert output["parameters"]["kspacing"] == pytest.approx(0.22007848304887767)
    assert output["parameters"]["ismear"] == 0
    assert output["parameters"]["sigma"] == 0.05
    assert output["parameters"]["pp"] == "pbe"
    assert output["parameters"]["pp_version"] == "64"


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_metagga_static_job(patch_metallic_taskdoc):
    atoms = bulk("Al")

    output = mp_metagga_static_job(atoms, ncore=None)
    output["parameters"].pop("ncore")
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"] == {
        "algo": "normal",
        "ediff": 1e-05,
        "encut": 680.0,
        "gga_compat": False,
        "ismear": -5,
        "ispin": 2,
        "kpar": 1,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lvtot": True,
        "lwave": False,
        "magmom": [0.6],
        "metagga": "r2scan",
        "nelm": 200,
        "nsw": 0,
        "prec": "accurate",
        "sigma": 0.05,
        "pp": "pbe",
        "pp_version": "64",
        "setups": {"Al": ""},
    }


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_metagga_relax_flow_metallic(tmp_path, patch_metallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "metallic", tmp_path)
        atoms = bulk("Al")
        output = mp_metagga_relax_flow(atoms)
        assert set(output) == {"prerelax", "relax", "static"}
        assert output["static"]["structure_metadata"]["nsites"] == len(atoms)
        assert output["prerelax"]["parameters"]["gga"] == "ps"
        assert output["prerelax"]["parameters"]["ismear"] == 0
        assert output["prerelax"]["parameters"]["pp"] == "pbe"
        assert output["prerelax"]["parameters"]["pp_version"] == "64"
        assert output["prerelax"]["parameters"]["magmom"] == [0.6]
        assert output["relax"]["parameters"]["magmom"] == [0.0]
        assert output["relax"]["parameters"]["metagga"].lower() == "r2scan"
        assert output["relax"]["parameters"]["ediffg"] == -0.02
        assert output["relax"]["parameters"]["encut"] == 680
        assert output["relax"]["parameters"]["ismear"] == 0
        assert output["relax"]["parameters"]["sigma"] == 0.05
        assert output["relax"]["parameters"]["kspacing"] == 0.22
        assert output["relax"]["parameters"]["pp"] == "pbe"
        assert output["relax"]["parameters"]["pp_version"] == "64"


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_metagga_relax_flow_nonmetallic(tmp_path, patch_nonmetallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "nonmetallic", tmp_path)
        atoms = bulk("Si")
        atoms.set_initial_magnetic_moments([0.0, 0.0])
        output = mp_metagga_relax_flow(atoms)
        assert output["prerelax"]["parameters"]["ismear"] == 0
        assert output["prerelax"]["parameters"]["pp"] == "pbe"
        assert output["prerelax"]["parameters"]["magmom"] == [0.0, 0.0]
        assert output["relax"]["parameters"]["magmom"] == [0.0, 0.0]
        assert output["relax"]["parameters"]["metagga"].lower() == "r2scan"
        assert output["relax"]["parameters"]["ediffg"] == -0.02
        assert output["relax"]["parameters"]["encut"] == 680
        assert output["relax"]["parameters"]["ismear"] == 0
        assert output["relax"]["parameters"]["kspacing"] == pytest.approx(
            0.22007848304887767
        )
        assert output["relax"]["parameters"]["pp"] == "pbe"
        assert output["static"]["structure_metadata"]["nsites"] == len(atoms)

        atoms = molecule("O2")
        atoms.set_initial_magnetic_moments([1.0, 0.0])
        atoms.center(vacuum=10)
        atoms.pbc = True
        output = mp_metagga_relax_flow(atoms)
        assert output["prerelax"]["parameters"]["ismear"] == 0
        assert output["prerelax"]["parameters"]["pp"] == "pbe"
        assert output["prerelax"]["parameters"]["magmom"] == [1.0, 0.0]
        assert output["relax"]["parameters"]["magmom"] == [0.0, 0.0]
        assert output["relax"]["parameters"]["metagga"].lower() == "r2scan"
        assert output["relax"]["parameters"]["ediffg"] == -0.02
        assert output["relax"]["parameters"]["encut"] == 680
        assert output["relax"]["parameters"]["ismear"] == 0
        assert output["relax"]["parameters"]["kspacing"] == pytest.approx(
            0.22007848304887767
        )
        assert output["relax"]["parameters"]["pp"] == "pbe"
        assert output["static"]["structure_metadata"]["nsites"] == len(atoms)
        assert output["static"]["parameters"]["ismear"] == -5
        assert output["static"]["parameters"]["nsw"] == 0
        assert output["static"]["parameters"]["algo"] == "normal"
        assert output["static"]["parameters"]["magmom"] == [0.0, 0.0]


def test_get_mp_kspacing_handlers():
    from quacc.recipes.vasp._base import get_mp_kspacing_handlers

    handlers = get_mp_kspacing_handlers()
    assert handlers[-1] == "KspacingMetalHandler"
    assert handlers[:-1] == get_settings().VASP_CUSTODIAN_HANDLERS

    with change_settings(
        {"VASP_CUSTODIAN_HANDLERS": ["VaspErrorHandler", "KspacingMetalHandler"]}
    ):
        assert get_mp_kspacing_handlers() == [
            "VaspErrorHandler",
            "KspacingMetalHandler",
        ]


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
@pytest.mark.parametrize(
    "job",
    [
        mp_prerelax_job,
        mp_metagga_relax_job,
        mp_metagga_static_job,
        legacy_mp_prerelax_job,
        legacy_mp_metagga_relax_job,
        legacy_mp_metagga_static_job,
    ],
)
def test_mp_metagga_custodian_handlers(monkeypatch, patch_metallic_taskdoc, job):
    from ase.io import write

    from quacc.calculators.vasp.vasp import Vasp

    used_handlers = []

    def mock_run(self, *args, **kwargs):
        used_handlers.append(self.custodian_handlers)
        write(Path(self.directory, "CONTCAR"), self.atoms)
        return None, None

    monkeypatch.setattr(Vasp, "_run", mock_run)
    output = job(bulk("Al"))
    assert "custodian_handlers" not in output["parameters"]
    assert used_handlers == [
        [*get_settings().VASP_CUSTODIAN_HANDLERS, "KspacingMetalHandler"]
    ]

    used_handlers.clear()
    job(bulk("Al"), custodian_handlers=None)
    assert used_handlers == [None]


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_legacy_mp_prerelax_job(patch_metallic_taskdoc):
    atoms = bulk("Al")
    output = legacy_mp_prerelax_job(atoms, ncore=None)
    output["parameters"].pop("ncore")
    assert output["name"] == "MP Legacy PBEsol Pre-Relax"
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "ediffg": -0.05,
        "encut": 680.0,
        "gga": "ps",
        "ibrion": 2,
        "isif": 3,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": False,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": "auto",
        "lvtot": True,
        "lwave": True,
        "magmom": [0.6],
        "nelm": 200,
        "nsw": 99,
        "pp": "pbe",
        "pp_version": "54",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
    }


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_legacy_mp_metagga_relax_job_metallic(patch_metallic_taskdoc):
    atoms = bulk("Al")
    output = legacy_mp_metagga_relax_job(atoms, ncore=None)
    output["parameters"].pop("ncore")
    assert output["name"] == "MP Legacy r2SCAN Relax"
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "ediffg": -0.02,
        "encut": 680.0,
        "ibrion": 2,
        "isif": 3,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": False,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": "auto",
        "lvtot": True,
        "lwave": True,
        "magmom": [0.6],
        "metagga": "r2scan",
        "nelm": 200,
        "nsw": 99,
        "pp": "pbe",
        "pp_version": "54",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
    }

    output = legacy_mp_metagga_relax_job(atoms, prev_dir=MOCKED_DIR / "metallic")
    assert output["parameters"]["kspacing"] == 0.22
    assert output["parameters"]["pp_version"] == "54"


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_legacy_mp_metagga_relax_job_nonmetallic(patch_nonmetallic_taskdoc):
    atoms = bulk("Si")
    output = legacy_mp_metagga_relax_job(atoms, prev_dir=MOCKED_DIR / "nonmetallic")
    assert output["parameters"]["metagga"] == "r2scan"
    assert output["parameters"]["algo"] == "all"
    assert output["parameters"]["lreal"] == "auto"
    assert output["parameters"]["ismear"] == 0
    assert output["parameters"]["sigma"] == 0.05
    # The legacy MPScanRelaxSet KSPACING scheme differs from the MP24 scheme
    assert output["parameters"]["kspacing"] == pytest.approx(0.28752476644932956)
    assert output["parameters"]["pp_version"] == "54"
    assert output["parameters"]["setups"] == {"Si": ""}


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_legacy_mp_metagga_static_job(patch_metallic_taskdoc):
    atoms = bulk("Al")
    output = legacy_mp_metagga_static_job(atoms, ncore=None)
    output["parameters"].pop("ncore")
    assert output["name"] == "MP Legacy r2SCAN Static"
    assert output["parameters"] == {
        "algo": "fast",
        "ediff": 1e-05,
        "encut": 680.0,
        "ismear": -5,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": False,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lvtot": True,
        "lwave": False,
        "magmom": [0.6],
        "metagga": "r2scan",
        "nelm": 200,
        "nsw": 0,
        "pp": "pbe",
        "pp_version": "54",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
    }


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_legacy_mp_metagga_relax_flow(tmp_path, patch_nonmetallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "nonmetallic", tmp_path)
        atoms = bulk("Si")
        atoms.set_initial_magnetic_moments([0.0, 0.0])
        output = legacy_mp_metagga_relax_flow(atoms)
        assert set(output) == {"prerelax", "relax", "static"}
        assert output["prerelax"]["name"] == "MP Legacy PBEsol Pre-Relax"
        assert output["prerelax"]["parameters"]["gga"] == "ps"
        assert output["prerelax"]["parameters"]["ediffg"] == -0.05
        assert output["prerelax"]["parameters"]["kspacing"] == 0.22
        assert output["relax"]["name"] == "MP Legacy r2SCAN Relax"
        assert output["relax"]["parameters"]["metagga"] == "r2scan"
        assert "gga" not in output["relax"]["parameters"]
        assert output["relax"]["parameters"]["kspacing"] == pytest.approx(
            0.28752476644932956
        )
        assert output["static"]["name"] == "MP Legacy r2SCAN Static"
        assert output["static"]["parameters"]["nsw"] == 0
        assert output["static"]["parameters"]["ismear"] == -5
        assert output["static"]["parameters"]["algo"] == "fast"
        for step in ("prerelax", "relax", "static"):
            assert output[step]["parameters"]["pp_version"] == "54"
            assert output[step]["parameters"]["encut"] == 680


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_gga_relax_job(patch_nonmetallic_taskdoc):
    atoms = bulk("Ni") * (2, 1, 1)
    atoms[0].symbol = "O"
    del atoms.arrays["initial_magmoms"]
    output = mp_gga_relax_job(atoms, ncore=None)
    output["parameters"].pop("ncore")

    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"] == {
        "algo": "fast",
        "ediff": 0.0001,
        "encut": 520,
        "gamma": True,
        "ibrion": 2,
        "isif": 3,
        "ismear": -5,
        "ispin": 2,
        "kpts": (5, 11, 11),
        "lasph": True,
        "ldau": True,
        "ldauj": [0, 0],
        "ldaul": [0, 2],
        "ldauprint": 1,
        "ldautype": 2,
        "ldauu": [0, 6.2],
        "lmaxmix": 4,
        "lorbit": 11,
        "lreal": "auto",
        "lwave": False,
        "magmom": [0.6, 5.0],
        "nelm": 100,
        "nsw": 99,
        "prec": "accurate",
        "sigma": 0.05,
        "pp": "pbe",
        "pp_version": "MP",
        "setups": {"O": "", "Ni": "_pv"},
    }
    assert output["atoms"].get_chemical_symbols() == ["O", "Ni"]


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_gga_static_job(patch_nonmetallic_taskdoc):
    atoms = bulk("Ni") * (2, 1, 1)
    atoms[0].symbol = "O"
    del atoms.arrays["initial_magmoms"]
    output = mp_gga_static_job(atoms, ncore=None)
    output["parameters"].pop("ncore")
    assert output["structure_metadata"]["nsites"] == len(atoms)
    assert output["parameters"] == {
        "algo": "fast",
        "ediff": 0.0001,
        "encut": 520,
        "gamma": True,
        "ismear": -5,
        "ispin": 2,
        "kpts": (6, 13, 13),
        "lasph": True,
        "lcharg": True,
        "ldau": True,
        "ldauj": [0, 0],
        "ldaul": [0, 2],
        "ldauprint": 1,
        "ldautype": 2,
        "ldauu": [0, 6.2],
        "lmaxmix": 4,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "magmom": [0.6, 5],
        "nelm": 100,
        "nsw": 0,
        "prec": "accurate",
        "sigma": 0.05,
        "pp": "pbe",
        "pp_version": "MP",
        "setups": {"Ni": "_pv", "O": ""},
    }


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_gga_relax_flow(tmp_path, patch_nonmetallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "nonmetallic", tmp_path)

        atoms = bulk("Ni") * (2, 1, 1)
        atoms[0].symbol = "O"
        del atoms.arrays["initial_magmoms"]
        output = mp_gga_relax_flow(atoms)
        relax_params = {
            "algo": "fast",
            "ediff": 0.0001,
            "encut": 520,
            "gamma": True,
            "ibrion": 2,
            "isif": 3,
            "ismear": -5,
            "ispin": 2,
            "kpts": (5, 11, 11),
            "lasph": True,
            "ldau": True,
            "ldauj": [0, 0],
            "ldaul": [0, 2],
            "ldauprint": 1,
            "ldautype": 2,
            "ldauu": [0, 6.2],
            "lmaxmix": 4,
            "lorbit": 11,
            "lreal": "auto",
            "lwave": False,
            "magmom": [0.6, 5],
            "nelm": 100,
            "nsw": 99,
            "prec": "accurate",
            "sigma": 0.05,
            "pp": "pbe",
            "pp_version": "MP",
            "setups": {"O": "", "Ni": "_pv"},
        }
        relax2_params = relax_params.copy()
        relax2_params["magmom"] = [0.0, 0.0]

        output["relax1"]["parameters"].pop("ncore")
        output["relax2"]["parameters"].pop("ncore")
        output["static"]["parameters"].pop("ncore")
        assert output["relax1"]["parameters"] == relax_params
        assert output["relax2"]["parameters"] == relax2_params
        assert output["static"]["parameters"] == {
            "algo": "fast",
            "ediff": 0.0001,
            "encut": 520,
            "gamma": True,
            "ismear": -5,
            "ispin": 2,
            "kpts": (6, 13, 13),
            "lasph": True,
            "lcharg": True,
            "ldau": True,
            "ldauj": [0, 0],
            "ldaul": [0, 2],
            "ldauprint": 1,
            "ldautype": 2,
            "ldauu": [0, 6.2],
            "lmaxmix": 4,
            "lorbit": 11,
            "lreal": False,
            "lwave": False,
            "magmom": [0.0, 0.0],
            "nelm": 100,
            "nsw": 0,
            "prec": "accurate",
            "sigma": 0.05,
            "pp": "pbe",
            "pp_version": "MP",
            "setups": {"Ni": "_pv", "O": ""},
        }


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mp_relax_flow_custom(tmp_path, patch_nonmetallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "nonmetallic", tmp_path)

        atoms = bulk("Ni") * (2, 1, 1)
        atoms[0].symbol = "O"
        del atoms.arrays["initial_magmoms"]
        output = mp_metagga_relax_flow(
            mp_gga_relax_flow(atoms, job_params={"mp_gga_relax_job": {"nsw": 0}})[
                "static"
            ]["atoms"],
            job_params={"mp_metagga_relax_job": {"nsw": 0}},
        )
        assert output["relax"]["parameters"]["nsw"] == 0


def test_freq_job():
    atoms = molecule("H2")
    atoms.pbc = True
    atoms.center(vacuum=1)

    output = freq_job(atoms, kpts=(1, 1, 1))
    assert output["parameters"]["ediff"] == 1e-07
    # Check that "sigma" (only used in ideal_gas) isn't a key in parameters_thermo
    assert "sigma" not in output["parameters_thermo"]
    assert len(output["results"]["vib_freqs_raw"]) == 3 * len(atoms)

    output = freq_job(atoms, kpts=(1, 1, 1), thermo_method="ideal_gas")
    assert output["parameters"]["ediff"] == 1e-07
    assert output["parameters_thermo"]["sigma"] == 2.0
    assert len(output["results"]["vib_freqs_raw"]) == 3 * len(atoms)
    assert len(output["results"]["vib_freqs"]) == 3 * len(atoms) - 5

    output = freq_job(atoms, kpts=(1, 1, 1), additional_fields={"tag": "test"})
    assert output["name"] == "VASP Frequency and Thermo"
    assert output["tag"] == "test"
    assert "additional_fields" not in output["parameters"]


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_matpes(patch_metallic_taskdoc):
    output = matpes_static_job(
        bulk("Al"),
        level="pbe",
        ncore=None,
        use_improvements=True,
        lelf=True,
        nedos=3001,
    )
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "efermi": "midgap",
        "encut": 680.0,
        "gga": "PE",
        "gga_compat": False,
        "isearch": 1,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": True,
        "magmom": [0.6],
        "nedos": 3001,
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "pbe",
    }

    atoms_barium = bulk("Al")
    atoms_barium[0].symbol = "Ba"
    output = matpes_static_job(
        atoms_barium,
        level="pbe",
        ncore=None,
        use_improvements=True,
        lelf=True,
        nedos=3001,
    )
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "efermi": "midgap",
        "encut": 680.0,
        "gga": "PE",
        "gga_compat": False,
        "isearch": 1,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": True,
        "magmom": [0.6],
        "nedos": 3001,
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Ba": "_sv_GW"},
        "sigma": 0.05,
        "xc": "pbe",
    }

    output = matpes_static_job(bulk("Al"), level="pbe", kspacing=0.4, ncore=None)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "normal",
        "ediff": 1e-05,
        "encut": 680.0,
        "gga": "PE",
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.4,
        "lasph": True,
        "laechg": True,
        "lcharg": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": True,
        "magmom": [0.6],
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "pbe",
    }

    output = matpes_static_job(bulk("Al"), level="r2scan", ncore=None)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "normal",
        "ediff": 1e-05,
        "encut": 680.0,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "magmom": [0.6],
        "metagga": "R2SCAN",
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "r2scan",
    }

    output = matpes_static_job(
        bulk("Al"),
        level="r2scan",
        ncore=None,
        use_improvements=True,
        lelf=True,
        nedos=3001,
    )
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "efermi": "midgap",
        "encut": 680.0,
        "gga_compat": False,
        "isearch": 1,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "magmom": [0.6],
        "metagga": "R2SCAN",
        "nedos": 3001,
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "r2scan",
    }

    atoms_no_mag = bulk("Al")
    atoms_no_mag.set_initial_magnetic_moments([0.0] * len(atoms_no_mag))
    output = matpes_static_job(
        atoms_no_mag,
        level="hse06",
        ncore=None,
        use_improvements=True,
        lelf=True,
        nedos=3001,
    )
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "normal",
        "ediff": 1e-05,
        "efermi": "midgap",
        "encut": 680.0,
        "gga": "PE",
        "gga_compat": False,
        "hfscreen": 0.2,
        "isif": 2,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lhfcalc": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "magmom": [0.0],
        "nedos": 3001,
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "hse06",
    }

    output = matpes_static_job(atoms_no_mag, level="hse06", ncore=None)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "normal",
        "ediff": 1e-05,
        "encut": 680.0,
        "gga": "PE",
        "hfscreen": 0.2,
        "isif": 2,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.22,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lhfcalc": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "magmom": [0.0],
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "hse06",
    }

    with pytest.raises(ValueError, match="Unsupported value for m06"):
        matpes_static_job(bulk("Al"), level="m06")


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
@pytest.mark.parametrize(
    ("hf_exchange", "expected_parameters"),
    [
        (
            0.0,
            {
                "aexx": 0.0,
                "algo": "all",
                "ediff": 1e-05,
                "efermi": "midgap",
                "encut": 435,
                "gga": "PE",
                "gga_compat": False,
                "isearch": 1,
                "ismear": 0,
                "ispin": 2,
                "kspacing": 0.4,
                "laechg": True,
                "lasph": True,
                "lcharg": True,
                "lmaxmix": 6,
                "lmixtau": True,
                "lorbit": 11,
                "lreal": False,
                "lwave": True,
                "magmom": [0.6],
                "nelm": 200,
                "nsw": 0,
                "pp": "PBE",
                "pp_version": "64",
                "prec": "accurate",
                "setups": {"Al": ""},
                "sigma": 0.05,
                "xc": "pbe",
            },
        ),
        (
            0.25,
            {
                "aexx": 0.25,
                "algo": "normal",
                "ediff": 1e-05,
                "efermi": "midgap",
                "encut": 435,
                "gga": "PE",
                "gga_compat": False,
                "hfscreen": 0.2,
                "isif": 2,
                "ismear": 0,
                "ispin": 2,
                "kspacing": 0.4,
                "laechg": True,
                "lasph": True,
                "lcharg": True,
                "lhfcalc": True,
                "lmaxmix": 6,
                "lmixtau": True,
                "lorbit": 11,
                "lreal": False,
                "lwave": False,
                "magmom": [0.6],
                "nelm": 200,
                "nsw": 0,
                "pp": "PBE",
                "pp_version": "64",
                "prec": "accurate",
                "setups": {"Al": ""},
                "sigma": 0.05,
                "xc": "hse06",
            },
        ),
    ],
)
def test_matpes_fastpes_static_job(
    hf_exchange, expected_parameters, patch_metallic_taskdoc
):
    output = fastpes_static_job(bulk("Al"), hf_exchange=hf_exchange, ncore=None)
    output["parameters"].pop("ncore")

    assert output["parameters"] == expected_parameters


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_matpes_fastpes_static_job_paw(patch_metallic_taskdoc):
    atoms = bulk("Al")
    atoms[0].symbol = "Ba"

    output = fastpes_static_job(atoms, ncore=None)

    assert output["parameters"]["setups"] == {"Ba": "_sv_GW"}


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_matpes_static_flow(tmp_path, patch_metallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "metallic", tmp_path)
        output = matpes_static_flow(
            bulk("Al"), job_params={"all": {"ncore": None, "kspacing": 0.4}}
        )
    assert output["pbe"]["parameters"]["xc"] == "pbe"
    assert output["pbe"]["parameters"]["lwave"] is True
    assert output["r2scan"]["parameters"]["xc"] == "r2scan"
    assert output["r2scan"]["parameters"]["metagga"] == "R2SCAN"
    assert output["r2scan"]["parameters"]["kspacing"] == 0.4


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_matpes_static_job_no_large_files(patch_metallic_taskdoc):
    output = matpes_static_job(
        bulk("Al"), level="pbe", write_large_files=False, ncore=None
    )
    for key in ("laechg", "lcharg", "lelf", "lvtot", "lwave"):
        assert output["parameters"][key] is False


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_matpes_static_flow_no_large_files(tmp_path, patch_metallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "metallic", tmp_path)
        output = matpes_static_flow(
            bulk("Al"),
            job_params={
                "all": {"ncore": None, "kspacing": 0.4, "write_large_files": False}
            },
        )
    assert output["pbe"]["parameters"]["lwave"] is True
    assert output["pbe"]["parameters"]["lcharg"] is False
    assert output["r2scan"]["parameters"]["lwave"] is False
    assert output["r2scan"]["parameters"]["lcharg"] is False


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mof_off(patch_metallic_taskdoc):
    output = mof_off_static_job(bulk("Al"), level="pbe", ncore=None)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "efermi": "midgap",
        "encut": 680.0,
        "gga": "PE",
        "gga_compat": False,
        "isearch": 1,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.4,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": True,
        "magmom": [0.6],
        "nedos": 3001,
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "pbe",
    }

    output = mof_off_static_job(bulk("Al"), level="r2scan", ncore=None)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "efermi": "midgap",
        "encut": 680.0,
        "gga_compat": False,
        "isearch": 1,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.4,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "magmom": [0.6],
        "metagga": "R2SCAN",
        "nedos": 3001,
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "r2scan",
    }

    output = mof_off_static_job(bulk("Al"), level="r2scan", dispersion="d4", ncore=None)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "efermi": "midgap",
        "encut": 680.0,
        "gga_compat": False,
        "isearch": 1,
        "ismear": 0,
        "ispin": 2,
        "kspacing": 0.4,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "magmom": [0.6],
        "metagga": "R2SCAN",
        "nedos": 3001,
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "xc": "r2scan",
        "ivdw": 13,
        "vdw_s6": 1.0,
        "vdw_s8": 0.60187490,
        "vdw_a1": 0.51559235,
        "vdw_a2": 5.77342911,
    }

    output = mof_off_static_job(bulk("Al"), level="pbe", dispersion="d3bj", ncore=None)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "all",
        "ediff": 1e-05,
        "efermi": "midgap",
        "encut": 680.0,
        "gga": "PE",
        "gga_compat": False,
        "isearch": 1,
        "ismear": 0,
        "ispin": 2,
        "ivdw": 15,
        "kspacing": 0.4,
        "laechg": True,
        "lasph": True,
        "lcharg": True,
        "lelf": True,
        "lmaxmix": 6,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lwave": True,
        "magmom": [0.6],
        "nedos": 3001,
        "nelm": 200,
        "nsw": 0,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {"Al": ""},
        "sigma": 0.05,
        "vdw_radius": 50.27183500356491,
        "sdftd3_damping": "rational",
        "xc": "pbe",
    }


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mof_off_bad_dispersion():
    with pytest.raises(KeyError):
        mof_off_static_job(bulk("Al"), level="PBE", dispersion="D3")


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mof_off_static_flow(tmp_path, patch_metallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "metallic", tmp_path)
        output = mof_off_static_flow(bulk("Al"), job_params={"all": {"ncore": None}})
    assert output["pbe"]["parameters"]["xc"] == "pbe"
    assert output["pbe"]["parameters"]["lwave"] is True
    assert output["pbe"]["parameters"]["ivdw"] == 15
    assert output["pbe"]["parameters"]["sdftd3_damping"] == "rational"
    assert output["r2scan"]["parameters"]["xc"] == "r2scan"
    assert output["r2scan"]["parameters"]["metagga"] == "R2SCAN"
    assert output["r2scan"]["parameters"]["ivdw"] == 13


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mof_off_static_flow_no_dispersion(tmp_path, patch_metallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "metallic", tmp_path)
        output = mof_off_static_flow(
            bulk("Al"), use_dispersion=False, job_params={"all": {"ncore": None}}
        )
    assert output["pbe"]["parameters"]["xc"] == "pbe"
    assert "ivdw" not in output["pbe"]["parameters"]
    assert output["r2scan"]["parameters"]["xc"] == "r2scan"
    assert "ivdw" not in output["r2scan"]["parameters"]


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_umof(patch_metallic_taskdoc):
    output = umof_static_job(bulk("Al"), ncore=None)
    matpes_output = matpes_static_job(bulk("Al"), level="r2scan", ivdw=13, ncore=None)
    assert output["parameters"] == matpes_output["parameters"]
    assert output["parameters"]["ivdw"] == 13
    assert output["parameters"]["vdw_s8"] == pytest.approx(0.60187490)

    output = umof_static_job(bulk("Al"), ivdw=None, ncore=None)
    assert "ivdw" not in output["parameters"]

    atoms = bulk("Al", cubic=True)
    atoms.symbols = ["Ba", "Tb", "Al", "Al"]
    output = umof_static_job(atoms, kspacing=0.4, ncore=None)
    assert output["parameters"]["setups"] == {"Al": "", "Ba": "_sv", "Tb": "_3"}
    assert output["parameters"]["kspacing"] == 0.4


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_umof_static_job_no_large_files(patch_metallic_taskdoc):
    output = umof_static_job(bulk("Al"), write_large_files=False, ncore=None)
    for key in ("laechg", "lcharg", "lelf", "lvtot", "lwave"):
        assert output["parameters"][key] is False


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_umof_static_job_additional_fields(patch_metallic_taskdoc):
    output = umof_static_job(bulk("Al"), additional_fields={"test": 1}, ncore=None)
    assert output["test"] == 1
    assert "additional_fields" not in output["parameters"]


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_umof_static_job_name(patch_metallic_taskdoc):
    output = umof_static_job(bulk("Al"), ncore=None)
    assert output["name"] == "uMOF Static"

    output = umof_static_job(bulk("Al"), additional_fields={"name": "x"}, ncore=None)
    assert output["name"] == "x"


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mof_off_static_job_name(patch_metallic_taskdoc):
    output = mof_off_static_job(bulk("Al"), level="PBE", ncore=None)
    assert output["name"] == "MOF-OFF PBE Static"

    output = mof_off_static_job(
        bulk("Al"), level="r2SCAN", additional_fields={"test": 1}, ncore=None
    )
    assert output["name"] == "MOF-OFF r2SCAN Static"
    assert output["test"] == 1


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mof_off_static_job_no_large_files(patch_metallic_taskdoc):
    output = mof_off_static_job(
        bulk("Al"), level="pbe", write_large_files=False, ncore=None
    )
    for key in ("laechg", "lcharg", "lelf", "lvtot", "lwave"):
        assert output["parameters"][key] is False


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_mof_off_static_flow_no_large_files(tmp_path, patch_metallic_taskdoc):
    with change_settings({"CREATE_UNIQUE_DIR": False, "RESULTS_DIR": tmp_path}):
        copy_r(MOCKED_DIR / "metallic", tmp_path)
        output = mof_off_static_flow(
            bulk("Al"), job_params={"all": {"ncore": None, "write_large_files": False}}
        )
    assert output["pbe"]["parameters"]["lwave"] is True
    assert output["pbe"]["parameters"]["lcharg"] is False
    assert output["r2scan"]["parameters"]["lwave"] is False
    assert output["r2scan"]["parameters"]["lcharg"] is False


@pytest.mark.skipif(not has_fairchem_omat, reason="fairchem not installed")
def test_fairchem_omat(patch_metallic_taskdoc):
    from quacc.recipes.vasp.fairchem import omat_static_job

    atoms = bulk("Si")
    output = omat_static_job(atoms)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "normal",
        "ediff": 0.0001,
        "encut": 520.0,
        "gamma": True,
        "ismear": -5,
        "ispin": 2,
        "kpts": (7, 7, 7),
        "lasph": True,
        "lorbit": 11,
        "lreal": "auto",
        "lwave": False,
        "magmom": [0.6, 0.6],
        "nelm": 100,
        "pp": "pbe",
        "pp_version": "54",
        "prec": "accurate",
        "setups": {"Si": ""},
        "sigma": 0.05,
    }


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_fairchem_omc(patch_metallic_taskdoc):
    from quacc.recipes.vasp.fairchem import omc_static_job

    atoms = bulk("Si")
    output = omc_static_job(atoms)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "algo": "normal",
        "ediff": 1e-06,
        "encut": 520.0,
        "isif": 0,
        "ismear": 0,
        "ispin": 1,
        "laechg": False,
        "lasph": True,
        "lcharg": True,
        "lelf": False,
        "lmixtau": True,
        "lorbit": 11,
        "lreal": False,
        "lvtot": False,
        "lwave": False,
        "nelm": 200,
        "nsw": 0,
        "prec": "normal",
        "sigma": 0.1,
        "gga": "pe",
        "addgrid": True,
        "ibrion": -1,
        "ivdw": 11,
        "nelmdl": -10,
        "setups": {"Si": ""},
        "pp": "pbe",
        "pp_version": "54",
        "kpts": (7, 7, 7),
        "gamma": True,
    }


@pytest.mark.parametrize(
    ("use_odac25_kpts", "kpts"), [(False, (1, 1, 1)), (True, (11, 11, 11))]
)
def test_fairchem_odac(patch_nonmetallic_taskdoc, use_odac25_kpts, kpts):
    from quacc.recipes.vasp.fairchem import odac_static_job

    atoms = bulk("Si")
    output = odac_static_job(atoms, use_odac25_kpts=use_odac25_kpts)
    assert output["name"] == "ODAC Static"
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "kpts": kpts,
        "ediffg": -0.05,
        "ibrion": 2,
        "nwrite": 2,
        "gga": "PE",
        "xc": "pbe",
        "ivdw": 12,
        "encut": 600.0,
        "lcharg": False,
        "lwave": False,
        "ismear": 0,
        "sigma": 0.2,
        "ispin": 2,
        "prec": "accurate",
        "nelm": 120,
        "nelmin": 2,
        "ediff": 1e-5,
        "maxmix": 40,
        "nsw": 0,
        "isif": 3,
        "lorbit": 11,
        "algo": "normal",
        "ldiag": True,
        "lreal": "auto",
        "lplane": True,
        "gamma": True,
        "isym": 0,
        "potim": 0.01,
        "pp": "PBE",
        "pp_version": "54",
    }


def test_fairchem_odac25_kpts_override(patch_nonmetallic_taskdoc):
    from quacc.recipes.vasp.fairchem import odac_static_job

    atoms = bulk("Si", cubic=True).repeat((2, 3, 10))
    output = odac_static_job(atoms, use_odac25_kpts=True)
    assert output["parameters"]["kpts"] == (4, 3, 1)
    output = odac_static_job(atoms, use_odac25_kpts=True, kpts=(2, 2, 2))
    assert output["parameters"]["kpts"] == (2, 2, 2)


@pytest.mark.skipif(not has_fairchem_oc, reason="fairchem not installed")
def test_fairchem_oc20(patch_nonmetallic_taskdoc):
    from quacc.recipes.vasp.fairchem import oc20_static_job

    atoms = bulk("Si")
    output = oc20_static_job(atoms)
    output["parameters"].pop("ncore", None)
    assert output["parameters"] == {
        "ibrion": 2,
        "nsw": 0,
        "isif": 0,
        "ispin": 1,
        "isym": 0,
        "lreal": "auto",
        "ediffg": -0.03,
        "symprec": 1e-10,
        "encut": 350.0,
        "laechg": False,
        "lwave": False,
        "gga": "RP",
        "pp": "PBE",
        "xc": "rpbe",
        "pp_version": "54",
        "kpts": (15, 15, 1),
    }


@pytest.mark.skipif(not has_fairchem_oc, reason="fairchem not installed")
@pytest.mark.parametrize("recipe", ["oc20_static_job", "oc25_static_job"])
def test_fairchem_oc_no_hardcoded_ncore(patch_nonmetallic_taskdoc, monkeypatch, recipe):
    from quacc.recipes.vasp import fairchem

    monkeypatch.setattr(
        "quacc.calculators.vasp.params.psutil.cpu_count", lambda logical=False: 1
    )
    output = getattr(fairchem, recipe)(bulk("Si"))
    assert "ncore" not in output["parameters"]


@pytest.mark.parametrize("override", [False, True])
@pytest.mark.parametrize("initial_magmoms", [None, [0.1, -4.2, 0.3], [0, 0, 0]])
@pytest.mark.parametrize(("element", "u"), [("Ni", 6.2), ("Co", 3.32), ("Si", 0)])
def test_fairchem_oc22(
    patch_nonmetallic_taskdoc, override, initial_magmoms, element, u
):
    from ase import Atoms
    from pymatgen.io.vasp import Incar
    from pymatgen.io.vasp.sets import MVLSlabSet

    from quacc.recipes.vasp.fairchem import oc22_static_job

    atoms = Atoms(
        f"O{element}O",
        positions=[[0, 0, 5], [2, 0, 5], [4, 0, 5]],
        cell=[8.2, 9.4, 20],
        pbc=True,
    )
    atoms.set_initial_magnetic_moments(initial_magmoms)
    calc_kwargs = (
        {"ediff": 1e-6, "ldipol": False, "magmom": [0.2, 3.1, 0.4]} if override else {}
    )
    default_magmom = (
        5 if element == "Co" else MVLSlabSet.CONFIG["INCAR"]["MAGMOM"].get(element, 0.6)
    )
    magmoms = calc_kwargs.get("magmom", initial_magmoms or [0.6, default_magmom, 0.6])
    output = oc22_static_job(atoms, **calc_kwargs)
    assert output["name"] == "OC22 Static"
    assert output["atoms"].get_chemical_symbols() == ["O", element, "O"]
    incar = Incar.from_file(Path(output["dir_name"]) / "INCAR.gz")
    assert incar["MAGMOM"] == [magmoms[0], magmoms[2], magmoms[1]]
    expected = {
        "gga": "pe",
        "encut": 500,
        "ediff": 1e-6 if override else 1e-4,
        "ispin": 2,
        "nsw": 0,
        "isif": 0,
        "isym": 0,
        "lasph": False,
        "lreal": False,
        "kpts": (4, 4, 1),
        "gamma": True,
        "pp_version": "54",
        "setups": {"O": "", element: "_pv" if element == "Ni" else ""},
        "ldipol": not override,
        "idipol": 3,
    }
    assert output["parameters"]["ldau"]
    assert output["parameters"].get("ldauu", [0, 0]) == [0, u]
    assert {key: output["parameters"][key] for key in expected} == expected
    assert output["parameters"]["dipol"] == pytest.approx([2 / 8.2, 0, 0.25])


def test_fairchem_oc22_clean_slab_and_later_batch(patch_nonmetallic_taskdoc):
    from ase import Atoms
    from pymatgen.io.vasp import Incar

    from quacc.recipes.vasp.fairchem import oc22_static_job

    def make_atoms():
        return Atoms(
            "OCoO",
            positions=[[0, 0, 5], [2, 0, 5], [4, 0, 5]],
            cell=[8.2, 9.4, 20],
            pbc=True,
        )

    # OC22 ran clean slabs without any dipole correction
    output = oc22_static_job(make_atoms(), use_dipole_correction=False)
    for key in ("ldipol", "idipol", "dipol"):
        assert key not in output["parameters"]
    assert output["parameters"]["lasph"] is False
    incar = Incar.from_file(Path(output["dir_name"]) / "INCAR.gz")
    assert incar["MAGMOM"] == [0.6, 0.6, 5]

    # The later OC22 batch used LASPH = True and Co at 0.6 uB
    output = oc22_static_job(make_atoms(), lasph=True, elemental_magmoms={"Co": 0.6})
    assert output["parameters"]["lasph"] is True
    assert output["parameters"]["ldipol"] is True
    incar = Incar.from_file(Path(output["dir_name"]) / "INCAR.gz")
    assert incar["MAGMOM"] == [0.6, 0.6, 0.6]


@pytest.mark.skipif(not has_fairchem_oc, reason="fairchem not installed")
@pytest.mark.parametrize(
    ("calc_kwargs", "ediff"), [({}, 1e-6), ({"ediff": 1e-4}, 1e-4)]
)
def test_fairchem_oc25(patch_nonmetallic_taskdoc, calc_kwargs, ediff):
    from quacc.recipes.vasp.fairchem import oc25_static_job

    output = oc25_static_job(bulk("Si"), **calc_kwargs)
    assert output["name"] == "OC25 Static"
    output["parameters"].pop("ncore", None)
    assert output["parameters"] == {
        "prec": "normal",
        "gga": "RP",
        "pp": "PBE",
        "xc": "rpbe",
        "ivdw": 11,
        "encut": 400,
        "ediff": ediff,
        "nelm": 100,
        "ismear": 0,
        "sigma": 0.1,
        "lcharg": True,
        "lwave": False,
        "isif": 0,
        "ispin": 1,
        "algo": "all",
        "idipol": 3,
        "ldipol": True,
        "lasph": True,
        "lreal": "auto",
        "dipol": [0.5, 0.5, 0.5],
        "amin": 0.01,
        "nsw": 0,
        "kpts": (15, 15, 1),
        "pp_version": "64",
        "setups": "recommended",
    }


def test_aqcat25(patch_nonmetallic_taskdoc):
    from quacc.recipes.vasp.aqcat import aqcat25_static_job

    atoms = bulk("Si")
    output = aqcat25_static_job(atoms)
    output["parameters"].pop("ncore")
    assert output["parameters"] == {
        "kpts": (15, 15, 1),
        "ibrion": 2,
        "nsw": 0,
        "isif": 0,
        "ispin": 1,
        "isym": 0,
        "algo": "normal",
        "ismear": 0,
        "sigma": 0.1,
        "ediffg": -0.03,
        "encut": 500.0,
        "prec": "accurate",
        "potim": 0.5,
        "nelm": 250,
        "lwave": False,
        "lvhar": False,
        "lcharg": False,
        "laechg": False,
        "lasph": False,
        "ediff": 1e-4,
        "symprec": 1e-10,
        "lreal": "auto",
        "gga": "RP",
        "pp": "PBE",
        "xc": "rpbe",
        "pp_version": "54",
    }

    output = aqcat25_static_job(atoms, kpts=(3, 2, 1))
    assert output["parameters"]["kpts"] == (3, 2, 1)


@pytest.mark.parametrize(
    ("cell", "expected"),
    [
        ([10, 16, 20], (4, 2, 1)),
        ([[8, 6, 0], [0, 12, 0], [0, 0, 20]], (5, 3, 1)),
        ([100, 100, 20], (1, 1, 1)),
    ],
)
def test_aqcat25_slab_kpoints(monkeypatch, cell, expected):
    from quacc.recipes.vasp.aqcat import aqcat25_static_job

    monkeypatch.setattr(
        "quacc.recipes.vasp.aqcat.run_and_summarize", mock_run_and_summarize
    )
    atoms = bulk("Si")
    atoms.set_cell(cell)
    assert aqcat25_static_job(atoms)["parameters"]["kpts"] == expected


def test_aqcat25_kspacing_override(monkeypatch, tmp_path):
    from quacc.calculators.vasp import Vasp
    from quacc.recipes.vasp.aqcat import aqcat25_static_job
    from quacc.utils.dicts import recursive_dict_merge

    def capture_calculator(atoms, calc_defaults, calc_swaps, **kwargs):
        return Vasp(atoms, **recursive_dict_merge(calc_defaults, calc_swaps))

    monkeypatch.setattr(
        "quacc.recipes.vasp.aqcat.run_and_summarize", capture_calculator
    )
    atoms = bulk("Si")
    calc = aqcat25_static_job(atoms, kspacing=0.2)
    assert calc.float_params["kspacing"] == 0.2
    # KSPACING in the INCAR takes precedence, so ASE writes no KPOINTS file.
    calc.write_kpoints(atoms=atoms, directory=tmp_path)
    assert not (tmp_path / "KPOINTS").exists()


def mock_run_and_summarize(atoms, *args, **kwargs):
    return {"parameters": kwargs["calc_defaults"]}


def test_aqcat25_subsets(monkeypatch):
    from quacc.recipes.vasp.aqcat import aqcat25_static_job

    monkeypatch.setattr(
        "quacc.recipes.vasp.aqcat.run_and_summarize", mock_run_and_summarize
    )
    atoms = bulk("Si")
    atoms.set_cell([10, 16, 8])
    slab = aqcat25_static_job(atoms)["parameters"]

    bulk_params = aqcat25_static_job(atoms, subset="bulk")["parameters"]
    assert bulk_params == slab | {
        "kpts": (4, 2, 5),
        "ibrion": 1,
        "isif": 7,
        "ediffg": 1e-5,
        "symprec": 1e-5,
        "lreal": False,
    }

    oc20_params = aqcat25_static_job(atoms, subset="oc20")["parameters"]
    assert oc20_params == {
        key: value for key, value in slab.items() if key not in ("prec", "nelm")
    } | {"encut": 350.0, "ismear": 1, "sigma": 0.2}

    with pytest.raises(ValueError, match="subset"):
        aqcat25_static_job(atoms, subset="molecule")


@pytest.mark.skipif(not has_fairchem_omat, reason="fairchem not installed")
def test_fairchem_omat_no_custodian(monkeypatch):
    from quacc.recipes.vasp.fairchem import omat_static_job

    monkeypatch.setattr(
        "quacc.recipes.vasp.fairchem.run_and_summarize", mock_run_and_summarize
    )
    assert omat_static_job(bulk("Si"))["parameters"]["use_custodian"] is False


def test_aqcat25_spin_polarized(monkeypatch):
    from ase import Atoms

    from quacc.recipes.vasp.aqcat import aqcat25_static_job

    monkeypatch.setattr(
        "quacc.recipes.vasp.aqcat.run_and_summarize", mock_run_and_summarize
    )

    atoms = Atoms("VCrMnFeCoNiCuMoRuWOsCeO", cell=[10, 10, 20])
    parameters = aqcat25_static_job(atoms)["parameters"]
    assert parameters["ispin"] == 2
    assert parameters["magmom"] == [
        5.0,
        5.0,
        5.0,
        5.0,
        5.0,
        5.0,
        1.73,
        5.0,
        2.2,
        5.0,
        2.2,
        5.0,
        0.0,
    ]

    parameters = aqcat25_static_job(bulk("Si"))["parameters"]
    assert parameters["ispin"] == 1
    assert "magmom" not in parameters


@pytest.mark.parametrize("with_results", [False, True])
@pytest.mark.parametrize(
    ("overrides", "expected"),
    [
        ({}, [5.0, 5.0, 0.0]),
        ({"magmom": [3.0, -3.0, 0.0]}, [3.0, -3.0, 0.0]),
        ({"magmom": None}, None),
        ({"ispin": 1}, [5.0, 5.0, 0.0]),
    ],
)
def test_aqcat25_magnetic_initialization(
    monkeypatch, with_results, overrides, expected
):
    from ase import Atoms
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.calculators.vasp.create_input import set_magmom

    from quacc.calculators.vasp import Vasp
    from quacc.recipes.vasp.aqcat import aqcat25_static_job
    from quacc.utils.dicts import recursive_dict_merge

    # Exercise real calculator initialization without launching VASP.
    def capture_calculator(atoms, calc_defaults, calc_swaps, **kwargs):
        return Vasp(atoms, **recursive_dict_merge(calc_defaults, calc_swaps))

    monkeypatch.setattr(
        "quacc.recipes.vasp.aqcat.run_and_summarize", capture_calculator
    )
    atoms = Atoms("Fe2O", cell=[10, 10, 20])
    atoms.set_initial_magnetic_moments([1.0, -1.0, 0.1])
    if with_results:
        atoms.calc = SinglePointCalculator(atoms, magmoms=[0.2, -0.2, 0.0])

    calc = aqcat25_static_job(atoms, **overrides)
    assert calc.list_float_params.get("magmom") == expected
    assert calc.int_params["ispin"] == overrides.get("ispin", 2)
    if expected is None:
        inherited = [0.2, -0.2, 0.0] if with_results else [1.0, -1.0, 0.1]
        np.testing.assert_array_equal(
            calc.input_atoms.get_initial_magnetic_moments(), inherited
        )
    elif calc.int_params["ispin"] == 2:
        # Verify the MAGMOM text ASE writes uses the explicit values, even
        # when quacc has copied different moments from a previous calculator.
        _, incar = set_magmom(
            2,
            True,
            calc.input_atoms,
            calc.list_float_params["magmom"],
            [0, 1, 2],
            False,
        )
        expected_line = (
            "1*3.0000 1*-3.0000 1*0.0000"
            if "magmom" in overrides
            else "2*5.0000 1*0.0000"
        )
        assert incar["magmom"] == expected_line


@pytest.mark.parametrize(
    ("symbols", "overrides", "expected", "ispin"),
    [
        ("Fe2O", {"elemental_magmoms": {"Fe": 3.0, "O": 0.5}}, [3.0, 3.0, 0.5], 2),
        ("Fe2O", {"elemental_magmoms": {"O": 0.5}}, [5.0, 5.0, 0.5], 2),
        (
            "Fe2O",
            {"elemental_magmoms": {"Fe": 3.0}, "magmom": [2.0, -2.0, 0.0]},
            [2.0, -2.0, 0.0],
            2,
        ),
        ("O2", {"elemental_magmoms": {"O": 0.5}}, [0.5, 0.5], 2),
        ("O2", {"elemental_magmoms": {"O": 0.5}, "ispin": 1}, [0.5, 0.5], 1),
        ("O2", {"elemental_magmoms": {"Fe": 3.0}}, None, 1),
    ],
)
def test_aqcat25_elemental_magmoms(monkeypatch, symbols, overrides, expected, ispin):
    from ase import Atoms
    from ase.calculators.singlepoint import SinglePointCalculator

    from quacc.calculators.vasp import Vasp
    from quacc.recipes.vasp.aqcat import aqcat25_static_job
    from quacc.utils.dicts import recursive_dict_merge

    def capture_calculator(atoms, calc_defaults, calc_swaps, **kwargs):
        return Vasp(atoms, **recursive_dict_merge(calc_defaults, calc_swaps))

    monkeypatch.setattr(
        "quacc.recipes.vasp.aqcat.run_and_summarize", capture_calculator
    )
    atoms = Atoms(symbols, cell=[10, 10, 20])
    atoms.calc = SinglePointCalculator(atoms, magmoms=[0.0] * len(atoms))
    calc = aqcat25_static_job(atoms, **overrides)
    assert calc.list_float_params.get("magmom") == expected
    assert calc.int_params["ispin"] == ispin


def test_md_job_nvt(monkeypatch):
    monkeypatch.setattr(
        "quacc.recipes.vasp.md.run_and_summarize", mock_run_and_summarize
    )

    atoms = bulk("Al")

    output = md_job(atoms, ensemble="NVT", temperature=300.0, timestep=1.0, nsteps=1000)

    parameters = output["parameters"]

    assert parameters["algo"] == "fast"
    assert parameters["ibrion"] == 0
    assert parameters["potim"] == 1.0
    assert parameters["nsw"] == 1000
    assert parameters["tebeg"] == 300.0
    assert parameters["mdalgo"] == 2
    assert parameters["smass"] == 0
    assert parameters["isif"] == 2


def test_md_job_npt(monkeypatch):
    monkeypatch.setattr(
        "quacc.recipes.vasp.md.run_and_summarize", mock_run_and_summarize
    )

    atoms = bulk("Al")

    output = md_job(atoms, ensemble="NPT", temperature=300.0, pressure=10.0)

    parameters = output["parameters"]

    assert parameters["algo"] == "fast"
    assert parameters["mdalgo"] == 3
    assert parameters["isif"] == 3
    assert parameters["pstress"] == 0.01
    assert parameters["langevin_gamma"] == [10.0]
    assert parameters["langevin_gamma_l"] == 1.0


def test_md_job_nve(monkeypatch):
    monkeypatch.setattr(
        "quacc.recipes.vasp.md.run_and_summarize", mock_run_and_summarize
    )

    atoms = bulk("Al")

    output = md_job(atoms, ensemble="NVE", temperature=300.0)

    parameters = output["parameters"]

    assert parameters["algo"] == "fast"
    assert parameters["mdalgo"] == 1
    assert parameters["andersen_prob"] == 0.0
    assert parameters["isif"] == 2


def test_md_job_algo(monkeypatch):
    from quacc.calculators.vasp import Vasp
    from quacc.utils.dicts import recursive_dict_merge

    def capture_calculator(atoms, preset, calc_defaults, calc_swaps, **kwargs):
        return Vasp(
            atoms, preset=preset, **recursive_dict_merge(calc_defaults, calc_swaps)
        )

    monkeypatch.setattr("quacc.recipes.vasp.md.run_and_summarize", capture_calculator)

    atoms = bulk("Al")

    # The recipe default takes precedence over the preset's ALGO
    calc = md_job(atoms, preset="DefaultSetMetaGGA")
    assert calc.string_params["algo"] == "fast"

    # A user-specified ALGO takes precedence over the recipe default
    calc = md_job(atoms, preset="DefaultSetMetaGGA", algo="all")
    assert calc.string_params["algo"] == "all"


def test_md_job_error():
    atoms = bulk("Al")

    with pytest.raises(ValueError, match="Unsupported ensemble"):
        md_job(atoms, ensemble="NNT")


def test_mp_relax_set_job(patch_nonmetallic_taskdoc):
    atoms = bulk("Ni") * (2, 1, 1)
    atoms[0].symbol = "O"
    del atoms.arrays["initial_magmoms"]

    output = mp_relax_set_job(atoms, ncore=1)

    assert output["parameters"] == {
        "algo": "fast",
        "ediff": 0.0001,
        "encut": 520,
        "gamma": True,
        "ibrion": 2,
        "isif": 3,
        "ismear": -5,
        "ispin": 2,
        "kpts": (5, 11, 11),
        "lasph": True,
        "ldau": True,
        "ldauj": [0, 0],
        "ldaul": [0, 2],
        "ldauprint": 1,
        "ldautype": 2,
        "ldauu": [0, 6.2],
        "lmaxmix": 4,
        "lorbit": 11,
        "lreal": "auto",
        "lwave": False,
        "magmom": [0.6, 5],
        "nelm": 100,
        "ncore": 1,
        "nsw": 0,
        "pp": "pbe",
        "pp_version": "MP",
        "prec": "accurate",
        "setups": {"Ni": "_pv", "O": ""},
        "sigma": 0.05,
    }
    assert output["name"] == "MP RelaxSet Static"


def test_mp_relax_set_job_original_potcars(patch_nonmetallic_taskdoc):
    atoms = bulk("Ni") * (2, 1, 1)
    atoms[0].symbol = "O"
    del atoms.arrays["initial_magmoms"]

    output = mp_relax_set_job(atoms, use_mp_potcars=False, ncore=1)
    reference = mp_relax_set_job(atoms, ncore=1)

    assert output["parameters"] == reference["parameters"] | {"pp_version": "original"}


@pytest.mark.skipif(not has_atomate2, reason="atomate2 not installed")
def test_matpes_fastpes_static_job_overrides(patch_metallic_taskdoc):
    output = fastpes_static_job(bulk("Al"), encut=500, kspacing=0.3)

    assert output["parameters"]["encut"] == 500
    assert output["parameters"]["kspacing"] == 0.3


def test_mp_relax_set_job_gamma_centered(patch_nonmetallic_taskdoc):
    from ase import Atoms

    # CsCl-type (simple cubic) cell with an all-even 8x8x8 mesh. pymatgen's
    # MPRelaxSet defaults to Monkhorst-Pack here, but the Materials Project
    # relaxations behind MPtrj used Gamma-centered grids (force_gamma=True).
    atoms = Atoms(
        "NiO", scaled_positions=[[0, 0, 0], [0.5, 0.5, 0.5]], cell=[3.0] * 3, pbc=True
    )
    output = mp_relax_set_job(atoms, ncore=1)
    assert output["parameters"]["kpts"] == (8, 8, 8)
    assert output["parameters"]["gamma"] is True


@pytest.mark.parametrize("run_prerelax", [True, False])
def test_qmof_copy_files(
    patch_nonmetallic_taskdoc, monkeypatch, tmp_path, run_prerelax
):
    from quacc.calculators.vasp import Vasp

    (tmp_path / "my_input").write_text("data")
    mocked_run = Vasp._run
    has_file = []

    def record_run(self, *args, **kwargs):
        has_file.append(Path(self.directory, "my_input").exists())
        return mocked_run(self, *args, **kwargs)

    monkeypatch.setattr(Vasp, "_run", record_run)

    qmof_relax_job(
        bulk("Si"),
        run_prerelax=run_prerelax,
        copy_files=[{"source": tmp_path, "filenames": "my_input"}],
    )

    # The user's files go to whichever step runs first
    assert has_file[0]
