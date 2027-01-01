from __future__ import annotations

import os
from copy import deepcopy
from io import StringIO
from logging import INFO, WARNING, getLogger
from pathlib import Path
from shutil import which
from types import SimpleNamespace

import numpy as np
import pytest
from ase.atoms import Atoms
from ase.build import bulk
from ase.calculators.singlepoint import SinglePointDFTCalculator
from ase.calculators.vasp import Vasp as Vasp_
from ase.constraints import FixAtoms
from ase.io import read
from pymatgen.io.vasp.sets import MP24RelaxSet, MPRelaxSet, MPScanRelaxSet

from quacc import change_settings, get_settings
from quacc.calculators.vasp import Vasp, presets
from quacc.calculators.vasp import vasp as vasp_module
from quacc.calculators.vasp.io import load_pymatgen_yaml, load_vasp_yaml_calc
from quacc.calculators.vasp.params import MPtoASEConverter, get_param_swaps
from quacc.schemas.prep import prep_next_run

FILE_DIR = Path(__file__).parent
PSEUDO_DIR = FILE_DIR / "fake_pseudos"
LOGGER = getLogger(__name__)
LOGGER.propagate = True


@pytest.fixture
def atoms_mag():
    return read(FILE_DIR / "OUTCAR_mag.gz")


@pytest.fixture
def atoms_nomag():
    return read(FILE_DIR / "OUTCAR_nomag.gz")


@pytest.fixture
def atoms_nospin():
    return read(FILE_DIR / "OUTCAR_nospin.gz")


def test_vanilla_vasp():
    atoms = bulk("Cu")
    calc = Vasp(atoms, incar_copilot_mode="off")
    assert calc.asdict() == Vasp_().asdict()

    atoms = bulk("Cu")
    calc = Vasp(atoms, use_custodian=False, incar_copilot_mode="off")
    assert calc.asdict() == Vasp_().asdict()

    atoms = bulk("Cu")
    calc = Vasp(atoms, use_custodian=False, kspacing=0.5, incar_copilot_mode="off")
    assert calc.parameters.get("gamma") is None
    assert calc.kpts is None

    atoms = bulk("Cu")
    calc = Vasp(atoms, encut=None, incar_copilot_mode="off")
    assert calc.asdict() == Vasp_().asdict()


@pytest.mark.parametrize("opt_kwargs", [{"kpts_opt": (4, 4, 4)}, {"kspacing_opt": 0.1}])
@pytest.mark.skipif(
    "kpts_opt" not in Vasp_().input_params,
    reason="Requires ASE KPOINTS_OPT support (ase/ase!4298)",
)
def test_optional_grid_uses_standard_binary(opt_kwargs):
    with change_settings({"VASP_CMD": "vasp_std", "VASP_GAMMA_CMD": "vasp_gam"}):
        calc = Vasp(bulk("Al"), kpts=(1, 1, 1), incar_copilot_mode="off", **opt_kwargs)
        assert "vasp_std" in calc.command
        assert "vasp_gam" not in calc.command


@pytest.mark.parametrize(
    "preset",
    [
        "DefaultSetGGA",
        "DefaultSetGGA.yaml",
        Path(presets.__file__).parent / "DefaultSetGGA.yaml",
        str(Path(presets.__file__).parent / "DefaultSetGGA.yaml"),
    ],
)
def test_presets_basic(preset):
    atoms = bulk("Co") * (2, 2, 1)
    atoms[-1].symbol = "Fe"

    calc = Vasp(atoms, preset=preset)
    atoms.calc = calc
    assert calc.xc.lower() == "pbe"
    assert calc.parameters["algo"] == "fast"
    assert calc.parameters["ediff"] == 1e-5
    assert calc.parameters["encut"] == 520


def test_preset_yaml_lookup(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    Path("DefaultSetGGA.yaml").write_text("inputs:\n  encut: 400\n")

    atoms = bulk("Cu")
    for preset in ("DefaultSetGGA", "DefaultSetGGA.yaml"):
        assert Vasp(atoms, preset=preset).parameters["encut"] == 520
    for preset in (str(tmp_path / "DefaultSetGGA.yaml"), Path("DefaultSetGGA.yaml")):
        assert Vasp(atoms, preset=preset).parameters["encut"] == 400
    with pytest.raises(FileNotFoundError, match=r"Available presets: .*DefaultSetGGA"):
        Vasp(atoms, preset="defaultsetgga")
    with pytest.raises(FileNotFoundError, match=r"missing\.yaml"):
        Vasp(atoms, preset=tmp_path / "missing.yaml")


def test_local_preset_with_named_setups(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    Path("MySetups.yml").write_text("inputs:\n  setups:\n    Cu: Cu_sv\n")
    Path("local").write_text("inputs:\n  setups: MySetups.yml\n")

    atoms = bulk("Cu")
    assert Vasp(atoms, preset="local").parameters["setups"] == {"Cu": "_sv"}
    calc = Vasp(atoms, preset="local", setups="setups_vasp_recommended_oct2026")
    assert calc.parameters["setups"]["Cu"] == "_pv"


def test_preset_null_pmg_kpts(tmp_path):
    atoms = bulk("Cu")
    parent = Path(presets.__file__).parent / "DefaultSetGGA.yaml"
    preset = tmp_path / "preset.yaml"

    preset.write_text(
        f"inputs:\n  pmg_kpts:\n    kppvol: null\n    kppa: 1000\nparent: {parent}\n"
    )
    assert Vasp(atoms, preset=preset).parameters["kpts"] == [10, 10, 10]

    preset.write_text(f"inputs:\n  pmg_kpts:\n    kppvol: null\nparent: {parent}\n")
    assert "kpts" not in Vasp(atoms, preset=preset).user_calc_params


def test_presets2():
    atoms = bulk("Co") * (2, 2, 1)
    atoms[-1].symbol = "Fe"
    calc = Vasp(
        atoms,
        xc="rpbe",
        preset="DefaultSetGGA",
        auto_dipole=True,
        pmg_kpts={"length_densities": [50, 50, 1]},
    )
    assert calc.xc.lower() == "rpbe"
    assert calc.parameters["algo"] == "fast"
    assert calc.parameters["ediff"] == 1e-5
    assert calc.parameters["encut"] == 520


def test_presets_mp():
    atoms = bulk("Co") * (2, 2, 1)
    atoms[-1].symbol = "Fe"
    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(MPScanRelaxSet())
    calc = Vasp(atoms, xc="scan", **parameters)
    assert calc.xc.lower() == "scan"
    assert calc.parameters["algo"].lower() == "all"
    assert calc.parameters["ediff"] == 1e-5


def test_isearch():
    atoms = bulk("Cu")
    calc = Vasp(atoms, algo="all")
    assert calc.parameters["isearch"] == 1

    calc = Vasp(atoms, algo="all", isearch=0)
    assert calc.parameters["isearch"] == 0

    calc = Vasp(atoms, algo="conjugate", isearch=1)
    assert calc.parameters["isearch"] == 1


def test_isearch_removed_without_algo_all(caplog):
    atoms = bulk("Cu")

    # The user-set ALGO is kept in standard mode, so the ISEARCH=1 that goes
    # with the ALGO=All recommendation should not be applied either
    with caplog.at_level(INFO):
        calc = Vasp(atoms, xc="m06l", algo="fast")
    assert calc.parameters["algo"] == "fast"
    assert "isearch" not in calc.parameters
    assert "ALGO was not changed from 'fast' to 'all'" in caplog.text
    assert "ISEARCH" not in caplog.text
    caplog.clear()

    # A user-set ISEARCH=1 has no effect without ALGO=All
    with caplog.at_level(INFO):
        calc = Vasp(atoms, isearch=1)
    assert "isearch" not in calc.parameters
    assert "ISEARCH was changed from 1 to None" in caplog.text
    assert "Reason: ISEARCH only applies when ALGO=All." in caplog.text
    caplog.clear()

    calc = Vasp(atoms, algo="fast", isearch=1)
    assert calc.parameters["algo"] == "fast"
    assert "isearch" not in calc.parameters

    # A critical swap away from ALGO=All also drops ISEARCH
    calc = Vasp(atoms, kpts=(2, 2, 1), ismear=-5, algo="all", isearch=1)
    assert calc.parameters["algo"] == "normal"
    assert "isearch" not in calc.parameters


def test_isearch_removed_aggressive():
    calc = Vasp(
        bulk("Cu"),
        kpts=(2, 2, 1),
        ismear=-5,
        algo="all",
        isearch=1,
        incar_copilot_mode="aggressive",
    )
    assert calc.parameters["algo"] == "normal"
    assert "isearch" not in calc.parameters


@pytest.mark.parametrize("mode", ["off", "critical"])
def test_isearch_kept_off_critical(mode):
    calc = Vasp(bulk("Cu"), algo="fast", isearch=1, incar_copilot_mode=mode)
    assert calc.parameters["isearch"] == 1


def test_gga_preset():
    params = {
        "algo": "fast",
        "ediff": 1e-05,
        "ediffg": -0.02,
        "efermi": "midgap",
        "encut": 520,
        "gamma": True,
        "gga": "PE",
        "gga_compat": False,
        "ibrion": 2,
        "ismear": 0,
        "ivdw": 12,
        "kpts": [12, 12, 12],
        "lasph": True,
        "lcharg": False,
        "lmaxmix": 4,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "nelm": 150,
        "nelmin": 3,
        "nsw": 100,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {
            "Ac": "",
            "Ag": "",
            "Al": "",
            "Am": "",
            "Ar": "",
            "As": "",
            "At": "",
            "Au": "",
            "B": "",
            "Ba": "_sv",
            "Be": "",
            "Bi": "_d",
            "Br": "",
            "C": "",
            "Ca": "_sv",
            "Cd": "",
            "Ce": "",
            "Cf": "",
            "Cl": "",
            "Cm": "",
            "Co": "",
            "Cr": "_pv",
            "Cs": "_sv",
            "Cu": "",
            "Dy": "_3",
            "Er": "_3",
            "Eu": "_3",
            "F": "",
            "Fe": "",
            "Fr": "_sv",
            "Ga": "_d",
            "Gd": "_3",
            "Ge": "_d",
            "H": "",
            "He": "",
            "Hf": "_pv",
            "Hg": "",
            "Ho": "_3",
            "I": "",
            "In": "_d",
            "Ir": "",
            "K": "_sv",
            "Kr": "",
            "La": "",
            "Li": "_sv",
            "Lu": "_3",
            "Mg": "",
            "Mn": "_pv",
            "Mo": "_sv",
            "N": "",
            "Na": "_pv",
            "Nb": "_sv",
            "Nd": "_3",
            "Ne": "",
            "Ni": "",
            "Np": "",
            "O": "",
            "Os": "",
            "P": "",
            "Pa": "",
            "Pb": "_d",
            "Pd": "",
            "Pm": "_3",
            "Po": "_d",
            "Pr": "_3",
            "Pt": "",
            "Pu": "",
            "Ra": "_sv",
            "Rb": "_sv",
            "Re": "",
            "Rh": "_pv",
            "Rn": "",
            "Ru": "_pv",
            "S": "",
            "Sb": "",
            "Sc": "_sv",
            "Se": "",
            "Si": "",
            "Sm": "_3",
            "Sn": "_d",
            "Sr": "_sv",
            "Ta": "_pv",
            "Tb": "_3",
            "Tc": "_pv",
            "Te": "",
            "Th": "",
            "Ti": "_sv",
            "Tl": "_d",
            "Tm": "_3",
            "U": "",
            "V": "_sv",
            "W": "_sv",
            "Xe": "",
            "Y": "_sv",
            "Yb": "_3",
            "Zn": "",
            "Zr": "_sv",
        },
        "sigma": 0.05,
        "xc": "pbe",
    }

    atoms = bulk("Cu")

    calc = Vasp(atoms, preset="DefaultSetGGA", nsw=100)
    calc.parameters.pop("ncore")
    assert calc.parameters == params


def test_metagga_preset():
    params = {
        "algo": "all",
        "ediff": 1e-05,
        "ediffg": -0.02,
        "efermi": "midgap",
        "encut": 520,
        "gamma": True,
        "gga_compat": False,
        "ibrion": 2,
        "isearch": 1,
        "ismear": 0,
        "ivdw": 13,
        "kpts": [12, 12, 12],
        "lasph": True,
        "lcharg": False,
        "lmaxmix": 4,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "metagga": "R2SCAN",
        "nelm": 150,
        "nelmin": 3,
        "nsw": 100,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {
            "Ac": "",
            "Ag": "",
            "Al": "",
            "Am": "",
            "Ar": "",
            "As": "",
            "At": "",
            "Au": "",
            "B": "",
            "Ba": "_sv",
            "Be": "",
            "Bi": "_d",
            "Br": "",
            "C": "",
            "Ca": "_sv",
            "Cd": "",
            "Ce": "",
            "Cf": "",
            "Cl": "",
            "Cm": "",
            "Co": "",
            "Cr": "_pv",
            "Cs": "_sv",
            "Cu": "",
            "Dy": "_3",
            "Er": "_3",
            "Eu": "_3",
            "F": "",
            "Fe": "",
            "Fr": "_sv",
            "Ga": "_d",
            "Gd": "_3",
            "Ge": "_d",
            "H": "",
            "He": "",
            "Hf": "_pv",
            "Hg": "",
            "Ho": "_3",
            "I": "",
            "In": "_d",
            "Ir": "",
            "K": "_sv",
            "Kr": "",
            "La": "",
            "Li": "_sv",
            "Lu": "_3",
            "Mg": "",
            "Mn": "_pv",
            "Mo": "_sv",
            "N": "",
            "Na": "_pv",
            "Nb": "_sv",
            "Nd": "_3",
            "Ne": "",
            "Ni": "",
            "Np": "",
            "O": "",
            "Os": "",
            "P": "",
            "Pa": "",
            "Pb": "_d",
            "Pd": "",
            "Pm": "_3",
            "Po": "_d",
            "Pr": "_3",
            "Pt": "",
            "Pu": "",
            "Ra": "_sv",
            "Rb": "_sv",
            "Re": "",
            "Rh": "_pv",
            "Rn": "",
            "Ru": "_pv",
            "S": "",
            "Sb": "",
            "Sc": "_sv",
            "Se": "",
            "Si": "",
            "Sm": "_3",
            "Sn": "_d",
            "Sr": "_sv",
            "Ta": "_pv",
            "Tb": "_3",
            "Tc": "_pv",
            "Te": "",
            "Th": "",
            "Ti": "_sv",
            "Tl": "_d",
            "Tm": "_3",
            "U": "",
            "V": "_sv",
            "W": "_sv",
            "Xe": "",
            "Y": "_sv",
            "Yb": "_3",
            "Zn": "",
            "Zr": "_sv",
        },
        "sigma": 0.05,
        "xc": "r2scan",
        "vdw_s6": 1.0,
        "vdw_s8": 0.60187490,
        "vdw_a1": 0.51559235,
        "vdw_a2": 5.77342911,
    }

    atoms = bulk("Cu")

    calc = Vasp(atoms, preset="DefaultSetMetaGGA", nsw=100)
    calc.parameters.pop("ncore")
    assert calc.parameters == params


def test_hybrid_preset():
    params = {
        "algo": "normal",
        "ediff": 1e-05,
        "ediffg": -0.02,
        "efermi": "midgap",
        "encut": 520,
        "gamma": True,
        "gga": "PE",
        "gga_compat": False,
        "hfscreen": 0.2,
        "ibrion": 2,
        "ismear": 0,
        "ivdw": 12,
        "kpts": [12, 12, 12],
        "lasph": True,
        "lcharg": False,
        "lhfcalc": True,
        "lmaxmix": 4,
        "lorbit": 11,
        "lreal": False,
        "lwave": False,
        "nelm": 150,
        "nelmin": 3,
        "nsw": 100,
        "pp": "PBE",
        "pp_version": "64",
        "prec": "accurate",
        "setups": {
            "Ac": "",
            "Ag": "",
            "Al": "",
            "Am": "",
            "Ar": "",
            "As": "",
            "At": "",
            "Au": "",
            "B": "",
            "Ba": "_sv",
            "Be": "",
            "Bi": "_d",
            "Br": "",
            "C": "",
            "Ca": "_sv",
            "Cd": "",
            "Ce": "",
            "Cf": "",
            "Cl": "",
            "Cm": "",
            "Co": "",
            "Cr": "_pv",
            "Cs": "_sv",
            "Cu": "",
            "Dy": "_3",
            "Er": "_3",
            "Eu": "_3",
            "F": "",
            "Fe": "",
            "Fr": "_sv",
            "Ga": "_d",
            "Gd": "_3",
            "Ge": "_d",
            "H": "",
            "He": "",
            "Hf": "_pv",
            "Hg": "",
            "Ho": "_3",
            "I": "",
            "In": "_d",
            "Ir": "",
            "K": "_sv",
            "Kr": "",
            "La": "",
            "Li": "_sv",
            "Lu": "_3",
            "Mg": "",
            "Mn": "_pv",
            "Mo": "_sv",
            "N": "",
            "Na": "_pv",
            "Nb": "_sv",
            "Nd": "_3",
            "Ne": "",
            "Ni": "",
            "Np": "",
            "O": "",
            "Os": "",
            "P": "",
            "Pa": "",
            "Pb": "_d",
            "Pd": "",
            "Pm": "_3",
            "Po": "_d",
            "Pr": "_3",
            "Pt": "",
            "Pu": "",
            "Ra": "_sv",
            "Rb": "_sv",
            "Re": "",
            "Rh": "_pv",
            "Rn": "",
            "Ru": "_pv",
            "S": "",
            "Sb": "",
            "Sc": "_sv",
            "Se": "",
            "Si": "",
            "Sm": "_3",
            "Sn": "_d",
            "Sr": "_sv",
            "Ta": "_pv",
            "Tb": "_3",
            "Tc": "_pv",
            "Te": "",
            "Th": "",
            "Ti": "_sv",
            "Tl": "_d",
            "Tm": "_3",
            "U": "",
            "V": "_sv",
            "W": "_sv",
            "Xe": "",
            "Y": "_sv",
            "Yb": "_3",
            "Zn": "",
            "Zr": "_sv",
        },
        "sigma": 0.05,
        "vdw_a1": 0.383,
        "vdw_a2": 5.685,
        "vdw_s6": 1.0,
        "vdw_s8": 2.31,
        "xc": "hse06",
    }

    atoms = bulk("Cu")

    calc = Vasp(atoms, preset="DefaultSetHybrid", nsw=100)
    calc.parameters.pop("ncore")
    assert calc.parameters == params


def test_lmaxmix():
    atoms = bulk("Cu")
    calc = Vasp(atoms)
    assert calc.parameters["lmaxmix"] == 4

    atoms = bulk("Ce")
    calc = Vasp(atoms)
    assert calc.parameters["lmaxmix"] == 6

    atoms = bulk("Cu") * (2, 2, 2)
    atoms[-1].symbol = "Ce"
    calc = Vasp(atoms)
    assert calc.parameters["lmaxmix"] == 6


def test_li_sv(caplog):
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].symbol = "Li"
    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2, encut=1000, setups={"Li": "Li_sv"})
    assert "Pulay" not in caplog.text


def test_li_sv2(caplog):
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].symbol = "Li"
    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2, encut=400, setups={"Li": "Li_sv"})
    assert "Pulay" in caplog.text


def test_li_sv3(caplog):
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].symbol = "Li"
    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2, setups={"Li": "Li_sv"})
    assert "Pulay" in caplog.text


def test_li_sv4(caplog):
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].symbol = "Li"
    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2, preset="DefaultSetGGA")
    assert "Pulay" in caplog.text


def test_li_sv5(caplog):
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].symbol = "Li"
    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2, setups={"Li": ""})
    assert "Pulay" in caplog.text


def test_he(caplog):
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].symbol = "He"
    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2, encut=1000)
    assert "Pulay" not in caplog.text


def test_he2(caplog):
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].symbol = "He"
    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2, encut=400)
    assert "Pulay" in caplog.text


def test_he3(caplog):
    atoms = bulk("Cu") * (2, 2, 2)
    atoms[0].symbol = "He"
    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2)
    assert "Pulay" in caplog.text


def test_no_encut(caplog):
    atoms = bulk("Cu")
    with caplog.at_level(WARNING):
        Vasp(atoms)
    assert "Pulay" not in caplog.text


def test_no_encut2(caplog):
    atoms = bulk("Cu")

    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2)
    assert "Pulay" in caplog.text


def test_no_encut3(caplog):
    atoms = bulk("Cu")

    with caplog.at_level(WARNING):
        Vasp(atoms, isif=3, nsw=2, encut=30000)
    assert "Pulay" not in caplog.text


def test_autodipole(tmp_path):
    atoms = bulk("Cu")
    com = atoms.get_center_of_mass(scaled=True)
    calc = Vasp(atoms, auto_dipole=True)
    assert calc.parameters["ldipol"] is True
    assert calc.parameters["idipol"] == 3
    assert np.array_equal(calc.parameters["dipol"], com)

    calc = Vasp(atoms, auto_dipole=True, idipol=2)
    assert calc.parameters["ldipol"] is True
    assert calc.parameters["idipol"] == 2
    assert np.array_equal(calc.parameters["dipol"], com)

    preset = tmp_path / "AutoDipoleSet.yaml"
    preset.write_text("inputs:\n  auto_dipole: true\n")
    calc = Vasp(atoms, preset=preset)
    assert calc.parameters["ldipol"] is True
    assert calc.parameters["idipol"] == 3
    assert np.array_equal(calc.parameters["dipol"], com)

    calc = Vasp(
        atoms,
        preset="DefaultSetGGA",
        auto_dipole=True,
        pmg_kpts={"length_densities": [50, 50, 1]},
    )
    assert calc.parameters["ldipol"] is True
    assert calc.parameters["idipol"] == 3
    assert np.array_equal(calc.parameters["dipol"], com)

    calc = Vasp(
        atoms,
        preset="DefaultSetGGA",
        auto_dipole=True,
        pmg_kpts={"length_densities": [50, 50, 1]},
        idipol=2,
    )
    assert calc.parameters["ldipol"] is True
    assert calc.parameters["idipol"] == 2
    assert np.array_equal(calc.parameters["dipol"], com)

    calc = Vasp(
        atoms,
        auto_dipole=False,
        preset="DefaultSetGGA",
        pmg_kpts={"length_densities": [50, 50, 1]},
        idipol=2,
    )
    assert calc.parameters.get("ldipol") is None
    assert calc.parameters["idipol"] == 2
    assert calc.parameters.get("dipol") is None

    calc = Vasp(
        atoms,
        auto_dipole=False,
        preset="DefaultSetGGA",
        pmg_kpts={"length_densities": [50, 50, 1]},
        idipol=2,
    )
    assert calc.parameters.get("ldipol") is None
    assert calc.parameters["idipol"] == 2
    assert calc.parameters.get("dipol") is None

    calc = Vasp(atoms, lsorbit=True)
    assert calc.parameters["lsorbit"] is True
    assert calc.parameters["isym"] == -1


def test_kspacing():
    atoms = bulk("Cu")
    calc = Vasp(atoms, kspacing=0.1, ismear=-5)
    assert calc.parameters["ismear"] == -5

    calc = Vasp(atoms, kspacing=100, ismear=-5)
    assert calc.parameters["ismear"] == 0

    calc = Vasp(atoms, kspacing=0.1, preset="DefaultSetGGA")
    assert calc.parameters["kspacing"] == 0.1
    assert calc.kpts is None

    calc = Vasp(atoms, kspacing=0.1, gamma=True)
    assert calc.parameters["kspacing"] == 0.1
    assert calc.parameters.get("gamma") is None
    assert calc.kpts is None

    calc = Vasp(atoms, kpts=[1, 1, 1], kgamma=True)
    assert calc.parameters.get("kgamma") is None


@pytest.mark.parametrize("mode", ["standard", "aggressive"])
def test_kspacing_gamma_no_copilot_warning(caplog, mode):
    with change_settings({"VASP_INCAR_COPILOT_MODE": mode}), caplog.at_level(INFO):
        calc = Vasp(bulk("Cu"), kspacing=0.1, gamma=True)
    assert calc.parameters.get("gamma") is None
    assert calc.kpts is None
    assert "GAMMA was" not in caplog.text
    assert "KPTS was" not in caplog.text


def test_kspacing_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")
        calc = Vasp(atoms, kspacing=0.1, ismear=-5)
        assert calc.parameters["ismear"] == -5

        calc = Vasp(atoms, kspacing=100, ismear=-5)
        assert calc.parameters["ismear"] == 0


def test_tetrahedron_gamma_centered(caplog):
    atoms = bulk("Si")

    # Even Monkhorst-Pack meshes are switched to Gamma-centered
    for ismear in (-4, -5, -14, -15):
        calc = Vasp(atoms, ismear=ismear, kpts=(4, 4, 4))
        assert calc.parameters["gamma"] is True

    # Odd meshes are already Gamma-centered, and other smearing is left alone
    calc = Vasp(atoms, ismear=-5, kpts=(5, 5, 5))
    assert calc.parameters.get("gamma") is None

    calc = Vasp(atoms, ismear=0, kpts=(4, 4, 4))
    assert calc.parameters.get("gamma") is None

    # Too few k-points for tetrahedron smearing
    calc = Vasp(atoms, ismear=-5, kpts=(2, 1, 1))
    assert calc.parameters["ismear"] == 0
    assert calc.parameters.get("gamma") is None

    # A user-set gamma=False is kept in standard mode, with a warning
    with caplog.at_level(WARNING):
        calc = Vasp(atoms, ismear=-5, kpts=(4, 4, 4), gamma=False)
    assert calc.parameters["gamma"] is False
    assert "GAMMA was not changed from False to True" in caplog.text
    assert "Gamma-centered k-point mesh is recommended" in caplog.text

    calc = Vasp(
        atoms, ismear=-5, kpts=(4, 4, 4), gamma=False, incar_copilot_mode="aggressive"
    )
    assert calc.parameters["gamma"] is True

    # KSPACING uses KGAMMA, which defaults to .TRUE. in VASP
    calc = Vasp(atoms, ismear=-5, kspacing=0.4)
    assert calc.parameters.get("kgamma") is None

    calc = Vasp(
        atoms, ismear=-5, kspacing=0.4, kgamma=False, incar_copilot_mode="aggressive"
    )
    assert calc.parameters["kgamma"] is True

    calc = Vasp(
        atoms, ismear=-5, kspacing=0.3, kgamma=False, incar_copilot_mode="aggressive"
    )
    assert calc.parameters["kgamma"] is False


def test_kspacing_mesh_checks():
    # In a 20 Å cubic cell, KSPACING = 0.4 gives a 1x1x1 mesh even though it is
    # below 0.5, whereas KSPACING = 0.1 gives a 4x4x4 mesh
    atoms = Atoms("Cu", cell=[20, 20, 20], pbc=True)

    calc = Vasp(atoms, kspacing=0.4, ismear=-5)
    assert calc.parameters["ismear"] == 0

    calc = Vasp(atoms, kspacing=0.1, ismear=-5)
    assert calc.parameters["ismear"] == -5

    calc = Vasp(atoms, kspacing=0.4, kpar=4)
    assert calc.parameters["kpar"] == 1

    calc = Vasp(atoms, kspacing=0.1, kpar=4)
    assert calc.parameters["kpar"] == 4


def test_magmoms(atoms_mag, atoms_nomag, atoms_nospin):
    atoms = bulk("Mg")
    calc = Vasp(atoms)
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is False

    atoms = bulk("Mg")
    atoms.set_initial_magnetic_moments([3.14] * len(atoms))
    calc = Vasp(atoms)
    atoms.calc = calc
    assert atoms.get_initial_magnetic_moments().tolist() == [3.14] * len(atoms)

    atoms = bulk("Cu") * (2, 2, 1)
    atoms[-1].symbol = "Fe"
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.get_chemical_symbols() == ["Cu", "Cu", "Cu", "Fe"]
    assert atoms.get_initial_magnetic_moments().tolist() == [2.0] * (len(atoms) - 1) + [
        5.0
    ]

    atoms = bulk("Zn") * (2, 2, 1)
    atoms[-1].symbol = "Fe"
    calc = Vasp(atoms, preset="DefaultSetGGA", preset_mag_default=2.5)
    atoms.calc = calc
    assert atoms.get_initial_magnetic_moments().tolist() == [2.5] * (len(atoms) - 1) + [
        5.0
    ]

    atoms = bulk("Eu") * (2, 2, 1)
    atoms[-1].symbol = "Fe"
    calc = Vasp(
        atoms,
        preset="DefaultSetGGA",
        auto_dipole=True,
        pmg_kpts={"length_densities": [50, 50, 1]},
    )
    atoms.calc = calc
    assert atoms.get_initial_magnetic_moments().tolist() == [7.0] * (len(atoms) - 1) + [
        5.0
    ]

    atoms = bulk("Cu") * (2, 2, 1)
    atoms[-1].symbol = "Fe"
    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(MPScanRelaxSet())
    calc = Vasp(atoms, **parameters)
    atoms.calc = calc
    assert atoms.get_chemical_symbols() == ["Cu", "Cu", "Cu", "Fe"]
    assert calc.parameters["magmom"] == [0.6, 0.6, 0.6, 5.0]

    atoms = bulk("Cu") * (2, 2, 1)
    atoms[-1].symbol = "Fe"
    atoms.set_initial_magnetic_moments([3.14] * (len(atoms) - 1) + [1.0])
    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(MPScanRelaxSet())
    calc = Vasp(atoms, **parameters)
    atoms.calc = calc
    assert atoms.get_initial_magnetic_moments().tolist() == [3.14] * (
        len(atoms) - 1
    ) + [1.0]

    atoms = bulk("Co") * (2, 2, 1)
    atoms[-1].symbol = "Fe"
    atoms.set_initial_magnetic_moments([0.0] * len(atoms))
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = deepcopy(atoms_mag)
    mags = atoms.get_magnetic_moments()
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.array_equal(atoms.get_initial_magnetic_moments(), mags) is True

    atoms = deepcopy(atoms_mag)
    calc = Vasp(atoms, preset="DefaultSetGGA", mag_cutoff=2.0)
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = deepcopy(atoms_mag)
    assert atoms.get_magnetic_moments()[0] == 0.468
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.get_initial_magnetic_moments()[0] == 0.468

    atoms = deepcopy(atoms_nomag)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0)
    atoms.calc.results = {"energy": -1.0}  # mock calculation run
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is True
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = deepcopy(atoms_nomag)
    calc = SinglePointDFTCalculator(atoms, magmoms=[0.0] * len(atoms))
    atoms.calc = calc
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = deepcopy(atoms_nomag)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is True
    assert np.all(atoms.get_initial_magnetic_moments() == 0)
    atoms.calc.results = {"magmoms": [0.0] * len(atoms)}
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = deepcopy(atoms_nomag)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is True
    assert np.all(atoms.get_initial_magnetic_moments() == 0)
    atoms.calc.results = {"magmoms": [1.0] * len(atoms)}
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 1.0)

    atoms = deepcopy(atoms_nospin)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is True
    assert np.all(atoms.get_initial_magnetic_moments() == 0)
    atoms.calc.results = {"magmoms": [1.0] * len(atoms)}
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 1.0)

    atoms = bulk("Cu")
    calc = Vasp(atoms, preset="DefaultSetGGA", copy_magmoms=False)
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 2.0)
    atoms.calc.results = {"magmoms": [3.0] * len(atoms)}
    calc = Vasp(atoms, preset="DefaultSetGGA", copy_magmoms=False)
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 2.0)

    atoms = bulk("Mg")
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0.5)
    atoms.calc.results = {"magmoms": [0.0] * len(atoms)}
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = bulk("Mg")
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0.5)
    atoms.calc.results = {"magmoms": [-0.01] * len(atoms)}
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = bulk("Mg")
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == 0.5)
    atoms.calc.results = {"magmoms": [-5] * len(atoms)}
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert np.all(atoms.get_initial_magnetic_moments() == -5)


def test_magmoms_unrun_calc():
    # A calculator that is attached but has not been run (e.g. to look up
    # NELECT) should not wipe the user's initial magmoms
    atoms = bulk("Mg")
    atoms.set_initial_magnetic_moments([3.14] * len(atoms))
    Vasp_(atoms=atoms)
    assert atoms.calc.results == {}
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.get_initial_magnetic_moments().tolist() == [3.14] * len(atoms)


def test_prep_magmoms2(atoms_mag, atoms_nomag, atoms_nospin):
    atoms = deepcopy(atoms_mag)
    mags = atoms.get_magnetic_moments()
    atoms = prep_next_run(atoms, move_magmoms=True)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is True
    assert atoms.get_initial_magnetic_moments().tolist() == mags.tolist()

    atoms = deepcopy(atoms_nomag)
    atoms = prep_next_run(atoms, move_magmoms=True)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is True
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = deepcopy(atoms_nospin)
    atoms = prep_next_run(atoms, move_magmoms=True)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is True
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = deepcopy(atoms_mag)
    atoms = prep_next_run(atoms, move_magmoms=True)
    calc = Vasp(atoms, preset="DefaultSetGGA", mag_cutoff=10.0)
    atoms.calc = calc
    assert atoms.has("initial_magmoms") is True
    assert np.all(atoms.get_initial_magnetic_moments() == 0)

    atoms = bulk("Mg")
    calc = Vasp(atoms)
    atoms.calc = calc
    atoms.calc.results = {"energy": -1.0, "magmoms": [0.0] * len(atoms)}
    atoms = prep_next_run(atoms, move_magmoms=True)
    atoms *= (2, 2, 2)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    np.all(atoms.get_initial_magnetic_moments() == 0.0)

    atoms = bulk("Mg")
    calc = Vasp(atoms)
    atoms.calc = calc
    atoms.calc.results = {"energy": -1.0, "magmoms": [-0.02] * len(atoms)}
    atoms = prep_next_run(atoms, move_magmoms=True)
    atoms *= (2, 2, 2)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    np.all(atoms.get_initial_magnetic_moments() == 0.0)

    atoms = bulk("Mg")
    calc = Vasp(atoms)
    atoms.calc = calc
    atoms.calc.results = {"energy": -1.0}
    atoms = prep_next_run(atoms, move_magmoms=True)
    atoms *= (2, 2, 2)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    np.all(atoms.get_initial_magnetic_moments() == 0.0)

    atoms = bulk("Mg")
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    atoms.calc.results = {"energy": -1.0, "magmoms": [3.14] * len(atoms)}
    atoms = prep_next_run(atoms, move_magmoms=True)
    atoms *= (2, 2, 2)
    calc = Vasp(atoms, preset="DefaultSetGGA")
    atoms.calc = calc
    np.all(atoms.get_initial_magnetic_moments() == 3.14)


def test_unused_flags():
    atoms = bulk("Cu")
    calc = Vasp(atoms, preset="DefaultSetGGA", potim=1.5, nsw=0)
    assert calc.parameters["nsw"] == 0
    assert calc.parameters.get("ediffg") is None
    assert calc.parameters.get("isif") is None
    assert calc.parameters.get("potim") is None

    calc = Vasp(atoms, ldau=False, ldauprint=2)
    assert calc.parameters.get("ldauprint") is None
    assert calc.parameters.get("ldau") is None


def test_lasph():
    atoms = bulk("Cu")

    calc = Vasp(atoms, xc="rpbe")
    assert calc.parameters.get("lasph") is None

    calc = Vasp(atoms, xc="m06l")
    assert calc.parameters["lasph"] is True

    calc = Vasp(atoms, xc="m06l", lasph=False)
    assert calc.parameters["lasph"] is False

    calc = Vasp(atoms, xc="hse06")
    assert calc.parameters["lasph"] is True

    calc = Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}})
    assert calc.parameters["lasph"] is True


def test_lasph_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")

        calc = Vasp(atoms, xc="rpbe")
        assert calc.parameters.get("lasph") is None

        calc = Vasp(atoms, xc="m06l")
        assert calc.parameters["lasph"] is True

        calc = Vasp(atoms, xc="m06l", lasph=False)
        assert calc.parameters["lasph"] is True

        calc = Vasp(atoms, xc="hse06")
        assert calc.parameters["lasph"] is True

        calc = Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}})
        assert calc.parameters["lasph"] is True


def test_algo():
    atoms = bulk("Cu")

    calc = Vasp(atoms, xc="rpbe")
    assert calc.parameters.get("algo") is None

    calc = Vasp(atoms, xc="m06l")
    assert calc.parameters["algo"] == "all"

    calc = Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}})
    assert calc.parameters["algo"] == "all"
    assert calc.parameters["isearch"] == 1

    calc = Vasp(atoms, ldau=True, ldauu=[5], ldaul=[2], ldauj=[0])
    assert calc.parameters["algo"] == "all"
    assert calc.parameters["isearch"] == 1

    calc = Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}}, algo="conjugate")
    assert calc.parameters["algo"] == "conjugate"

    calc = Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}}, algo="fast")
    assert calc.parameters["algo"] == "fast"


def test_algo_dftu_warning(caplog):
    atoms = bulk("Cu")
    with caplog.at_level(WARNING):
        Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}}, algo="fast")
    assert "ALGO was not changed from 'fast' to 'all'" in caplog.text
    assert (
        "Reason: ALGO=All is recommended for DFT+U and meta-GGA calculations."
        in caplog.text
    )


@pytest.mark.parametrize("mode", ["critical", "standard", "aggressive"])
@pytest.mark.parametrize(
    "algo",
    ["all", "conjugate", "damped", "normal", "none", "eigenval", "exact", "evgw0"],
)
def test_hybrid_supported_algos(algo, mode):
    calc = Vasp(bulk("Cu"), xc="hse06", algo=algo, incar_copilot_mode=mode)
    assert calc.parameters["algo"] == algo


@pytest.mark.parametrize("mode", ["critical", "standard", "aggressive"])
@pytest.mark.parametrize("algo", ["fast", "veryfast"])
def test_hybrid_unsupported_algos_default_to_normal(algo, mode):
    calc = Vasp(bulk("Cu"), xc="hse06", algo=algo, incar_copilot_mode=mode)
    assert calc.parameters["algo"] == "normal"


def test_algo_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")

        calc = Vasp(atoms, xc="rpbe")
        assert calc.parameters.get("algo") is None

        calc = Vasp(atoms, xc="m06l")
        assert calc.parameters["algo"] == "all"

        calc = Vasp(atoms, xc="m06l", algo="fast")
        assert calc.parameters["algo"] == "all"

        calc = Vasp(atoms, xc="m06l", algo="conjugate")
        assert calc.parameters["algo"] == "conjugate"

        calc = Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}}, algo="fast")
        assert calc.parameters["algo"] == "all"
        assert calc.parameters["isearch"] == 1

        for algo in ("all", "conjugate", "damped", "normal"):
            calc = Vasp(atoms, xc="hse06", algo=algo)
            assert calc.parameters["algo"] == algo

        for algo in ("fast", "veryfast"):
            calc = Vasp(atoms, xc="hse06", algo=algo)
            assert calc.parameters["algo"] == "normal"


def test_kpar():
    atoms = bulk("Cu")

    calc = Vasp(atoms, kpts=[2, 2, 1], kpar=4)
    assert calc.parameters["kpar"] == 4

    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        calc = Vasp(atoms, kpts=[2, 2, 1], kpar=4)
        assert calc.parameters["kpar"] == 4

        calc = Vasp(atoms, kpar=4)
        assert calc.parameters["kpar"] == 1


@pytest.mark.parametrize("mode", ["critical", "standard", "aggressive"])
def test_kpar_explicit_kpts(mode):
    # Line mode writes an explicit list of k-points, which must be counted
    # rather than multiplied together
    calc = Vasp(
        bulk("Si"), pmg_kpts={"line_density": 20}, kpar=4, incar_copilot_mode=mode
    )
    assert len(calc.kpts) > 4
    assert calc.parameters["kpar"] == 4

    calc = Vasp(
        bulk("Si"),
        kpts=[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        reciprocal=True,
        kpar=4,
        incar_copilot_mode=mode,
    )
    assert calc.parameters["kpar"] == 1


def test_kpar_band_path_kpts():
    # The number of k-points along a band path is unknown, so KPAR is left alone
    calc = Vasp(bulk("Si"), kpts={"path": "GX", "npoints": 10}, kpar=4)
    assert calc.parameters["kpar"] == 4


def test_isym_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")

        calc = Vasp(atoms, isym=2)
        assert calc.parameters["isym"] == 2

        calc = Vasp(atoms, isym=0)
        assert calc.parameters["isym"] == 0

        calc = Vasp(atoms, xc="hse06", isym=2)
        assert calc.parameters["isym"] == 3

        calc = Vasp(atoms, isym=2, nsw=100)
        assert calc.parameters["isym"] == 2

        calc = Vasp(atoms, xc="hse06", isym=2, nsw=100)
        assert calc.parameters["isym"] == 3

        calc = Vasp(atoms, xc="hse06", isym=1)
        assert calc.parameters["isym"] == 3

        # Symmetry that is switched off (e.g. ISYM = 0 for MD) is left alone
        calc = Vasp(atoms, xc="hse06", isym=0, ibrion=0, nsw=100)
        assert calc.parameters["isym"] == 0

        calc = Vasp(atoms, xc="hse06", isym=-1)
        assert calc.parameters["isym"] == -1


def test_isym_hybrid_md_no_warning(caplog):
    with caplog.at_level(INFO):
        Vasp(bulk("Cu"), xc="hse06", isym=0, ibrion=0, nsw=100)
    assert "ISYM" not in caplog.text


def test_ncore_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")

        atoms *= (2, 2, 2)
        calc = Vasp(atoms, ncore=4)
        assert calc.parameters["ncore"] == 4


@pytest.mark.parametrize("mode", ["critical", "standard", "aggressive"])
def test_tetrahedron_too_few_kpts_sets_sigma(mode):
    atoms = bulk("Si")

    calc = Vasp(atoms, ismear=-5, kpts=(1, 1, 1), incar_copilot_mode=mode)
    assert calc.parameters["ismear"] == 0
    assert calc.parameters["sigma"] == 0.05

    calc = Vasp(atoms, ismear=-5, sigma=0.2, kpts=(1, 1, 1), incar_copilot_mode=mode)
    assert calc.parameters["ismear"] == 0
    assert calc.parameters["sigma"] == 0.05

    calc = Vasp(atoms, ismear=-5, sigma=0.01, kpts=(1, 1, 1), incar_copilot_mode=mode)
    assert calc.parameters["ismear"] == 0
    assert calc.parameters["sigma"] == 0.01


def test_ismear_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")

        calc = Vasp(atoms, nsw=10)
        assert calc.parameters.get("ismear") is None

        calc = Vasp(atoms, ismear=-5, nsw=10)
        assert calc.parameters["ismear"] == 1
        assert calc.parameters["sigma"] == 0.1

        calc = Vasp(atoms, ismear=-5, nsw=0)
        assert calc.parameters["ismear"] == 0

        calc = Vasp(atoms, kpts=(10, 10, 10), ismear=-5, nsw=0)
        assert calc.parameters["ismear"] == -5

        calc = Vasp(atoms, ismear=0, nsw=10)
        assert calc.parameters["ismear"] == 0

        calc = Vasp(atoms, nsw=0)
        assert calc.parameters.get("ismear") is None

        calc = Vasp(atoms, ismear=-5, nsw=0)
        assert calc.parameters["ismear"] == 0

        calc = Vasp(atoms, kpts=(10, 10, 10), nsw=0)
        assert calc.parameters.get("ismear") is None

        calc = Vasp(atoms, pmg_kpts={"line_density": 100}, ismear=1)
        assert calc.parameters["ismear"] == 0
        assert calc.parameters["sigma"] == 0.01
        assert calc.todict()["reciprocal"] is True

        calc = Vasp(atoms, pmg_kpts={"line_density": 100}, ismear=0, sigma=1e-3)
        assert calc.parameters["ismear"] == 0
        assert calc.parameters["sigma"] == 1e-3
        assert calc.todict()["reciprocal"] is True

        calc = Vasp(atoms, pmg_kpts={"line_density": 100}, ismear=-5)
        assert calc.parameters["ismear"] == 0
        assert calc.todict()["reciprocal"] is True

        # KSPACING = 1.0 still gives Cu a 4x4x4 mesh, so tetrahedron smearing
        # is kept; only too few k-points triggers the switch
        calc = Vasp(atoms, kspacing=1.0, ismear=-5)
        assert calc.parameters["ismear"] == -5

        calc = Vasp(atoms, kspacing=5.0, ismear=-5)
        assert calc.parameters["ismear"] == 0

        calc = Vasp(atoms, nsw=0, kspacing=1.0, ismear=1, sigma=0.1)
        assert calc.parameters["ismear"] == 1
        assert calc.parameters["sigma"] == 0.1

        atoms[0].symbol = "H"
        calc = Vasp(atoms, kpts=(10, 10, 10), ismear=-5, nsw=10)
        assert calc.parameters["ismear"] == -5


def test_laechg_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")
        calc = Vasp(atoms, nsw=10, laechg=True)
        assert not calc.parameters["laechg"]

        calc = Vasp(atoms, laechg=True)
        assert calc.parameters["laechg"]

        calc = Vasp(atoms, nsw=0, laechg=True)
        assert calc.parameters["laechg"]

        calc = Vasp(atoms, nsw=0, laechg=False)
        assert not calc.parameters["laechg"]


def test_ldauprint():
    atoms = bulk("Cu")

    calc = Vasp(atoms, ldau=True)
    assert calc.parameters["ldauprint"] == 1

    calc = Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}})
    assert calc.parameters["ldauprint"] == 1


def test_ldauprint_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")

        calc = Vasp(atoms, ldau=True)
        assert calc.parameters["ldauprint"] == 1

        calc = Vasp(atoms, ldau=True, ldauprint=0)
        assert calc.parameters["ldauprint"] == 1

        calc = Vasp(atoms, ldau=False, ldauprint=1)
        assert calc.parameters.get("ldauprint") is None

        calc = Vasp(atoms, ldau_luj={"Cu": {"L": 2, "U": 5, "J": 0.0}})
        assert calc.parameters["ldauprint"] == 1


def test_lreal():
    atoms = bulk("Cu")

    calc = Vasp(atoms, nsw=10)
    assert calc.parameters.get("lreal") is None


def test_lreal_aggressive():
    with change_settings({"VASP_INCAR_COPILOT_MODE": "aggressive"}):
        atoms = bulk("Cu")
        calc = Vasp(atoms, lreal=True, nsw=0)
        assert calc.parameters["lreal"] is False

        calc = Vasp(atoms, lreal=True, nsw=10)
        assert calc.parameters["lreal"] is False

        calc = Vasp(atoms, nsw=10)
        assert calc.parameters.get("lreal") is None

        calc = Vasp(atoms, lreal="auto", nsw=10)
        assert calc.parameters["lreal"] is False

        calc = Vasp(atoms * (4, 4, 4), lreal="auto", nsw=10)
        assert calc.parameters["lreal"] == "auto"

        calc = Vasp(atoms * (4, 4, 4), lreal=False, nsw=10)
        assert calc.parameters["lreal"] is False


def test_lorbit():
    atoms = bulk("Cu")
    calc = Vasp(atoms, ispin=2)
    assert calc.parameters["lorbit"] == 11

    atoms = bulk("Cu")
    calc = Vasp(atoms, ispin=1)
    assert calc.parameters.get("lorbit") is None

    atoms = bulk("Cu")
    atoms.set_initial_magnetic_moments([1.0] * len(atoms))
    calc = Vasp(atoms)
    assert calc.parameters["lorbit"] == 11


def test_dispersion(caplog):
    atoms = bulk("Cu")
    with caplog.at_level(INFO):
        get_param_swaps({"xc": "r2scan"}, atoms)
    assert "  LASPH: None -> True" in caplog.text
    assert "  METAGGA:" not in caplog.text

    calc = Vasp(atoms, xc="r2scan", ivdw=13)
    assert calc.parameters["vdw_s6"] == 1.0
    assert calc.parameters["vdw_s8"] == 0.60187490
    assert calc.parameters["vdw_a1"] == 0.51559235
    assert calc.parameters["vdw_a2"] == 5.77342911

    calc = Vasp(atoms, metagga="r2scan", ivdw=13)
    assert calc.parameters["vdw_s6"] == 1.0
    assert calc.parameters["vdw_s8"] == 0.60187490
    assert calc.parameters["vdw_a1"] == 0.51559235
    assert calc.parameters["vdw_a2"] == 5.77342911

    calc = Vasp(atoms, metagga="r2scan", vdw_s6=2.0)
    assert calc.parameters["vdw_s6"] == 2.0

    calc = Vasp(atoms, metagga="r2scan")
    assert calc.parameters.get("vdw_s6") is None

    calc = Vasp(atoms, xc="hse06")
    assert calc.parameters.get("vdw_s6") is None

    calc = Vasp(atoms, lhfcalc=True, hfscreen=0.25, ivdw=12)
    assert calc.parameters.get("vdw_s6") is None

    calc = Vasp(atoms, xc="hse06", ivdw=12)
    assert calc.parameters["vdw_s6"] == 1.0
    assert calc.parameters["vdw_s8"] == 2.310
    assert calc.parameters["vdw_a1"] == 0.383
    assert calc.parameters["vdw_a2"] == 5.685

    calc = Vasp(atoms, lhfcalc=True, hfscreen=0.2, ivdw=12)
    assert calc.parameters["vdw_s6"] == 1.0
    assert calc.parameters["vdw_s8"] == 2.310
    assert calc.parameters["vdw_a1"] == 0.383
    assert calc.parameters["vdw_a2"] == 5.685


def test_case_sensitive_params(tmp_path):
    setups_dir = tmp_path / "MyPresets"
    setups_dir.mkdir()
    (setups_dir / "MySetups.yaml").write_text("inputs:\n  setups:\n    Cu: Cu_pv\n")

    atoms = bulk("Cu")
    calc = Vasp(
        atoms,
        setups=str(setups_dir / "MySetups.yaml"),
        pp="potpaw_PBE.64",
        pp_version="MP",
        system="My Cu Structure",
        algo="Fast",
    )
    assert calc.parameters["setups"] == {"Cu": "_pv"}
    assert calc.parameters["pp"] == "potpaw_PBE.64"
    assert calc.parameters["pp_version"] == "MP"
    assert calc.parameters["system"] == "My Cu Structure"
    assert calc.parameters["algo"] == "fast"

    # Aliases and named setups are still normalized
    calc = Vasp(atoms, setups="MaterialsProject", pp="PBE")
    assert calc.parameters["setups"] == "materialsproject"
    assert calc.parameters["pp"] == "pbe"


def test_setups():
    atoms = bulk("Cu")
    calc = Vasp(atoms, preset="DefaultSetGGA")
    assert calc.parameters["setups"]["Cu"] == ""

    atoms = bulk("Cu")
    calc = Vasp(
        atoms,
        preset="DefaultSetGGA",
        auto_dipole=True,
        pmg_kpts={"length_densities": [50, 50, 1]},
    )
    assert calc.parameters["setups"]["Ba"] == "_sv"
    assert calc.parameters["setups"]["Cu"] == ""

    atoms = bulk("Cu")
    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(MPScanRelaxSet())
    calc = Vasp(atoms, **parameters)
    assert calc.parameters["setups"]["Cu"] == "_pv"

    atoms = bulk("Cu")
    calc = Vasp(atoms, setups=FILE_DIR / "test_setups.yaml", preset="DefaultSetGGA")
    assert calc.parameters["setups"]["Cu"] == "_sv"

    atoms = bulk("Cu")
    calc = Vasp(
        atoms, setups="setups_vasp_recommended_preoct2026.yaml", preset="DefaultSetGGA"
    )
    assert calc.parameters["setups"]["Cu"] == ""

    atoms = bulk("Cu")
    calc = Vasp(
        atoms, setups="setups_vasp_recommended_oct2026.yaml", preset="DefaultSetGGA"
    )
    assert calc.parameters["setups"]["Cu"] == "_pv"
    assert calc.parameters["setups"]["Yb"] == "_3"

    atoms = bulk("Cu")
    calc = Vasp(atoms, setups="minimal", preset="DefaultSetGGA")
    assert isinstance(calc.parameters["setups"], str)
    assert calc.parameters["setups"] == "minimal"

    atoms = bulk("Cu")
    calc = Vasp(atoms, preset="QMOFSet")
    assert calc.parameters["setups"]["Cu"] == ""
    assert calc.parameters["setups"]["Er"] == "_3"
    assert calc.parameters["setups"]["Yb"] == "_3"


def test_setups_yaml_full_names_and_suffixes(tmp_path):
    (tmp_path / "setups.yaml").write_text(
        "inputs:\n"
        "  setups:\n"
        "    W: W_sv_GW\n"
        "    Cu: Cu_pv\n"
        "    O: O\n"
        "    Fe: _pv\n"
        "    Ti: _sv_GW\n"
        "    0: Fe_sv\n"
    )
    setups = load_vasp_yaml_calc(tmp_path / "setups.yaml")["inputs"]["setups"]
    assert setups == {
        "W": "_sv_GW",
        "Cu": "_pv",
        "O": "",
        "Fe": "_pv",
        "Ti": "_sv_GW",
        0: "Fe_sv",
    }


def test_setups_yaml_string(tmp_path):
    (tmp_path / "preset.yaml").write_text(
        "inputs:\n  xc: pbe\n  setups: MaterialsProject\n"
    )
    assert (
        load_vasp_yaml_calc(tmp_path / "preset.yaml")["inputs"]["setups"]
        == "materialsproject"
    )


def test_load_pymatgen_yaml():
    config = load_pymatgen_yaml("MatPESStaticSet", "2024.11.13")
    assert config["PARENT"] == "PBE64Base"
    assert config["POTCAR_FUNCTIONAL"] == "PBE_64"
    assert config["POTCAR"]["Tb"] == "Tb_3"
    assert config["INCAR"]["ENAUG"] == 1360
    assert config["INCAR"]["MAGMOM"]["Fe"] == 5


def test_pmg_converter_gw_setups():
    atoms = bulk("W")
    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(
        MPRelaxSet(user_potcar_settings={"W": "W_sv_GW"})
    )
    assert parameters["setups"] == {"W": "_sv_GW"}


def test_kpoint_schemes():
    atoms = bulk("Cu")
    calc = Vasp(atoms, preset="DefaultSetGGA")
    assert calc.kpts == [12, 12, 12]
    assert calc.parameters.get("kspacing", None) is None

    atoms = bulk("Cu")
    calc = Vasp(atoms, kpts=[1, 1, 1], preset="DefaultSetGGA")
    assert calc.kpts == [1, 1, 1]

    atoms = bulk("Cu")
    calc = Vasp(atoms, preset="DefaultSetGGA", kspacing=0.1)
    assert calc.kpts is None
    assert calc.parameters["kspacing"] == 0.1

    atoms = bulk("Cu")
    calc = Vasp(atoms, kspacing=0.1)
    assert calc.kpts is None
    assert calc.parameters["kspacing"] == 0.1

    atoms = bulk("Cu")
    calc = Vasp(atoms, pmg_kpts={"kppa": 1000}, gamma=False)
    assert calc.kpts == [10, 10, 10]
    assert calc.parameters["gamma"] is False

    atoms = bulk("Cu")
    calc = Vasp(atoms, pmg_kpts={"kppa": 1000})
    assert calc.kpts == [10, 10, 10]
    assert calc.parameters["gamma"] is True
    assert isinstance(calc.kpts[0], int)

    atoms = bulk("Cu")
    calc = Vasp(atoms, preset="DefaultSetGGA", pmg_kpts={"kppa": 1000}, gamma=False)
    assert calc.kpts == [10, 10, 10]
    assert calc.parameters["gamma"] is False

    atoms = bulk("Cu")
    calc = Vasp(atoms, pmg_kpts={"kppa": 1000}, gamma=True)
    assert calc.kpts == [10, 10, 10]
    assert calc.parameters["gamma"] is True

    atoms = bulk("Cu")
    calc = Vasp(atoms, pmg_kpts={"kppvol": 100})
    assert calc.kpts == [12, 12, 12]

    atoms = bulk("Cu")
    calc = Vasp(atoms, pmg_kpts={"kppvol": 100, "kppa": 1000})
    assert calc.kpts == [12, 12, 12]

    atoms = bulk("Cu")
    calc = Vasp(atoms, pmg_kpts={"kppvol": 10, "kppa": 1000})
    assert calc.kpts == [10, 10, 10]

    atoms = bulk("Cu")
    calc = Vasp(atoms, pmg_kpts={"length_densities": [50, 50, 1]})
    assert calc.kpts == [20, 20, 1]

    atoms = bulk("Cu")
    calc = Vasp(atoms, pmg_kpts={"line_density": 100})
    assert calc.todict()["reciprocal"] is True
    assert calc.kpts[-1] == pytest.approx(np.array([0.375, 0.75, 0.375]))


def test_constraints():
    atoms = bulk("Cu")
    atoms.set_constraint(FixAtoms(indices=[0]))
    calc = Vasp(atoms)
    atoms.calc = calc
    assert isinstance(atoms.constraints[0], FixAtoms)


def test_envvars():
    with change_settings(
        {
            "VASP_PP_PATH": str(Path("/path/to/pseudos")),
            "VASP_VDW": str(Path("/path/to/kernel")),
        }
    ):
        atoms = bulk("Cu")
        atoms.calc = Vasp(atoms, xc="r2scan+rvv10")
        assert os.environ.get("VASP_PP_PATH") == str(Path("/path/to/pseudos"))
        assert os.environ.get("ASE_VASP_VDW") == str(Path("/path/to/kernel"))


def test_bad():
    atoms = bulk("Cu")

    with pytest.raises(ValueError, match="Unsupported k-point generation scheme"):
        Vasp(atoms, pmg_kpts={"test": [100]})

    with pytest.raises(FileNotFoundError, match=r"Available presets: .*DefaultSetGGA"):
        Vasp(atoms, preset="BadRelaxSet")

    with pytest.raises(FileNotFoundError, match=r"bad_setups\.yaml"):
        Vasp(atoms, setups="bad_setups.yaml")


def test_preset_override():
    atoms = bulk("Cu")

    calc = Vasp(atoms, preset="DefaultSetGGA", efermi=None)
    assert calc.parameters.get("efermi") is None


def test_logging(caplog):
    atoms = bulk("Cu")
    with caplog.at_level(INFO):
        Vasp(atoms, nsw=0, kpts=(3, 3, 3))
    assert "================ VASP INCAR COPILOT ================" in caplog.text
    copilot_record = next(
        record
        for record in caplog.records
        if "VASP INCAR COPILOT" in record.getMessage()
    )
    assert copilot_record.getMessage().startswith(
        "\n================ VASP INCAR COPILOT ================\nApplied changes:"
    )
    header = "================ VASP INCAR COPILOT ================"
    assert copilot_record.getMessage().endswith("=" * len(header))
    assert f"\n\n{'=' * len(header)}" not in copilot_record.getMessage()
    assert "LMAXMIX: None -> 4" in caplog.text
    assert "Reason: d electrons were detected." in caplog.text
    assert "NCORE: None ->" in caplog.text
    assert "VASP command = vasp_std" in caplog.text
    caplog.clear()

    with caplog.at_level(INFO):
        Vasp(atoms, nsw=0, kpts=(2, 2, 1), ismear=0)
    assert "================ VASP INCAR COPILOT ================" in caplog.text
    assert "  ISMEAR:" not in caplog.text
    assert "LMAXMIX: None -> 4" in caplog.text
    assert "NCORE: None ->" in caplog.text
    assert "SIGMA: None -> 0.05" in caplog.text
    caplog.clear()

    with caplog.at_level(INFO):
        Vasp(atoms, nsw=0, kpts=(2, 2, 1), ismear=-5, algo="all", lmaxmix=1)
    assert "================ VASP INCAR COPILOT ================" in caplog.text
    assert "ISEARCH" not in caplog.text
    assert "NCORE: None ->" in caplog.text
    assert "ALGO was changed from 'all' to 'normal'" in caplog.text
    assert "LMAXMIX was not changed from 1 to 4" in caplog.text
    assert (
        "  LMAXMIX was not changed from 1 to 4, but should be modified.\n"
        "    Reason: d electrons were detected."
    ) in caplog.text
    assert "⚠️ Attention required:" in caplog.text
    assert caplog.text.index("⚠️ Attention required:") < caplog.text.index(
        "Applied changes:"
    )
    assert (
        sum("VASP INCAR COPILOT" in record.getMessage() for record in caplog.records)
        == 1
    )
    caplog.clear()

    with caplog.at_level(INFO):
        params = get_param_swaps({}, atoms, incar_copilot_mode="off")
    assert isinstance(params, dict)
    assert "INCAR copilot" not in caplog.text


def test_ediff_warning(caplog):
    atoms = bulk("Cu")

    with caplog.at_level(INFO):
        calc = Vasp(atoms, ediff=1e-3)
    assert calc.parameters["ediff"] == 1e-3
    assert "EDIFF=0.001 is greater than 1e-4" in caplog.text
    assert "results are likely unconverged" in caplog.text
    caplog.clear()

    with caplog.at_level(INFO):
        calc = Vasp(atoms, ediff=1e-4)
    assert calc.parameters["ediff"] == 1e-4
    assert "results are likely unconverged" not in caplog.text


def test_copilot_recommendation_label(caplog):
    with caplog.at_level(INFO):
        Vasp(bulk("Cu"), isif=3, nsw=2)

    assert "Recommendation: Re-relax the final structure" in caplog.text


def test_bad_pmg_converter():
    with pytest.raises(ValueError, match="Either atoms or prev_dir must be provided"):
        MPtoASEConverter()

    converter = MPtoASEConverter(prev_dir="previous-run")
    assert converter.structure is None


def test_pmg_input_set():
    atoms = bulk("Cu")
    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(MPRelaxSet())
    calc = Vasp(atoms, incar_copilot_mode="off", **parameters)
    assert calc.parameters == {
        "algo": "fast",
        "ediff": 5e-05,
        "encut": 520,
        "ibrion": 2,
        "isif": 3,
        "ismear": -5,
        "ispin": 2,
        "lasph": True,
        "lorbit": 11,
        "lreal": "auto",
        "lwave": False,
        "nelm": 100,
        "nsw": 99,
        "pp": "pbe",
        "pp_version": "original",
        "prec": "accurate",
        "sigma": 0.05,
        "magmom": [0.6],
        "lmaxmix": 4,
        "kpts": (11, 11, 11),
        "gamma": True,
        "setups": {"Cu": "_pv"},
    }


def test_pmg_input_set2():
    atoms = bulk("Fe") * (2, 1, 1)
    atoms[0].symbol = "O"
    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(MPRelaxSet())
    calc = Vasp(atoms, incar_copilot_mode="off", **parameters)
    assert calc.parameters == {
        "algo": "fast",
        "ediff": 0.0001,
        "encut": 520,
        "ibrion": 2,
        "isif": 3,
        "ismear": -5,
        "ispin": 2,
        "lasph": True,
        "ldau": True,
        "ldauj": [0, 0],
        "ldaul": [0, 2.0],
        "ldautype": 2,
        "ldauu": [0, 5.3],
        "ldauprint": 1,
        "lorbit": 11,
        "lreal": "auto",
        "lwave": False,
        "nelm": 100,
        "nsw": 99,
        "pp": "pbe",
        "pp_version": "original",
        "prec": "accurate",
        "sigma": 0.05,
        "magmom": [2.3, 2.3],
        "lmaxmix": 4,
        "kpts": (5, 11, 11),
        "gamma": True,
        "setups": {"Fe": "_pv", "O": ""},
    }


def test_ldau_mp():
    atoms = Atoms("HOHMn")
    atoms.center(vacuum=10)
    atoms.pbc = True
    atoms[0].position += 0.1
    atoms[1].position -= 0.1
    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(MPRelaxSet())
    assert len(parameters["ldauu"]) == 3
    assert parameters["ldauu"] == [0, 0, 3.9]
    assert len(parameters["magmom"]) == 4
    assert parameters["magmom"] == [0.6, 0.6, 0.6, 5.0]


def test_mp_converter_magmom_order():
    # Species are interleaved, so ASE's POSCAR sort is not the identity
    atoms = bulk("NaCl", "rocksalt", a=4.5, cubic=True)
    atoms.set_chemical_symbols(["Fe", "O", "Eu", "O", "Fe", "O", "Eu", "O"])
    expected = {"Fe": 5.0, "O": 0.6, "Eu": 10.0}

    parameters = MPtoASEConverter(atoms=atoms).convert_input_set(MP24RelaxSet())

    # ASE expects `magmom` in the original Atoms order...
    assert parameters["magmom"] == [expected[s] for s in atoms.get_chemical_symbols()]

    # ...and the MAGMOM it writes (sorted into POSCAR order) must match each site
    sort, _ = Vasp_()._make_sort(atoms)
    poscar_symbols = np.array(atoms.get_chemical_symbols())[sort]
    written = np.array(parameters["magmom"])[sort]
    assert written.tolist() == [expected[s] for s in poscar_symbols]


def test_command():
    atoms = bulk("Cu")
    assert Vasp(atoms, kpts=[1, 1, 1]).command.strip() == "vasp_gam"
    assert Vasp(atoms, kpts=[2, 1, 1]).command.strip() == "vasp_std"
    assert Vasp(atoms, kspacing=50).command.strip() == "vasp_gam"
    assert Vasp(atoms, kspacing=0.1).command.strip() == "vasp_std"


@pytest.mark.skipif(os.name == "nt", reason="Path handling is meant for Linux")
def test_logger(caplog):
    atoms = bulk("Cu")
    with change_settings({"VASP_PP_PATH": "/path/to/pseudos"}):
        with caplog.at_level(INFO):
            Vasp(atoms)
        assert "PAW potentials = /path/to/pseudos/potpaw_PBE" in caplog.text
        assert "/path/to/pseudos/potpaw_PBE" in caplog.text
        caplog.clear()

        with caplog.at_level(INFO):
            Vasp(atoms, xc="lda")
        assert "/path/to/pseudos/potpaw_LDA" in caplog.text
        caplog.clear()

        with caplog.at_level(INFO):
            Vasp(atoms, xc="lda", pp_version="64")
        assert "/path/to/pseudos/potpaw_LDA.64" in caplog.text
        caplog.clear()

        with caplog.at_level(INFO):
            Vasp(atoms, xc="PBE", pp_version=None)
        assert "/path/to/pseudos/potpaw_PBE" in caplog.text
        caplog.clear()

        with caplog.at_level(INFO):
            Vasp(atoms, xc="PBE", pp_version="")
        assert "/path/to/pseudos/potpaw_PBE" in caplog.text
        caplog.clear()

        with caplog.at_level(INFO):
            Vasp(atoms, preset="QMOFSet")
        assert "/path/to/pseudos/potpaw_PBE.54" in caplog.text
        caplog.clear()

        with caplog.at_level(INFO):
            Vasp(atoms, preset="DefaultSetGGA")
        assert "/path/to/pseudos/potpaw_PBE.64" in caplog.text
        caplog.clear()

        with caplog.at_level(INFO):
            Vasp(atoms, xc="pbe", pp_version="54")
        assert "/path/to/pseudos/potpaw_PBE.54" in caplog.text
        caplog.clear()

        with caplog.at_level(INFO):
            Vasp(atoms, xc="pbe", pp_version="original")
        assert "/path/to/pseudos/potpaw_PBE.original" in caplog.text
        caplog.clear()


@pytest.mark.skipif(which(get_settings().VASP_CMD), reason="VASP is installed")
def test_run(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)

    atoms = bulk("Cu")
    calc = Vasp(atoms, xc="PBE", use_custodian=False)
    assert calc._run()[0] > 0

    atoms = bulk("Cu")
    calc = Vasp(atoms, xc="PBE", use_custodian=True)
    with pytest.raises(FileNotFoundError):
        calc._run()


def test_run_backends(monkeypatch, tmp_path):
    atoms = bulk("Cu")
    calc = Vasp(atoms, xc="PBE", use_custodian=True)
    calls = []

    def mock_run_custodian(*, directory):
        calls.append(directory)

    monkeypatch.setattr(vasp_module, "run_custodian", mock_run_custodian)

    assert calc._run(directory=tmp_path) == (0, None)
    assert calls == [tmp_path]

    calc.use_custodian = False
    monkeypatch.setattr(
        vasp_module.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(
            stdout="VASP output", stderr=None, returncode=0
        ),
    )
    output = StringIO()

    assert calc._run(command="vasp", directory=tmp_path, out=output) == (0, None)
    assert output.getvalue() == "VASP output"


def test_run_aimd_custodian_handlers(monkeypatch, tmp_path):
    custodian_kwargs = {}

    def mock_run_custodian(**kwargs):
        custodian_kwargs.update(kwargs)

    monkeypatch.setattr("quacc.calculators.vasp.vasp.run_custodian", mock_run_custodian)

    calc = Vasp(bulk("Cu"), ibrion=0, nsw=10)
    calc._run(directory=tmp_path)

    assert custodian_kwargs == {
        "directory": tmp_path,
        "vasp_custodian_handlers": [
            "VaspErrorHandler",
            "MeshSymmetryErrorHandler",
            "PositiveEnergyErrorHandler",
            "FrozenJobErrorHandler",
            "StdErrHandler",
            "LargeSigmaHandler",
            "IncorrectSmearingHandler",
        ],
    }


def test_run_custom_custodian_handlers(monkeypatch, tmp_path):
    custodian_kwargs = {}

    def mock_run_custodian(**kwargs):
        custodian_kwargs.update(kwargs)

    monkeypatch.setattr("quacc.calculators.vasp.vasp.run_custodian", mock_run_custodian)

    # Explicit handlers take precedence, even over the AIMD defaults
    calc = Vasp(
        bulk("Cu"), ibrion=0, nsw=10, custodian_handlers=["KspacingMetalHandler"]
    )
    calc._run(directory=tmp_path)
    assert custodian_kwargs == {
        "directory": tmp_path,
        "vasp_custodian_handlers": ["KspacingMetalHandler"],
    }
    assert "custodian_handlers" not in calc.parameters

    # Without explicit handlers, the settings are used
    custodian_kwargs.clear()
    Vasp(bulk("Cu"))._run(directory=tmp_path)
    assert custodian_kwargs == {"directory": tmp_path}


def test_qmof_magmoms():
    # QMOF (pymofscreen) initializes d-block metals (groups 3-11) at 5,
    # f-block metals (La-Yb, Ac-No) at 7, and every other element at 0
    atoms = Atoms(
        "C2H2ZnCuCdAc",
        positions=[
            [0, 0, 0],
            [1.2, 0, 0],
            [-1, 0, 0],
            [2.2, 0, 0],
            [5, 0, 0],
            [0, 5, 0],
            [0, 0, 5],
            [5, 5, 5],
        ],
        cell=[12, 12, 12],
        pbc=True,
    )
    calc = Vasp(atoms, preset="QMOFSet")
    assert calc.input_atoms.get_initial_magnetic_moments().tolist() == [
        0,
        0,
        0,
        0,
        0,
        5,
        0,
        7,
    ]

    # A closed-shell Zn MOF is not spin-polarized, as in QMOF
    atoms = Atoms(
        "C2H2Zn",
        positions=[[0, 0, 0], [1.2, 0, 0], [-1, 0, 0], [2.2, 0, 0], [5, 0, 0]],
        cell=[12, 12, 12],
        pbc=True,
    )
    calc = Vasp(atoms, preset="QMOFSet")
    assert not calc.input_atoms.get_initial_magnetic_moments().any()
    assert "magmom" not in calc.parameters
    assert calc.parameters.get("ispin") is None


@pytest.mark.parametrize(
    ("preset", "default"),
    [
        ("RosenSetGGANov2026", "DefaultSetGGA"),
        ("RosenSetMetaGGANov2026", "DefaultSetMetaGGA"),
        ("RosenSetHybridNov2026", "DefaultSetHybrid"),
    ],
)
def test_rosen_nov2026_presets(preset, default):
    atoms = bulk("Cu")
    calc = Vasp(atoms, preset=preset)
    default_calc = Vasp(atoms, preset=default)
    assert calc.parameters["ediff"] == 1e-6
    assert default_calc.parameters["ediff"] == 1e-5
    assert calc.parameters["encut"] == 650
    assert calc.parameters["kspacing"] == 0.25
    assert calc.kpts is None
    assert calc.parameters["ivdw"] == 13
    assert calc.parameters["setups"]["Cu"] == "_pv"
    assert calc.parameters["setups"]["Yb"] == "_3"
    assert calc.parameters["nelmin"] == 4
    assert default_calc.parameters["nelmin"] == 3
    if preset == "RosenSetGGANov2026":
        assert calc.parameters["algo"] == "normal"
        assert default_calc.parameters["algo"] == "fast"
    else:
        assert calc.parameters["algo"] == default_calc.parameters["algo"]
    excluded = (
        "algo",
        "ediff",
        "encut",
        "gamma",
        "ivdw",
        "kpts",
        "kspacing",
        "nelmin",
        "setups",
        "vdw_a1",
        "vdw_a2",
        "vdw_s6",
        "vdw_s8",
    )
    params = {k: v for k, v in calc.parameters.items() if k not in excluded}
    default_params = {
        k: v for k, v in default_calc.parameters.items() if k not in excluded
    }
    assert params == default_params


def test_rosen_oct2026_setups():
    preset_dir = Path(presets.__file__).parent
    old = load_vasp_yaml_calc(preset_dir / "setups_vasp_recommended_preoct2026.yaml")[
        "inputs"
    ]
    new = load_vasp_yaml_calc(preset_dir / "setups_vasp_recommended_oct2026.yaml")[
        "inputs"
    ]
    assert new == old | {
        "setups": old["setups"]
        | {
            "Be": "_sv",
            "Mg": "_pv",
            "Fe": "_pv",
            "Co": "_pv",
            "Ni": "_pv",
            "Cu": "_pv",
            "Re": "_pv",
            "Os": "_pv",
            "Eu": "_3",
            "Yb": "_3",
        }
    }
    assert new["pp"] == "pbe"
    assert new["pp_version"] == "64"
    assert new["setups"]["Cf"] == ""


@pytest.mark.parametrize(
    ("preset", "expected_count", "expected_setups"),
    [
        (
            "setups_vasp_recommended_GW_oct2026",
            73,
            {"O": "_GW", "Cu": "_sv_GW", "Sb": "_d_GW"},
        ),
        (
            "setups_vasp_recommended_GW_highacc_oct2026",
            97,
            {"O": "_h_GW", "Pr": "_h", "Lu": "", "Ra": "_sv", "Cf": ""},
        ),
    ],
)
def test_vasp_recommended_gw_oct2026_setups(
    preset: str, expected_count: int, expected_setups: dict[str, str]
) -> None:
    calc = Vasp(bulk("Cu"), preset=preset)

    assert calc.parameters["pp"] == "pbe"
    assert calc.parameters["pp_version"] == "64"
    setups = calc.parameters["setups"]
    assert len(setups) == expected_count
    for element, suffix in expected_setups.items():
        assert setups[element] == suffix


@pytest.mark.parametrize(
    "preset", ["RosenSetGGANov2026", "RosenSetMetaGGANov2026", "RosenSetHybridNov2026"]
)
def test_rosen_nov2026_kpts_and_overrides(caplog, preset):
    atoms = bulk("Fe")
    with caplog.at_level(INFO):
        calc = Vasp(atoms, preset=preset)
    assert calc.parameters["kspacing"] == 0.25
    assert calc.parameters.get("gamma") is None
    assert calc.kpts is None
    assert "GAMMA was" not in caplog.text

    # User-provided k-points replace KSPACING. The preset no longer forces
    # Gamma-centering, so bcc Fe gets pymatgen's default (Monkhorst-Pack) grid.
    calc = Vasp(atoms, preset=preset, pmg_kpts={"kppvol": 100})
    assert "kspacing" not in calc.parameters
    assert calc.parameters["gamma"] is False
    assert len(calc.kpts) == 3
    assert all(k > 0 for k in calc.kpts)

    calc = Vasp(atoms, preset=preset, ediff=1e-8, encut=800, kpts=[1, 1, 1])
    assert calc.parameters["ediff"] == 1e-8
    assert calc.parameters["encut"] == 800
    assert "kspacing" not in calc.parameters
    assert calc.kpts == [1, 1, 1]

    calc = Vasp(atoms, preset=preset, kspacing=0.5)
    assert calc.parameters["kspacing"] == 0.5

    calc = Vasp(atoms, preset=preset, pmg_kpts={"kppvol": 100}, gamma=True)
    assert calc.parameters["gamma"] is True


@pytest.mark.parametrize("ibrion", [5, 6, 7, 8])
def test_force_constant_ibrion_kept_without_nsw(ibrion):
    calc = Vasp(bulk("Cu"), ibrion=ibrion, potim=0.015)

    assert calc.int_params["ibrion"] == ibrion
    assert calc.float_params["potim"] == 0.015
