"""
Pymatgen VASP input sets with frozen YAML settings.

The YAML files in this folder are unmodified copies of those in
`pymatgen/io/vasp` from pymatgen-core v2026.10.31. The classes below are
Pymatgen's input sets with their settings read from these copies, so that later
changes to Pymatgen's YAML files do not change the inputs of recipes built on
them. Pymatgen's code for turning the settings into an input set still applies.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from monty.serialization import loadfn
from pymatgen.io.vasp.sets import MatPESStaticSet as _MatPESStaticSet
from pymatgen.io.vasp.sets import MP24RelaxSet as _MP24RelaxSet

from quacc.utils.dicts import recursive_dict_merge


def _load_yaml_config(name: str) -> dict[str, Any]:
    """
    Load a Pymatgen-formatted YAML file from this folder, resolving its `PARENT`.

    Parameters
    ----------
    name
        Name of the YAML file, without the `.yaml` suffix.

    Returns
    -------
    dict
        The settings, with those of the parent files merged in.
    """
    config = loadfn(Path(__file__).with_name(f"{name}.yaml"))
    if "PARENT" in config:
        config = recursive_dict_merge(_load_yaml_config(config["PARENT"]), config)
    return config


class MatPESStaticSet(_MatPESStaticSet):
    """Pymatgen's `MatPESStaticSet` with the settings of pymatgen-core v2026.10.31."""

    CONFIG = _load_yaml_config("MatPESStaticSet")


class MP24RelaxSet(_MP24RelaxSet):
    """Pymatgen's `MP24RelaxSet` with the settings of pymatgen-core v2026.10.31."""

    CONFIG = _load_yaml_config("MP24RelaxSet")
