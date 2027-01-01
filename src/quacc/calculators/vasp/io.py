"""I/O utilities for the Vasp calculator."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from ase.calculators.vasp import setups as ase_setups
from monty.serialization import loadfn

from quacc.utils.dicts import recursive_dict_merge
from quacc.utils.files import load_yaml_calc

if TYPE_CHECKING:
    from typing import Any


def resolve_vasp_yaml_path(name_or_path: str | Path) -> Path:
    """Look up bare YAML names among the bundled presets, then in the working directory.

    Preset names are case-sensitive and can omit the `.yaml` or `.yml` suffix.
    A path string with a directory component or a `Path` object selects a file
    directly.
    """
    path = Path(name_or_path).expanduser()
    if not isinstance(name_or_path, str) or path.name != name_or_path:
        if path.is_file():
            return path
        raise FileNotFoundError(f"Could not find VASP YAML file {str(path)!r}")

    preset_dir = Path(__file__).with_name("presets")
    # Match filenames exactly even on case-insensitive filesystems.
    files = {
        p.name: p
        for p in preset_dir.glob("*")
        if p.suffix in (".yaml", ".yml") and p.is_file()
    }
    candidates = (
        (name_or_path,)
        if path.suffix in (".yaml", ".yml")
        else (f"{name_or_path}.yaml", f"{name_or_path}.yml")
    )
    for candidate in candidates:
        if candidate in files:
            return files[candidate]
    if path.is_file():
        return path

    options = ", ".join(sorted({p.stem for p in files.values()})) or "(none)"
    raise FileNotFoundError(
        f"Could not find VASP YAML {name_or_path!r} in {preset_dir} or the working "
        f"directory. Available presets: {options}"
    )


def load_vasp_yaml_calc(yaml_path: str | Path) -> dict[str, Any]:
    """
    Loads a YAML file containing calculator settings. Used for VASP calculations
    and can read quacc-formatted YAMLs that are of the following format:
    ```yaml
    inputs:
      xc: pbe
      algo: all
      setups:
        Cu: Cu_pv
      elemental_magmoms:
        Fe: 5
        Cu: 1
    ```
    where `inputs` is a dictionary of ASE-style input parameters, `setups` is a
    dictionary of ASE-style pseudopotentials, and and `elemental_magmoms` is a
    dictionary of element-wise initial magmoms.

    Parameters
    ----------
    yaml_path
        Path to the YAML file.

    Returns
    -------
    dict
        The calculator configuration (i.e. settings).
    """
    config = load_yaml_calc(yaml_path)

    if "inputs" in config:
        # Preserve the spelling of setup filenames when normalizing ASE values.
        config["inputs"] = {
            k.lower(): v.lower()
            if isinstance(v, str)
            and (k.lower() != "setups" or v.lower() in ase_setups.setups_defaults)
            else v
            for k, v in config["inputs"].items()
        }
        setups = config["inputs"].get("setups")
        if isinstance(setups, dict):
            # Allow both "Cu_pv" and "_pv" style setups.
            config["inputs"]["setups"] = {
                k: get_setup_suffix(k, v) for k, v in setups.items()
            }

    return config


def load_pymatgen_yaml(name: str, version: str) -> dict[str, Any]:
    """
    Load one of the pymatgen input set YAMLs bundled in
    `quacc.calculators.vasp.pymatgen_yamls`, merged onto its parents from the
    same pymatgen version.

    Parameters
    ----------
    name
        The name of the YAML file, without the version or extension, e.g.
        "MatPESStaticSet".
    version
        The pymatgen version in the filename, e.g. "2024.11.13".

    Returns
    -------
    dict[str, Any]
        The pymatgen input set configuration, as used for the `CONFIG` of a
        pymatgen `VaspInputSet`.
    """
    yaml_dir = Path(__file__).with_name("pymatgen_yamls")
    config = loadfn(yaml_dir / f"{name}_{version}.yaml")
    if "PARENT" in config:
        config = recursive_dict_merge(
            load_pymatgen_yaml(config["PARENT"], version), config
        )
    return config


def get_setup_suffix(symbol: Any, setup: Any) -> Any:
    """
    Convert a full POTCAR name (e.g. "Cu_pv") to the suffix (e.g. "_pv") that
    ASE expects for an element-keyed setup. Suffixes (e.g. "_pv") and setups
    keyed by atom index (which ASE expects as full POTCAR names) are returned
    unchanged.

    Parameters
    ----------
    symbol
        The key of the setups dictionary (an element symbol or atom index).
    setup
        The setup for that key.

    Returns
    -------
    Any
        The setup suffix.
    """
    if isinstance(symbol, str) and isinstance(setup, str):
        return setup.removeprefix(symbol)
    return setup
