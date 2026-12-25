"""Quacc CLI module."""

from __future__ import annotations

import os
from difflib import get_close_matches
from importlib.util import find_spec
from pathlib import Path
from typing import TYPE_CHECKING

from pydantic import ValidationError
from rich import print as rich_print
from typer import Exit, Option, Typer, echo

from quacc import get_settings
from quacc.settings import _DEFAULT_CONFIG_FILE_PATH, QuaccSettings, _type_handler

if TYPE_CHECKING:
    from typing import Any, NoReturn

app = Typer()


def callback(value: bool) -> None:
    """
    Set up the callback for the quacc version reporting.

    Parameters
    ----------
    value
        If the version should be reported

    Returns
    -------
    None
    """
    from quacc import __version__

    if value:
        rich_print(f"quacc v{__version__}")
        raise Exit


@app.callback(help="Manage the quacc configuration.")
def main(
    version: bool | None = Option(
        None,
        "--version",
        "-v",
        help="Show the application's version and exit.",
        callback=callback,
        is_eager=True,
    ),
) -> None:
    """
    The main CLI interface, with an option to return the version.

    Parameters
    ----------
    version
        If the version should be reported

    Returns
    -------
    None
    """


@app.command("set", help="Set a setting in the quacc configuration file.")
def set_(parameter: str, new_value: str) -> None:
    """
    Set the specified quacc parameter in the quacc configuration file. This command will
    not override any environment variables.

    Parameters
    ----------
    parameter
        The quacc parameter to set.
    new_value
        The value of the quacc parameter.

    Returns
    -------
    None
    """
    config_file = _get_config_file()
    parameter = parameter.upper()

    try:
        new_value = _parse_value(parameter, new_value)
    except ValidationError as err:
        _fail(f"Invalid value for {parameter}: {err.errors()[0]['msg']}")

    rich_print(f"Setting `{parameter}` to `{new_value}` in {config_file}")
    _update_setting(parameter, new_value, config_file)
    if parameter == "WORKFLOW_ENGINE" and new_value and not find_spec(new_value):
        rich_print(
            f"Warning: {new_value} is not installed. Install it with "
            f"`pip install 'quacc\\[{new_value}]'`."
        )


@app.command(help="Remove a setting from the quacc configuration file.")
def unset(parameter: str) -> None:
    """
    Unset the specified quacc parameter in the quacc configuration file. This command
    will not override any environment variables.

    Parameters
    ----------
    parameter
        The quacc parameter to unset.

    Returns
    -------
    None
    """
    config_file = _get_config_file()

    # A key that is not a setting can still be removed if it is in the file
    keys = [k for k in _read_config(config_file) if k.upper() == parameter.upper()]
    if not keys:
        _parameter_handler(parameter.upper())
        keys = [parameter.upper()]

    rich_print(f"Unsetting `{parameter}` in {config_file}")
    for key in keys:
        _delete_setting(key, config_file)


@app.command("info", help="Show the quacc version and current settings.")
def info() -> None:
    """
    Print out some basic information about the quacc environment.

    Returns
    -------
    None
    """
    import platform

    from quacc import __version__

    try:
        settings = get_settings()
    except ValidationError as err:
        _fail(str(err))

    echo(f"quacc version: {__version__}")
    echo(f"Python version: {platform.python_version()}")
    echo("quacc settings:")
    for name, value in settings.model_dump(mode="json").items():
        echo(f"  {name}: {value}")


def _get_config_file() -> Path:
    """
    Get the path to the configuration file, even if the settings in it are invalid.

    Returns
    -------
    Path
        The path to the configuration file.
    """
    try:
        return get_settings().CONFIG_FILE
    except ValidationError:
        path = os.environ.get("QUACC_CONFIG_FILE", _DEFAULT_CONFIG_FILE_PATH)
        return Path(path).expanduser().resolve()


def _read_config(config_file: Path) -> dict[str, Any]:
    """
    Read the configuration file.

    Parameters
    ----------
    config_file
        The path to the configuration file.

    Returns
    -------
    dict
        The contents of the file, which is empty if the file does not exist.
    """
    from ruamel.yaml import YAML

    if not config_file.exists():
        return {}
    with config_file.open() as yaml_file:
        return YAML().load(yaml_file) or {}


def _fail(message: str) -> NoReturn:
    """
    Print an error message without a traceback and exit.

    Parameters
    ----------
    message
        The message to print.

    Returns
    -------
    NoReturn
    """
    echo(f"Error: {message}", err=True)
    raise Exit(code=1)


def _parse_value(parameter: str, raw_value: str) -> Any:
    """
    Convert a value given on the command line to the type the setting expects.

    Parameters
    ----------
    parameter
        The quacc parameter to set.
    raw_value
        The value, as typed.

    Returns
    -------
    Any
        The value to store in the configuration file.

    Raises
    ------
    ValidationError
        If the value is not valid for the parameter.
    """
    from ruamel.yaml import YAML, YAMLError

    _parameter_handler(parameter)

    # Read lists, dictionaries, and numbers as YAML, but keep the text as typed
    # if the setting does not accept the parsed value (e.g. a version like "54")
    try:
        parsed = YAML(typ="safe").load(raw_value)
    except YAMLError:
        parsed = None
    if parsed is not None and not isinstance(parsed, str):
        try:
            _parameter_handler(parameter, value=parsed)
        except ValidationError:
            pass
        else:
            return parsed

    value = _type_handler({parameter: raw_value})[parameter]
    _parameter_handler(parameter, value=value)
    return value


def _parameter_handler(parameter: str, value: Any = object) -> None:
    """
    Check if the parameter is a valid quacc configuration variable.

    Parameters
    ----------
    parameter
        The quacc parameter to check.
    value
        The value to set the parameter to.

    Returns
    -------
    None
    """
    if parameter not in QuaccSettings.model_fields:
        msg = f"{parameter} is not a supported quacc configuration variable."
        if matches := get_close_matches(parameter, QuaccSettings.model_fields, n=1):
            msg += f" Did you mean {matches[0]}?"
        _fail(msg)
    if parameter == "CONFIG_FILE":
        _fail("Cannot set the CONFIG_FILE parameter via the CLI.")
    if value is not object:
        # Skip the existing file so that its other entries can't block this one
        changes: dict[str, Any] = {"CONFIG_FILE": os.devnull, parameter: value}
        QuaccSettings(**changes)


def _delete_setting(key: str, config_file: Path) -> None:
    """
    Remove the quacc setting from the configuration file.

    Parameters
    ----------
    key
        The key in the YAML file to unset.
    config_file
        The path to the configuration file.

    Returns
    -------
    None
    """
    from ruamel.yaml import YAML

    yaml = YAML()
    if config_file.exists():
        with config_file.open() as yaml_file:
            yaml_content = yaml.load(yaml_file)

        if yaml_content:
            yaml_content.pop(key, None)
            with config_file.open(mode="w") as yaml_file:
                if yaml_content:
                    yaml.dump(yaml_content, yaml_file)


def _update_setting(key: str, value: Any, config_file: Path) -> None:
    """
    Update the quacc setting from the configuration file.

    Parameters
    ----------
    key
        The key in the YAML file to (re)set.
    value
        The value to set.
    config_file
        The path to the configuration file.

    Returns
    -------
    None
    """
    import ruamel.yaml

    yaml = ruamel.yaml.YAML()

    if config_file.exists() and config_file.stat().st_size > 0:
        with config_file.open() as yaml_file:
            yaml_content = yaml.load(yaml_file)
    else:
        yaml_content = {}

    yaml_content[key] = value
    with config_file.open(mode="w") as yaml_file:
        yaml.dump(yaml_content, yaml_file)


if __name__ == "__main__":
    app()
