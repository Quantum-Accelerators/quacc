from __future__ import annotations

import os
from logging import DEBUG, WARNING, getLogger
from pathlib import Path

import pytest

from quacc.utils.files import (
    copy_decompress_files,
    load_yaml_calc,
    make_unique_dir,
    safe_decompress_dir,
)

LOGGER = getLogger(__name__)
LOGGER.propagate = True


def test_make_unique_dir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    jobdir = make_unique_dir()
    assert os.path.exists(jobdir)

    jobdir = make_unique_dir(base_path="tmp_dir")
    assert os.path.exists("tmp_dir")
    assert "tmp_dir" in str(jobdir)
    assert os.path.exists(jobdir)


@pytest.mark.skipif(os.name == "nt", reason="Windows doesn't support symlinks")
@pytest.mark.parametrize("files_to_copy", ["src", ["src"], "sr*"])
def test_copy_decompress_files(tmp_path, files_to_copy):
    src = tmp_path / "src"
    src.mkdir()

    err = tmp_path / "src" / "error.1"
    err.mkdir()

    dst = tmp_path / "dst"
    dst.mkdir()

    Path(src / "file1").touch()
    Path(src / "dir1").mkdir()
    Path(src / "nested" / "nested").mkdir(parents=True)
    Path(src / "dir1" / "file2").touch()
    Path(src / "dir1" / "symlink1").symlink_to(src)

    copy_decompress_files(tmp_path, files_to_copy, dst)

    assert os.listdir(dst) == ["src"]
    assert sorted(os.listdir(dst / "src")) == ["dir1", "file1", "nested"]
    assert sorted(os.listdir(dst / "src" / "dir1")) == ["file2", "symlink1"]
    assert sorted(os.listdir(dst / "src" / "nested")) == ["nested"]


@pytest.mark.skipif(os.name == "nt", reason="Windows doesn't support symlinks")
@pytest.mark.parametrize("files_to_copy", ["file1", ["file1"], "file*"])
def test_copy_decompress_files_v2(tmp_path, files_to_copy):
    src = tmp_path / "src"
    src.mkdir()

    dst = tmp_path / "dst"
    dst.mkdir()

    Path(src / "file1").touch()
    Path(src / "dir1").mkdir()
    Path(src / "nested" / "nested").mkdir(parents=True)
    Path(src / "dir1" / "file2").touch()
    Path(src / "dir1" / "symlink1").symlink_to(src)

    copy_decompress_files(src, files_to_copy, dst)

    assert os.listdir(dst) == ["file1"]

    copy_decompress_files(src / "dir1", "file2", dst)

    assert sorted(os.listdir(dst)) == ["file1", "file2"]


@pytest.mark.skipif(os.name == "nt", reason="Windows doesn't support symlinks")
@pytest.mark.parametrize("files_to_copy", [Path("dir1", "file2"), "dir1/file2"])
def test_copy_decompress_files_v3(tmp_path, files_to_copy):
    src = tmp_path / "src"
    src.mkdir()

    dst = tmp_path / "dst"
    dst.mkdir()

    Path(src / "file1").touch()
    Path(src / "dir1").mkdir()
    Path(src / "nested" / "nested").mkdir(parents=True)
    Path(src / "dir1" / "file2").touch()
    Path(src / "dir1" / "symlink1").symlink_to(src)

    copy_decompress_files(src, files_to_copy, dst)

    assert os.listdir(dst) == ["dir1"]
    assert os.listdir(dst / "dir1") == ["file2"]


@pytest.mark.skipif(os.name == "nt", reason="Windows doesn't support symlinks")
def test_copy_decompress_files_v4(tmp_path):
    src = tmp_path / "src"
    src.mkdir()

    dst = tmp_path / "dst"
    dst.mkdir()

    Path(src / "file1").touch()
    Path(src / "dir1").mkdir()
    Path(src / "nested" / "nested").mkdir(parents=True)
    Path(src / "dir1" / "file2").touch()
    Path(src / "dir1" / "symlink1").symlink_to(src)

    copy_decompress_files(src / "dir1", "*", dst)

    assert os.listdir(dst) == ["file2"]


def test_copy_decompress_files_from_dir_warning(caplog):
    with caplog.at_level(WARNING):
        copy_decompress_files("fake", "file", "test")
    assert "Cannot find file" in caplog.text


@pytest.mark.skipif(os.name == "nt", reason="Windows doesn't support symlinks")
def test_copy_decompress_tree(tmp_path):
    src = tmp_path / "src"
    src.mkdir()

    dst = tmp_path / "dst"
    dst.mkdir()

    Path(src / "file1").touch()
    Path(src / "dir1").mkdir()
    Path(src / "dir1" / "dir2").mkdir()
    Path(src / "dir1" / "file2").touch()
    Path(src / "dir1" / "file1").touch()
    Path(src / "dir1" / "symlink1").symlink_to(src)

    copy_decompress_files(src, ["dir1/file2", "dir1/symlink1"], dst)

    assert (dst / "dir1" / "file2").exists()
    assert not (dst / "dir1" / "file1").exists()
    assert not (dst / "dir1" / "symlink1").exists()


@pytest.mark.skipif(os.name == "nt", reason="Windows doesn't support symlinks")
def test_copy_decompress_tree_v2(tmp_path):
    src = tmp_path / "src"
    src.mkdir()

    dst = tmp_path / "dst"
    dst.mkdir()

    Path(src / "dir1").mkdir()
    Path(src / "dir2" / "dir3").mkdir(parents=True)
    Path(src / "dir1" / "file2").touch()
    Path(src / "dir1" / "file1").touch()
    Path(src / "dir2" / "file1").touch()
    Path(src / "dir2" / "dir3" / "file1").touch()
    Path(src / "dir2" / "dir3" / "file2").touch()

    copy_decompress_files(src, Path("**", "file1"), dst)

    assert (dst / "dir1" / "file1").exists()
    assert (dst / "dir2" / "file1").exists()
    assert (dst / "dir2" / "dir3" / "file1").exists()

    assert not (dst / "dir1" / "file2").exists()
    assert not (dst / "dir2" / "dir3" / "file2").exists()


def test_load_yaml_calc_with_explicit_parent_path(tmp_path):
    parent = tmp_path / "parent.yaml"
    parent.write_text("settings:\n  inherited: true\n")
    child = tmp_path / "child.yaml"
    child.write_text(f'parent: "{parent.as_posix()}"\nsettings:\n  child: true\n')

    config = load_yaml_calc(child)

    assert config == {"settings": {"child": True, "inherited": True}}


def test_safe_decompress_dir_skips_disappearing_files(tmp_path, monkeypatch, caplog):
    disappearing_file = tmp_path / "output.gz"
    disappearing_file.touch()

    def raise_file_not_found(_path):
        raise FileNotFoundError

    monkeypatch.setattr("quacc.utils.files.decompress_file", raise_file_not_found)

    with caplog.at_level(DEBUG):
        safe_decompress_dir(tmp_path)

    assert f"Cannot find {disappearing_file.name}" in caplog.text


def test_load_yaml_calc_parent_inheritance(tmp_path, monkeypatch):
    preset_dir = tmp_path / "presets"
    preset_dir.mkdir()
    (preset_dir / "parent.yaml").write_text(
        "method: parent\nsettings:\n  system:\n    ecutwfc: 30\n    degauss: 0.01\n"
    )
    (preset_dir / "child.yaml").write_text(
        "parent: parent.yaml\nmethod: child\nsettings:\n  system:\n    ecutwfc: 40\n"
    )
    monkeypatch.chdir(tmp_path)

    config = load_yaml_calc(preset_dir / "child.yaml")

    assert config == {
        "method": "child",
        "settings": {"system": {"ecutwfc": 40, "degauss": 0.01}},
    }


def test_load_yaml_calc_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError, match="Cannot find"):
        load_yaml_calc(tmp_path / "missing.yaml")
