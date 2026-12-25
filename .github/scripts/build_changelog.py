"""
Write the changelog fragments that are part of a release into CHANGELOG.md.

Usage: python .github/scripts/build_changelog.py <tag>
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

CHANGELOG = Path("CHANGELOG.md")
FRAGMENTS = Path("changelog.d")


def split_by_type(section: str) -> tuple[str, dict[str, str]]:
    """Split a version section into its title and the entries under each heading."""
    title, *parts = re.split(r"(?m)^(### .+)\n", section)
    return title, {
        heading: body.strip("\n")
        for heading, body in zip(parts[::2], parts[1::2], strict=True)
    }


def merge(old: str, new: str) -> str:
    """Append the entries of the `new` section to those of the `old` one."""
    title, entries = split_by_type(old)
    for heading, body in split_by_type(new)[1].items():
        entries[heading] = f"{entries[heading]}\n{body}" if heading in entries else body
    return title + "".join(f"{head}\n\n{body}\n\n" for head, body in entries.items())


def build(version: str) -> None:
    """Run towncrier, keeping anything already written for this version."""
    section = re.compile(rf"(?ms)^## \[{re.escape(version)}\].*?(?=^## \[|\Z)")
    old = section.search(CHANGELOG.read_text())
    if old:
        # towncrier refuses to add a second section for a version
        CHANGELOG.write_text(section.sub("", CHANGELOG.read_text()))

    subprocess.run(["towncrier", "build", "--yes", "--version", version], check=True)

    if old:
        text = CHANGELOG.read_text()
        new = section.search(text)[0]
        CHANGELOG.write_text(text.replace(new, merge(old[0], new)))


def main(tag: str) -> None:
    released = subprocess.run(
        ["git", "ls-tree", "-r", "--name-only", tag, "--", str(FRAGMENTS)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines()
    fragments = [path for path in FRAGMENTS.iterdir() if path.name != "README.md"]

    # Fragments merged after the release was tagged wait for the next one
    later = {
        path: path.read_text() for path in fragments if path.as_posix() not in released
    }
    if len(later) == len(fragments):
        sys.stdout.write(f"No changelog fragments to add for {tag}\n")
        return

    for path in later:
        path.unlink()
    try:
        build(tag.removeprefix("v"))
    finally:
        for path, text in later.items():
            path.write_text(text)


if __name__ == "__main__":
    main(sys.argv[1])
