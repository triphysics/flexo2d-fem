"""The package's name must be the same in every place that states it.

This package once spelled itself four different ways at the same time: the
working directory said one thing, the git remote another, the import package a
third and ``pyproject.toml`` a fourth. Nothing was watching, so nothing
complained, and the drift was only noticed when somebody asked whether the
name made sense at all.

Each slot below is read from a different source of truth, so agreement here
is not a tautology: ``pyproject.toml`` is parsed, the package is found on
disk, the README's first heading is read as text, and the remote is asked of
git. A rename that misses one of them fails this file.
"""

from __future__ import annotations

import pathlib
import re
import subprocess
import tomllib

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent

#: The one spelling. Hyphenated for the human-facing slots (directory, repo,
#: distribution, title); the import package is this with ``-`` as ``_``,
#: because a hyphen is not legal in a Python identifier.
NAME = "flexo2d-fem"
IMPORT_NAME = NAME.replace("-", "_")


def _normalise(text: str) -> str:
    """Fold the one spelling difference that is legitimate, and no other.

    ``_`` folds to ``-`` because a hyphen cannot appear in a Python
    identifier, so the import package has no choice but to differ there.

    Case does **not** fold. It used to, and that hid a real drift: the GitHub
    repository was briefly ``flexo2D-fem`` while all five other slots said
    ``flexo2d-fem``, and because this function lowercased first, the guard
    reported agreement. Case-insensitive comparison is right for *resolving* a
    name -- GitHub does redirect -- and wrong for *checking* one.
    """
    return text.strip().replace("_", "-")


def test_the_distribution_name_is_the_name():
    data = tomllib.loads((ROOT / "pyproject.toml").read_text())
    assert _normalise(data["project"]["name"]) == NAME, (
        f"pyproject.toml declares {data['project']['name']!r}")


def test_the_import_package_on_disk_is_the_name():
    assert (ROOT / IMPORT_NAME / "__init__.py").is_file(), (
        f"there is no {IMPORT_NAME}/__init__.py; the package directory on "
        f"disk is {[p.name for p in ROOT.iterdir() if (p / '__init__.py').is_file()]}")


def test_the_declared_packages_are_the_ones_on_disk():
    """A rename that moves the directory but not the declaration ships nothing."""
    data = tomllib.loads((ROOT / "pyproject.toml").read_text())
    declared = data["tool"]["setuptools"]["packages"]
    assert declared, "pyproject.toml declares no packages at all"
    for pkg in declared:
        path = ROOT / pathlib.Path(*pkg.split("."))
        assert (path / "__init__.py").is_file(), (
            f"pyproject.toml declares the package {pkg!r}, which is not on "
            f"disk at {path.relative_to(ROOT)}/__init__.py")
    assert any(_normalise(p.split(".")[0]) == NAME for p in declared), (
        f"none of the declared packages {declared} is the package itself")


def test_the_readme_title_is_the_name():
    first = (ROOT / "README.md").read_text().splitlines()[0]
    assert first.startswith("# "), f"README.md does not open with a heading: {first!r}"
    assert _normalise(first[2:]) == NAME, (
        f"README.md is titled {first[2:].strip()!r}")


def test_the_repository_url_is_the_name():
    data = tomllib.loads((ROOT / "pyproject.toml").read_text())
    url = data["project"]["urls"]["Repository"]
    assert _normalise(url.rstrip("/").rsplit("/", 1)[-1]) == NAME, (
        f"pyproject.toml's Repository URL ends in "
        f"{url.rsplit('/', 1)[-1]!r}, not {NAME!r}: {url}")


def test_the_console_script_is_named_for_the_package():
    """A stale entry point is the one slot a user types, so it must not lag."""
    data = tomllib.loads((ROOT / "pyproject.toml").read_text())
    scripts = data.get("project", {}).get("scripts", {})
    assert scripts, "pyproject.toml declares no console scripts"
    for script, target in scripts.items():
        assert script.startswith(NAME), (
            f"the console script {script!r} does not begin with {NAME!r}")
        module = target.split(":")[0]
        assert module.split(".")[0] == IMPORT_NAME, (
            f"the console script {script!r} points at {module!r}, which is "
            f"not in {IMPORT_NAME}")


def test_the_git_remote_is_the_name():
    """Skipped rather than failed where git or the remote is absent.

    This reads the *local* remote URL. The name GitHub itself considers
    canonical is a different thing and is only visible over the network, so no
    test here can see it; what reveals a mismatch there is the
    ``remote: This repository moved.`` notice git prints on push. Read that
    line when it appears rather than assuming this test covers it.
    """
    try:
        r = subprocess.run(["git", "remote", "get-url", "origin"], cwd=ROOT,
                           capture_output=True, text=True, timeout=20)
    except (OSError, subprocess.SubprocessError) as exc:   # pragma: no cover
        pytest.skip(f"git is not usable here: {exc}")
    if r.returncode != 0:
        pytest.skip(f"no origin remote configured: {r.stderr.strip()}")
    slug = re.sub(r"\.git$", "", r.stdout.strip()).rsplit("/", 1)[-1]
    assert _normalise(slug) == NAME, (
        f"the origin remote is {r.stdout.strip()}, whose repository is "
        f"{slug!r} and not {NAME!r}")


def test_this_file_would_notice_a_disagreement():
    """The positive control: the comparison is not vacuous.

    Every test above compares a slot against ``NAME``. If ``_normalise`` were
    lax enough to fold anything into anything, they would all pass on a
    package called something else entirely.
    """
    assert _normalise("pyFlex2D-FEM") != NAME
    assert _normalise("flexo2d") != NAME
    # The one that actually got through: a single capital letter. If this
    # folds onto NAME, every test above is blind to casing drift.
    assert _normalise("flexo2D-fem") != NAME, (
        "_normalise is case-insensitive again; it hid a real mismatch once")
    assert _normalise("flexo2d_fem") == NAME, (
        "the import spelling must fold onto the hyphenated one, or "
        "test_the_declared_packages_are_the_ones_on_disk cannot pass")
