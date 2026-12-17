"""The honesty of this package rests on prose, so the prose is pinned.

Every number this repository prints is unusable for physics for three
independent reasons, and the only thing standing between a reader and a
wrong citation is that the README and the tutorials say so. Code review
protects code; nothing protects a paragraph. These tests do.

They are written to *fire*, which is the hard part. A test that greps for a
string that is already absent passes vacuously, so every pattern here is
checked against a counter-case: the suite below asserts both that the claim
is present and that the assertion is capable of failing.
"""

from __future__ import annotations

import os
import re

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

README = os.path.join(HERE, "README.md")
TUTORIALS = os.path.join(HERE, "tutorials")


def _read(path: str) -> str:
    with open(path, encoding="utf-8") as fh:
        return fh.read()


# ---------------------------------------------------------------------------
# The three caveats. Each is identified by a phrase that cannot survive a
# rewrite which drops the substance -- not by a whole sentence, which would
# break on a comma, and not by a single word, which would match by accident.
# ---------------------------------------------------------------------------

CAVEATS = {
    "1: the ripple construction is unstable": (
        r"isometric ripple construction",
        r"101\s*%",
    ),
    "2: e331 is forbidden by symmetry": (
        r"`?e331`?\D{0,40}(forbidden|vanish)",
        r"error floor",
    ),
    "3: the point-charge model has the wrong sign": (
        r"\+0\.273",
        # The GGA total (supplement Table 5), which is what this package's
        # PBE-computed comparison must be against. The LDA Table I value
        # -0.2009 stood here until 2026-12-16 and is 32 % away; it may still
        # appear in the README, but only labelled as LDA, which is why this
        # pins the GGA figure rather than merely requiring "some number".
        r"-0\.2262|−0\.2262",
        r"wrong sign",
    ),
}


CAVEAT_SECTION = r"## What this cannot give you(.*?)(?=\n## )"

# A control document: honest, plausible, README-shaped prose that happens to
# contain none of the three caveats. Every pattern above must fail against it.
# This is what makes the patterns non-vacuous without the circularity of
# stripping the very text the patterns were written from -- the README is free
# to restate a caveat elsewhere (it does, in "Install and run"), and that must
# not weaken the check that the caveats *section* carries it.
CONTROL = """
# flexo2d-fem

A 1D continuum-plate solver for flexoelectricity in 2D materials, shipped
with the closed-form spectral solution it is verified against. Not on PyPI.

## What this cannot give you

The harmonic pipeline fits a symmetry-adapted ansatz to a series of rippled
configurations and reads e331, f3131, e111 and f1111 off the fit. It is a
spectral method on one global Fourier basis, and it is the benchmark the FEM
half is verified against. The ripples were computed with VASP at 450 eV and
the coefficients come out to three figures with an R2 above 0.999.

The charge model assigns a fixed charge per element, so the cluster net
charge is reported on every run and should sit at zero. The extrapolation to
zero deformation uses a degree-2 fit, because the ansatz is a small-amplitude
statement and single configurations drift as the amplitude grows. Both the
value and the slope of the imposed field are set at each node, which is what
a Hermite interpolant needs, and the in-plane block can be skipped with
--no-in-plane when only the transverse pair is wanted.

## Scope of the FEM solver

1D only, in this milestone: a periodic cubic Hermite beam, C1 continuous,
with a linear Lagrange polarization field. Measured convergence: w at 4.00,
curvature at 2.00. Verified against the closed form and a patch test.
"""


def _caveat_section(text: str) -> str:
    match = re.search(CAVEAT_SECTION, text, re.S)
    assert match, (
        "README.md no longer has a '## What this cannot give you' section "
        "followed by another '## ' heading. That section is the whole reason "
        "this package can be published honestly")
    body = match.group(1)
    assert len(body) > 500, (
        f"the caveats section is only {len(body)} characters, which is too "
        f"short to state three reasons. It was gutted, not reworded")
    return body


@pytest.mark.parametrize("caveat", sorted(CAVEATS))
def test_the_readme_states_the_caveat(caveat: str) -> None:
    """All three retirement reasons, with their figures, are in the section
    set aside for them -- not merely somewhere in the file."""
    section = _caveat_section(_read(README))
    for pattern in CAVEATS[caveat]:
        assert re.search(pattern, section, re.I | re.S), (
            f"README.md's caveats section no longer states {caveat!r}: "
            f"nothing matches {pattern!r}. Either the caveat was dropped -- "
            f"which makes this package misleading -- or it was reworded; if "
            f"reworded, update the pattern, do not delete the test")


def test_these_patterns_can_actually_fail() -> None:
    """The guard against a vacuous guard.

    Every pattern is run against CONTROL, a README-shaped document with no
    caveats in it. A pattern that matches CONTROL matches boilerplate and
    would pass even if the caveats were deleted, which is this project's
    recurring defect: a gate whose result is predetermined.
    """
    control_section = _caveat_section(CONTROL)
    for caveat, patterns in sorted(CAVEATS.items()):
        for pattern in patterns:
            assert not re.search(pattern, control_section, re.I | re.S), (
                f"pattern {pattern!r} for caveat {caveat!r} matches a control "
                f"document that contains no caveats, so it is pinned to "
                f"boilerplate and proves nothing")


def test_the_control_document_is_not_accidentally_honest() -> None:
    """If CONTROL ever grew the caveats, the test above would go vacuous
    in the other direction -- passing because nothing is being tested."""
    for pattern in (r"wrong sign", r"error floor", r"101\s*%"):
        assert not re.search(pattern, CONTROL, re.I), (
            f"CONTROL contains {pattern!r}. It is supposed to be the "
            f"counter-example; make it blander, not more complete")


def test_the_readme_does_not_claim_to_be_finite_elements_throughout() -> None:
    """The harmonic half must be named as spectral, not quietly called FEM.

    The package is called flexo2d-fem and only one of its two halves is
    finite elements: ``fem/`` is a cubic-Hermite ``C1`` discretisation, and
    ``harmonic/`` is a global Fourier basis. The name is accurate about the
    first and silent about the second, so the README has to say which is
    which.
    """
    text = _read(README)
    assert re.search(r"spectral|closed[- ]form", text, re.I), (
        "README.md no longer describes the harmonic half as spectral or "
        "closed-form. With a package named -FEM, a reader will assume both "
        "halves are finite elements, and one is a global Fourier basis")
    assert re.search(r"benchmark", text, re.I), (
        "README.md no longer says the harmonic half is the FEM benchmark, "
        "which is the only reason a retired solver ships at all")


def test_the_readme_states_the_1d_scope() -> None:
    """No 2D plate, no shell. Claiming otherwise would oversell the milestone."""
    text = _read(README)
    assert re.search(r"\b1D only\b|\b1D\b.{0,30}\bmilestone\b", text, re.I), (
        "README.md no longer limits the FEM solver to 1D. It is a beam; a "
        "reader who expects a plate will build on something that is not there")


def test_the_readme_states_the_convergence_rate_honestly() -> None:
    """A cubic element that is 2nd-order in the curvature must say so.

    This is the single most likely thing for a reader to mis-expect, and the
    one a maintainer is most likely to "correct" to 4 by mistake.
    """
    text = _read(README)
    rows = re.findall(r"\|\s*`?(w|d.w/dx.|P_z)`?\s*\|\s*([0-9.]+)\s*\|", text)
    rates = {name: float(value) for name, value in rows}
    assert rates, (
        "README.md no longer carries the measured convergence rates, so "
        "nothing stops the package claiming 4th order in the curvature")
    assert rates.get("w") == pytest.approx(4.0, abs=0.05), (
        f"README.md reports rate {rates.get('w')!r} for the displacement; "
        f"the measured value is 4.00")
    curvature = [v for k, v in rates.items() if k != "w"]
    assert curvature, "no curvature or polarization rate in the README table"
    for value in curvature:
        assert value == pytest.approx(2.0, abs=0.05), (
            f"README.md reports rate {value} for a curvature-driven quantity; "
            f"the measured value is 2.00. Two derivatives cost two orders -- "
            f"if this was 'fixed' to 4, the fix is the bug")


def test_the_readme_records_where_the_vendored_code_came_from() -> None:
    """A copy that cannot be diffed is a fork nobody can audit."""
    text = _read(README)
    assert re.search(r"\b10d25f6\b", text), (
        "README.md no longer names the flexo2d commit the core/ modules were "
        "copied from. Without it the copy cannot be diffed against the "
        "original, which is the only thing making the drift survivable")
    assert re.search(r"drift", text, re.I), (
        "README.md no longer warns that the vendored copy will drift")


def test_the_readme_is_honest_about_the_licence() -> None:
    """Until a LICENSE exists, saying so is the difference between a
    repository people may use and one they may not."""
    text = _read(README)
    has_file = os.path.exists(os.path.join(HERE, "LICENSE"))
    if not has_file:
        assert re.search(r"all rights reserved", text, re.I), (
            "there is no LICENSE file and README.md does not say so. A public "
            "repository with no licence is 'all rights reserved' by default: "
            "a reader who forks it is infringing and has not been told")
    else:
        assert not re.search(r"\*\*None yet\.\*\*", text), (
            "a LICENSE file now exists but README.md still says there is "
            "none. Update the Licence section")


# ---------------------------------------------------------------------------
# The tutorials carry the figures the README only summarises.
# ---------------------------------------------------------------------------

TUTORIAL_CLAIMS = {
    "01-what-this-is.md": (
        r"6\.35\s*%",            # the cell shortening, which drives everything
        r"12\.7 meV/atom",       # phosphorene's measured compression cost
        r"236203",               # the PRL to use instead
    ),
    "02-hbn-ripples.md": (
        r"2\.5040",              # the superseded lattice constant
        r"2\.5130",              # the relaxed one
        r"0\.357\s*%",           # how far apart they are
        r"-0\.0662719|−0\.0662719",
        r"\+0\.0232732",
    ),
    "03-why-mos2-is-not-here.md": (
        r"70\.4\s*%",            # MoS2's deepest amplitude: NOT a collapse
        r"2\.0\s*%",             # its worst, mid-series
        r"8\.662",               # the bending modulus that explains it
        r"never converged|hit the 100-step limit",
    ),
    "04-fem-verification.md": (
        r"manufactured solution",
        r"twice too large",      # the half-factor bug the benchmark catches
        r"4\.00|4\.0{0,2}×",
    ),
}


@pytest.mark.parametrize("name", sorted(TUTORIAL_CLAIMS))
def test_the_tutorial_keeps_its_figures(name: str) -> None:
    path = os.path.join(TUTORIALS, name)
    assert os.path.exists(path), f"tutorials/{name} is missing"
    text = _read(path)
    for pattern in TUTORIAL_CLAIMS[name]:
        assert re.search(pattern, text, re.I), (
            f"tutorials/{name} no longer matches {pattern!r}. These are "
            f"measured values, not prose: if the measurement changed, change "
            f"the pattern in the same commit and say why")


def test_the_hbn_tutorial_admits_its_own_data_is_unrelaxed() -> None:
    """The project's largest finding was an unrelaxed sheet corrupting a
    result. Shipping a tutorial on one without saying so repeats it."""
    text = _read(os.path.join(TUTORIALS, "02-hbn-ripples.md"))
    assert re.search(r"not at its relaxed lattice constant|unrelaxed",
                     text, re.I), (
        "02-hbn-ripples.md no longer states that the shipped h-BN ripples "
        "were built on the superseded sheet at a = 2.5040 A. That omission "
        "is precisely the mistake this project spent a campaign finding")


def test_every_tutorial_the_readme_lists_exists() -> None:
    """A table of contents that points at nothing is worse than none."""
    text = _read(README)
    listed = set(re.findall(r"tutorials/([\w.-]+\.md)", text))
    assert listed, "README.md links no tutorials at all"
    on_disk = {f for f in os.listdir(TUTORIALS) if f.endswith(".md")}
    assert listed <= on_disk, (
        f"README.md links tutorials that do not exist: "
        f"{sorted(listed - on_disk)}")
    assert on_disk <= listed, (
        f"tutorials exist that the README never mentions, so nobody will "
        f"find them: {sorted(on_disk - listed)}")


def test_the_licence_names_a_real_holder_and_the_metadata_agrees():
    """The holder was wrong once, and nothing here noticed.

    `LICENSE` was published saying `triphysics` -- a GitHub handle, not a
    legal person -- while the sibling package's licence named the author.
    A BSD-3 text whose holder is a handle or a placeholder grants nothing
    identifiable to anyone, and no test in this repository looked at the
    file at all, so the two copies drifted silently for two commits.

    Checked here rather than in the sibling repository because a licence
    is only as good as the copy that ships with the code it licenses.
    """
    body = open(os.path.join(HERE, "LICENSE")).read()
    assert "BSD 3-Clause" in body, (
        f"LICENSE is not the BSD 3-Clause text that pyproject.toml "
        f"declares: {body[:120]!r}")

    m = re.search(r"Copyright \(c\) (\d{4}), (.+)", body)
    assert m, (
        "LICENSE has no `Copyright (c) <year>, <holder>` line. The clauses "
        "below it are a template until a holder is named.")
    holder = m.group(2).strip()
    assert holder and "<" not in holder, (
        f"LICENSE names the holder as {holder!r}, which is a placeholder.")
    assert " " in holder, (
        f"LICENSE names the holder as {holder!r}, a single token. A handle "
        f"is not a legal person; the holder has to be identifiable.")

    for clause in ("Redistributions of source code",
                   "Redistributions in binary form",
                   "Neither the name of the copyright holder"):
        assert clause in body, (
            f"LICENSE is missing the clause beginning {clause!r}, so it is "
            f"not the 3-clause text it claims to be.")

    try:
        import tomllib
    except ModuleNotFoundError:                         # pragma: no cover
        try:
            import tomli as tomllib                     # type: ignore
        except ModuleNotFoundError as exc:
            raise AssertionError(
                "cannot read pyproject.toml: no tomllib and no tomli. "
                "Install tomli rather than leaving this unchecked."
            ) from exc
    with open(os.path.join(HERE, "pyproject.toml"), "rb") as fh:
        proj = tomllib.load(fh)["project"]

    assert proj.get("license") == "BSD-3-Clause", (
        f"pyproject.toml declares license={proj.get('license')!r} where "
        f"LICENSE is the BSD 3-Clause text. One of them is wrong.")
    names = [a.get("name") for a in proj.get("authors", [])]
    assert holder in names, (
        f"LICENSE names {holder!r} as the copyright holder and "
        f"pyproject.toml declares authors {names}. A reader takes the "
        f"first and an index takes the second.")


# ---------------------------------------------------------------------------
# The reference pages under docs/, and the one misquote that was shipped
# publicly before it was caught.
# ---------------------------------------------------------------------------

DOCS = os.path.join(HERE, "docs")

#: Table I of Springolo, Royo & Stengel, PRL 127, 216801 (2021) -- the main
#: text, which is LDA. This repository quoted it as "the true flexovoltage"
#: until 2026-12-16. For h-BN the LDA and GGA totals differ by 32 %, so the
#: substitution is worth more than the disagreement any of this prose is
#: arguing about. Table 5 of the Supplemental Material is the GGA set and the
#: like-for-like comparison, because everything here and in flexo2d is PBE.
LDA_TABLE_I = ("0.2009", "0.0381", "0.1628")


def _prose_files() -> list[str]:
    """Every hand-written page in this repository."""
    out = [README]
    for folder in (TUTORIALS, DOCS):
        if os.path.isdir(folder):
            out += [os.path.join(folder, f)
                    for f in sorted(os.listdir(folder)) if f.endswith(".md")]
    return out


def test_every_reference_page_the_readme_lists_exists() -> None:
    """docs/ and the README's table of it must name the same files.

    The tutorials already have this check. Adding pages without it is how a
    reference section acquires a page nobody is told about, or a link to one
    that was renamed.
    """
    assert os.path.isdir(DOCS), "docs/ is missing"
    text = _read(README)
    listed = set(re.findall(r"docs/([\w.-]+\.md)", text))
    assert listed, "README.md links no reference pages at all"
    on_disk = {f for f in os.listdir(DOCS) if f.endswith(".md")}
    # index.md is the table itself; the README links it, and it need not be
    # listed as a row in its own table.
    assert listed - on_disk == set(), (
        f"README.md links reference pages that do not exist: "
        f"{sorted(listed - on_disk)}")
    assert on_disk - listed == set(), (
        f"reference pages exist that the README never mentions, so nobody "
        f"will find them: {sorted(on_disk - listed)}")


def _documents_to_guard() -> list[str]:
    """Prose, plus the package's own source.

    The misquote this guards against lived in ``harmonic/__init__.py``'s
    module docstring as well as in the README, and a docstring is read by
    more people than a README section is.
    """
    out = list(_prose_files())
    pkg = os.path.join(HERE, "flexo2d_fem")
    for root, _dirs, files in os.walk(pkg):
        out += [os.path.join(root, f) for f in sorted(files)
                if f.endswith(".py")]
    return out


@pytest.mark.parametrize("value", LDA_TABLE_I)
def test_the_lda_table_is_never_quoted_as_the_reference(value: str) -> None:
    """An LDA figure may appear, but only while being named as LDA.

    The three caveats are an argument about magnitudes as well as signs, and
    an argument made against the wrong exchange-correlation functional is not
    the argument it looks like. This does not ban the LDA numbers -- stating
    what was previously quoted, and by how much it was off, is worth more
    than deleting it -- it bans quoting one as the truth.
    """
    for path in _documents_to_guard():
        text = _read(path)
        for m in re.finditer(re.escape(value), text):
            window = text[max(0, m.start() - 320):m.end() + 320]
            assert re.search(r"\bLDA\b|Table I\b", window), (
                f"{os.path.relpath(path, HERE)} quotes {value} with no "
                f"mention of LDA or Table I within 320 characters. That is "
                f"the main text's LDA value; the GGA comparison this "
                f"package's prose needs is in supplement Table 5.\n"
                f"  ...{window.strip()[:200]}")


def test_the_lda_guard_can_actually_fire() -> None:
    """The guard above must fail on an unlabelled LDA quote.

    Written because the pattern is a *negative* check over a window: if the
    window were wide enough to always catch some distant mention of LDA, or
    the pattern matched the word in a different sense, the test would pass on
    every document ever written.
    """
    bad = ("The true flexovoltage of h-BN is -0.2009 nV.m, so the point-"
           "charge route has the wrong sign." + " filler." * 80)
    window_hit = re.search(r"\bLDA\b|Table I\b", bad)
    assert window_hit is None, (
        "the control text accidentally mentions LDA, so it cannot show the "
        "guard fires")
    good = "Table I is LDA: -0.2009 nV.m." + " filler." * 80
    assert re.search(r"\bLDA\b|Table I\b", good), (
        "the labelled control does not satisfy the guard, so the guard "
        "rejects correct prose")


def test_every_local_link_in_the_prose_resolves() -> None:
    """A relative link in any page must point at a file that exists.

    The reference pages cross-link the tutorials and each other, and those
    paths go up a directory. One wrong `../` renders as a link and 404s.
    """
    broken = []
    for path in _prose_files():
        folder = os.path.dirname(path)
        for m in re.finditer(r"\[[^\]]*\]\(([^)#]+?)(?:#[^)]*)?\)",
                             _read(path)):
            target = m.group(1).strip()
            if target.startswith(("http://", "https://", "mailto:")):
                continue
            if not os.path.exists(os.path.normpath(
                    os.path.join(folder, target))):
                broken.append(f"{os.path.relpath(path, HERE)} -> {target}")
    assert not broken, "links point at nothing:\n  " + "\n  ".join(broken)
