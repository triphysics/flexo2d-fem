import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

DATA = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data", "mos2_ripple.npz",
)


@pytest.fixture(scope="session")
def mos2():
    """The MoS2 ripple series and its Bader charge table."""
    from pyflex2d_fem.core.io import read_npz

    if not os.path.exists(DATA):
        pytest.skip(f"dataset missing: {DATA}")
    return read_npz(DATA)


@pytest.fixture(scope="session")
def mos2_result(mos2):
    from pyflex2d_fem.core.charges import FixedCharges
    from pyflex2d_fem.core.clusters import NeighbourShell
    from pyflex2d_fem.harmonic import FlexoCalculation

    series, _ = mos2
    return FlexoCalculation(
        series,
        charge_model=FixedCharges({"Mo": 1.083, "S": -0.5415}),
        cluster_scheme=NeighbourShell("Mo", "S", cutoff=0.30),
    ).run()


def square_sheet(n=6, a=0.25, charge=1.0):
    """A toy two-species square sheet, for cluster/charge tests."""
    from pyflex2d_fem.core.structure import Structure

    species, pos = [], []
    for i in range(n):
        species.append("A")
        pos.append([i * a, 0.0, 0.0])
        species.append("B")
        pos.append([(i + 0.5) * a, 0.0, 0.0])
    return Structure(
        species=species,
        positions=np.array(pos),
        cell=np.diag([n * a, 10.0, 10.0]),
        pbc=(True, False, False),
    )


# --------------------------------------------------------------------------
# No test may write into examples/
# --------------------------------------------------------------------------
#: Input files under `examples/` that are a *record* of what was run or what
#: will be run. A test that rewrites one of these is not merely impolite: it
#: silently changes what the next DFT run computes, and the damage outlives
#: the test run.
#:
#: This guard exists because it already happened. A test called
#: `write_relaxed_set` on `examples/` itself to assert that a plain
#: regeneration does not undo an MLIP seeding. It passed -- and then, with
#: the one-line mutation it was written to catch live during a
#: mutation-testing round, it un-seeded WSe2 and SnS2 for real. It caught the
#: mutation exactly as designed; reverting the source file did not revert the
#: data, and both materials were left with a PROVENANCE.md describing
#: geometries that were no longer on disk. Mutation testing turns every
#: repository-writing test into a loaded gun.
#:
#: So: hash them before the session and after, and name whatever moved.
_GUARDED = ("POSCAR", "POSCAR_*.vasp", "CONTCAR", "INCAR", "INCAR_*",
            "KPOINTS", "PROVENANCE.md")


def _input_fingerprint():
    import glob
    import hashlib
    import os

    root = os.path.join(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))), "examples")
    out = {}
    for pat in _GUARDED:
        for p in glob.glob(os.path.join(root, "**", pat), recursive=True):
            if not os.path.isfile(p):
                continue
            with open(p, "rb") as fh:
                out[p] = hashlib.md5(fh.read()).hexdigest()
    return out


@pytest.fixture(scope="session", autouse=True)
def _examples_are_read_only():
    """Fail the session if any test changed an input file under examples/."""
    before = _input_fingerprint()
    yield
    after = _input_fingerprint()
    changed = sorted(p for p in set(before) & set(after)
                     if before[p] != after[p])
    gone = sorted(set(before) - set(after))
    assert not (changed or gone), (
        "tests modified input files under examples/, which are the record of "
        "what was run:\n  "
        + "\n  ".join([f"changed: {p}" for p in changed]
                      + [f"deleted: {p}" for p in gone])
        + "\nUse tmp_path and monkeypatch the generator's HERE instead. "
          "Writing into\nthe repository from a test destroys it the moment "
          "the test runs under mutation.")
