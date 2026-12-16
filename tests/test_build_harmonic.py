"""Generating supercells and rippled sheets, and writing them out."""


import os


import numpy as np


import pytest


from conftest import DATA


def test_ripple_series_reproduces_the_dft_cell_lengths(mos2):
    """Validation against the relaxed DFT geometries in data/.

    The reference dataset conserves its neutral-surface arc length, so the
    generator should land on the same cell lengths. What is left over is the
    genuine membrane relaxation DFT adds, and it is small.
    """
    from pyflex2d_fem.core.charges import FixedCharges
    from pyflex2d_fem.core.clusters import NeighbourShell
    from pyflex2d_fem.core.build import ripple_series
    from pyflex2d_fem.harmonic import FlexoCalculation

    series, _ = mos2
    result = FlexoCalculation(
        series,
        charge_model=FixedCharges({"Mo": 1.083, "S": -0.5415}),
        cluster_scheme=NeighbourShell("Mo", "S", cutoff=0.30),
    ).run()
    amps = np.array([f["Uz"].values["U0"] for f in result.fits])
    amps[0] = 0.0

    generated = ripple_series(series[0], np.abs(amps))
    l_gen = np.array([s.cell[0, 0] for s in generated])
    l_dft = np.array([s.cell[0, 0] for s in series])
    assert np.abs(l_gen / l_dft - 1).max() < 2e-3


# -------------------------------------------------------------- phase-free
def test_free_phase_mode_is_phase_invariant(mos2):
    """Sliding the ripple across the lattice must not move the answer."""
    from pyflex2d_fem.core.charges import FixedCharges
    from pyflex2d_fem.core.clusters import NeighbourShell
    from pyflex2d_fem.core.build import ripple_series
    from pyflex2d_fem.harmonic import FlexoCalculation

    series, _ = mos2
    amps = np.array([0.0, 0.05, 0.10, 0.15, 0.20])
    values = []
    for phase in (0.0, 0.6, np.pi / 2, 2.0):
        gen = ripple_series(series[0], amps, phase=phase)
        res = FlexoCalculation(
            gen,
            charge_model=FixedCharges({"Mo": 1.083, "S": -0.5415}),
            cluster_scheme=NeighbourShell("Mo", "S", cutoff=0.30),
            extrapolation_degree=1,
        ).run()
        values.append(res.extrapolations["f3131"].value)
    values = np.array(values)
    assert np.all(np.isfinite(values))
    assert abs(values.std() / values.mean()) < 0.01


def test_phase_locked_mode_breaks_off_phase(mos2):
    """Why free_phase is the default: the locked ansatz cannot fit a shifted ripple."""
    from pyflex2d_fem.core.charges import FixedCharges
    from pyflex2d_fem.core.clusters import NeighbourShell
    from pyflex2d_fem.core.build import ripple_series
    from pyflex2d_fem.harmonic import FlexoCalculation, sinusoidal_bending

    series, _ = mos2
    gen = ripple_series(series[0], [0.0, 0.05, 0.10, 0.15], phase=np.pi / 2)
    res = FlexoCalculation(
        gen,
        charge_model=FixedCharges({"Mo": 1.083, "S": -0.5415}),
        cluster_scheme=NeighbourShell("Mo", "S", cutoff=0.30),
        mode=sinusoidal_bending(free_phase=False),
        extrapolation_degree=1,
    ).run()
    assert not np.isfinite(res.extrapolations["f3131"].value)


def test_rigid_ion_bending_gives_a_smaller_coefficient(mos2):
    """Clamped-vs-relaxed decomposition, now possible because we can generate.

    An ideal rigid-ion isometric bend of the flat cell carries only the
    geometric part of the response. The DFT-relaxed series adds internal
    relaxation on top, and it is a sizeable, steady fraction.
    """
    from pyflex2d_fem.core.charges import FixedCharges
    from pyflex2d_fem.core.clusters import NeighbourShell
    from pyflex2d_fem.core.build import ripple_series
    from pyflex2d_fem.harmonic import FlexoCalculation

    series, _ = mos2
    charges = FixedCharges({"Mo": 1.083, "S": -0.5415})
    scheme = NeighbourShell("Mo", "S", cutoff=0.30)

    relaxed = FlexoCalculation(series, charge_model=charges,
                               cluster_scheme=scheme).run()
    amps = np.array([f["Uz"].values["U0"] for f in relaxed.fits])
    amps[0] = 0.0
    rigid = FlexoCalculation(ripple_series(series[0], np.abs(amps)),
                             charge_model=charges, cluster_scheme=scheme).run()

    f_rigid = rigid.extrapolations["f3131"].value
    f_relax = relaxed.extrapolations["f3131"].value
    assert f_rigid < 0 and f_relax < 0
    assert abs(f_rigid) < abs(f_relax)
    share = (f_relax - f_rigid) / f_relax
    assert 0.10 < share < 0.30


def test_e331_is_nonzero_even_for_an_ideal_ripple(mos2):
    """e331 is symmetry-forbidden, so whatever comes out is systematic error.

    An ideal, noiseless, isometric ripple still produces a sizeable e331 --
    confirming it measures the method's error floor rather than a material
    property. See TODO.md P0.
    """
    from pyflex2d_fem.core.charges import FixedCharges
    from pyflex2d_fem.core.clusters import NeighbourShell
    from pyflex2d_fem.core.build import ripple_series
    from pyflex2d_fem.harmonic import FlexoCalculation

    series, _ = mos2
    res = FlexoCalculation(
        ripple_series(series[0], [0.0, 0.05, 0.10, 0.15, 0.20]),
        charge_model=FixedCharges({"Mo": 1.083, "S": -0.5415}),
        cluster_scheme=NeighbourShell("Mo", "S", cutoff=0.30),
        extrapolation_degree=1,
    ).run()
    assert abs(res.extrapolations["e331"].value) > 1e-3


def test_generated_series_runs_end_to_end(tmp_path, mos2):
    """Generate -> write -> read -> analyse, the whole loop."""
    from pyflex2d_fem.core.charges import FixedCharges
    from pyflex2d_fem.core.clusters import NeighbourShell
    from pyflex2d_fem.core.io import read_poscar_series, write_poscar_series
    from pyflex2d_fem.core.build import ripple_series
    from pyflex2d_fem.harmonic import FlexoCalculation

    series, _ = mos2
    gen = ripple_series(series[0], [0.0, 0.06, 0.12, 0.18], name="generated")
    paths = write_poscar_series(str(tmp_path / "out"), gen)
    back = read_poscar_series(paths, amplitudes=gen.amplitudes)
    res = FlexoCalculation(
        back,
        charge_model=FixedCharges({"Mo": 1.083, "S": -0.5415}),
        cluster_scheme=NeighbourShell("Mo", "S", cutoff=0.30),
        extrapolation_degree=1,
    ).run()
    f = res.coefficients["f3131"]
    assert np.isfinite(f[1:]).all()
    assert np.all(f[1:] < 0)


def test_centring_is_a_pure_translation_and_cancels(mos2):
    """The shift is the same constant at every amplitude, so no coefficient moves."""
    from pyflex2d_fem.core.charges import FixedCharges
    from pyflex2d_fem.core.clusters import NeighbourShell
    from pyflex2d_fem.core.build import ripple_series
    from pyflex2d_fem.harmonic import FlexoCalculation

    series, _ = mos2
    amps = [0.0, 0.05, 0.10, 0.15, 0.20]
    out = {}
    for center in (True, False):
        out[center] = FlexoCalculation(
            ripple_series(series[0], amps, center=center),
            charge_model=FixedCharges({"Mo": 1.083, "S": -0.5415}),
            cluster_scheme=NeighbourShell("Mo", "S", cutoff=0.30),
            extrapolation_degree=1,
        ).run().extrapolations
    for name in ("f3131", "e331"):
        assert out[True][name].value == pytest.approx(
            out[False][name].value, rel=1e-12
        )

    # and the shift really is uniform across the series
    gen = ripple_series(series[0], amps)
    raw = ripple_series(series[0], amps, center=False)
    shifts = [
        (g.positions[:, 2] - r.positions[:, 2])
        for g, r in zip(gen, raw)
    ]
    for sh in shifts:
        np.testing.assert_allclose(sh, shifts[0][0], atol=1e-12)
