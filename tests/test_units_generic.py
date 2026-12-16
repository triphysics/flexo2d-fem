"""Unit tests for the generic machinery, with no reference to MoS2."""


import numpy as np


import pytest


import sympy as sp


from conftest import square_sheet


# ------------------------------------------------------------------- fitting
def test_ansatz_rejects_nonlinear_parameters():
    from pyflex2d_fem.harmonic import Ansatz

    x, a = sp.symbols("x a")
    with pytest.raises(ValueError, match="not linear"):
        Ansatz(sp.sin(a * x), (a,), x)


def test_ansatz_rejects_parameter_free_term():
    from pyflex2d_fem.harmonic import Ansatz

    x, a = sp.symbols("x a")
    with pytest.raises(ValueError, match="parameter-free term"):
        Ansatz(a * x + 3, (a,), x)


def test_linear_fit_recovers_exact_parameters():
    from pyflex2d_fem.harmonic import Ansatz, fit_linear
    from pyflex2d_fem.harmonic.modes import K, X

    a, b = sp.symbols("a b")
    ansatz = Ansatz(a * sp.sin(K * X) + b * sp.cos(K * X), (a, b), X)
    k = 1.37
    x = np.linspace(0, 2 * np.pi / k, 23, endpoint=False)
    y = 0.3 * np.sin(k * x) - 1.2 * np.cos(k * x)
    fit = fit_linear(ansatz, x, y, {K: k}, name="t")
    assert fit["a"] == pytest.approx(0.3, abs=1e-12)
    assert fit["b"] == pytest.approx(-1.2, abs=1e-12)
    assert fit.r_squared == pytest.approx(1.0, abs=1e-12)
    assert fit.rmse < 1e-12


def test_linear_fit_needs_enough_points():
    from pyflex2d_fem.harmonic import Ansatz, fit_linear
    from pyflex2d_fem.harmonic.modes import K, X

    a, b = sp.symbols("a b")
    ansatz = Ansatz(a * sp.sin(K * X) + b * sp.cos(K * X), (a, b), X)
    with pytest.raises(ValueError, match="data points for"):
        fit_linear(ansatz, [0.0], [0.0], {K: 1.0})


# --------------------------------------------------------------------- modes
def test_mode_detects_an_unexcited_coefficient():
    from pyflex2d_fem.harmonic import Ansatz, DeformationMode, Relation
    from pyflex2d_fem.harmonic.modes import K, X

    U0, dzc, f = sp.symbols("U0 dzc f", real=True)
    disp = {"Uz": Ansatz(U0 * sp.cos(K * X), (U0,), X)}
    pol = {"Pz": Ansatz(dzc * sp.cos(K * X), (dzc,), X)}
    # a relation whose coefficient multiplies something identically zero
    mode = DeformationMode(
        "bad", disp, pol,
        [Relation("Pz", f * sp.diff(disp["Uz"].expression, X, 4) * 0, (f,))],
    )
    with pytest.raises(ValueError, match="could not determine"):
        mode.solve()


def test_mode_rejects_a_nonperiodic_relation():
    from pyflex2d_fem.harmonic import Ansatz, DeformationMode, Relation
    from pyflex2d_fem.harmonic.modes import K, X

    U0, dzc, f = sp.symbols("U0 dzc f", real=True)
    disp = {"Uz": Ansatz(U0 * X, (U0,), X)}
    pol = {"Pz": Ansatz(dzc * sp.cos(K * X), (dzc,), X)}
    mode = DeformationMode(
        "bad", disp, pol, [Relation("Pz", f * disp["Uz"].expression, (f,))]
    )
    with pytest.raises(ValueError, match="not .*captured by harmonics"):
        mode.solve()


def test_mode_can_switch_off_a_block():
    from pyflex2d_fem.harmonic import sinusoidal_bending

    only_z = sinusoidal_bending(in_plane=False)
    assert set(only_z.solve()) == {"f3131", "e331"}
    only_x = sinusoidal_bending(out_of_plane=False)
    assert set(only_x.solve()) == {"f1111", "e111"}
    with pytest.raises(ValueError, match="at least one"):
        sinusoidal_bending(in_plane=False, out_of_plane=False)


def test_mode_records_over_determination_as_a_check():
    """The uniform term is kept as a cross-check, never as the estimator."""
    from pyflex2d_fem.harmonic import sinusoidal_bending

    for free_phase in (True, False):
        det = sinusoidal_bending(free_phase=free_phase).solve()["e111"]
        assert "const" not in det.from_harmonic
        assert [t for t, _ in det.alternatives] == ["Px:const"]

    # the phase-locked solve determines each coefficient from one harmonic
    assert sinusoidal_bending(free_phase=False).solve()[
        "e111"].from_harmonic == "Px:cos(2kx)"
    # the phase-free solve needs them jointly
    assert sinusoidal_bending().solve()["e111"].from_harmonic.startswith("joint")


# ------------------------------------------------------------- extrapolation
def test_extrapolation_recovers_a_known_polynomial():
    from pyflex2d_fem.harmonic import extrapolate

    amp = np.arange(1.0, 9.0)
    vals = 3.0 - 0.5 * amp + 0.25 * amp**2
    ex = extrapolate("c", amp, vals, degree=2)
    assert ex.value == pytest.approx(3.0, abs=1e-10)
    assert ex.r_squared == pytest.approx(1.0, abs=1e-12)
    assert ex.n_used == 8


def test_extrapolation_degrades_gracefully():
    from pyflex2d_fem.harmonic import extrapolate

    amp = np.array([1.0, 2.0])
    ex = extrapolate("c", amp, np.array([1.0, 2.0]), degree=2)
    assert ex.degree == 1
    assert "degree reduced" in ex.note
    assert ex.value == pytest.approx(0.0, abs=1e-12)

    none = extrapolate("c", amp, np.array([np.nan, np.nan]))
    assert not np.isfinite(none.value)
    assert "no configuration" in none.note


def test_resolvable_mask_drops_small_denominators():
    from pyflex2d_fem.harmonic import resolvable_mask

    vals = np.array([1.0, 1.0, 1.0, 1.0])
    den = np.array([1e-6, 0.01, 0.5, 1.0])
    mask = resolvable_mask(vals, den, rel_floor=0.05)
    assert mask.tolist() == [False, False, True, True]


def test_resolvable_mask_uses_signal_to_noise():
    from pyflex2d_fem.harmonic import resolvable_mask

    vals = np.ones(3)
    den = np.array([1.0, 1.0, 1.0])
    se = np.array([0.5, 0.01, 0.001])
    mask = resolvable_mask(vals, den, se, min_snr=10.0, rel_floor=0.0)
    assert mask.tolist() == [False, True, True]


def test_long_extrapolation_is_flagged():
    from pyflex2d_fem.harmonic import extrapolate

    amp = np.arange(11.0)
    vals = np.where(amp >= 4, 1.0 + 0.01 * amp, np.nan)
    ex = extrapolate("c", amp, vals, degree=2)
    assert ex.n_used == 7
    assert ex.reach == pytest.approx(4.0 / 6.0)
    assert ex.is_long_extrapolation
    assert "degree-dependent" in ex.summary()


def test_short_extrapolation_is_not_flagged():
    from pyflex2d_fem.harmonic import extrapolate

    amp = np.arange(1.0, 11.0)
    ex = extrapolate("c", amp, 1.0 + 0.01 * amp, degree=2)
    assert ex.reach == pytest.approx(1.0 / 9.0)
    assert not ex.is_long_extrapolation
    assert "degree-dependent" not in ex.summary()
