"""The verification that justifies shipping both solvers in one package.

:mod:`pyflex2d_fem.harmonic` solves the flexoelectric beam problem on a global
Fourier basis and returns a *closed form*. :mod:`pyflex2d_fem.fem` discretises
the same problem into C1 elements and solves it numerically. The closed form
is therefore an exact answer to compare the element implementation against,
which is the standard way an FEM code is established as correct.

The comparison is run at ``a = 1, c = 0``, where the functional in
:mod:`~pyflex2d_fem.fem.solve` reduces exactly to the harmonic solver's
constitutive law ``P_z = (f3131/2) w''``. That is a statement about matching
two conventions, not a claim about any sheet's inverse susceptibility.
"""

from __future__ import annotations

import numpy as np
import pytest

from pyflex2d_fem.fem import (PeriodicMesh, analytic_polarization_amplitude,
                              polarization_for_prescribed_w,
                              prescribe_cosine)

#: h-BN's own ripple cell and fitted coefficient, so the verification runs at
#: the scale the package is actually used at rather than at 1.0 of everything.
L_HBN = 2.16853          # nm, the 21.685 A axial cell of examples/hBN/ripples
F_HBN = -0.0663          # e.nm^2, the extrapolated f3131 of tutorial 02


def cosine_amplitude(p: np.ndarray, x: np.ndarray, k: float) -> float:
    """Project a nodal field onto ``cos(kx)`` to read off its amplitude."""
    return 2.0 * float(np.mean(p * np.cos(k * x)))


@pytest.mark.parametrize("c", [0.0, 0.02, 0.2])
def test_the_recovered_polarization_converges_to_the_closed_form(c):
    """At 256 elements the FEM amplitude must match the analytic one to 1e-4
    relative, for three different polarization-gradient strengths.

    ``c`` is varied because ``c = 0`` alone is a weak test: there the
    polarization equation is an L2 projection, and a coupling matrix that is
    wrong by a constant factor would still converge -- to the wrong number,
    but smoothly. With ``c > 0`` the analytic response is screened by
    ``1/(1 + (c/a)k^2)``, a different function of the parameters, so the same
    coupling matrix has to be right in two independent regimes.
    """
    k = 2.0 * np.pi / L_HBN
    want = analytic_polarization_amplitude(0.05, k, a=1.0, f=F_HBN, c=c)
    mesh = PeriodicMesh(L_HBN, 256)
    p = polarization_for_prescribed_w(mesh, prescribe_cosine(mesh, 0.05),
                                      a=1.0, f=F_HBN, c=c)
    got = cosine_amplitude(p, mesh.x, k)
    assert got == pytest.approx(want, rel=1e-4), (
        f"c={c}: FEM gives P0 = {got:.8e} where the closed form is "
        f"{want:.8e}, {abs(got / want - 1):.2e} relative")


def test_the_polarization_is_a_cosine_and_not_merely_the_right_size():
    """Matching one amplitude is not matching a field.

    A solver that returned the correct peak value with the wrong shape -- a
    sawtooth, a shifted cosine, a cosine of the wrong wavenumber -- would pass
    the amplitude test above. This asserts the whole nodal field against
    ``P0 cos(kx)`` pointwise.
    """
    k = 2.0 * np.pi / L_HBN
    mesh = PeriodicMesh(L_HBN, 256)
    p = polarization_for_prescribed_w(mesh, prescribe_cosine(mesh, 0.05),
                                      a=1.0, f=F_HBN)
    want = analytic_polarization_amplitude(0.05, k, a=1.0, f=F_HBN)
    assert p == pytest.approx(want * np.cos(k * mesh.x),
                              rel=2e-4, abs=1e-9 + 2e-4 * abs(want))


@pytest.mark.parametrize("n_periods", [1, 2, 3])
def test_more_periods_in_the_cell_still_match(n_periods):
    """``k`` enters the answer squared, so a wavenumber mistake is quadratic
    and shows up fastest when the cell holds several periods."""
    k = 2.0 * np.pi * n_periods / L_HBN
    want = analytic_polarization_amplitude(0.05, k, a=1.0, f=F_HBN)
    mesh = PeriodicMesh(L_HBN, 512)
    p = polarization_for_prescribed_w(
        mesh, prescribe_cosine(mesh, 0.05, n_periods=n_periods),
        a=1.0, f=F_HBN)
    assert cosine_amplitude(p, mesh.x, k) == pytest.approx(want, rel=1e-3)


def test_the_response_is_linear_in_amplitude_and_in_the_coefficient():
    """Both must scale exactly, on any mesh, because the system is linear.

    This holds at *coarse* resolution too, where the amplitude is still wrong
    by percent -- linearity is a property of the operator, not of the
    discretisation error -- so it separates "the solve is linear" from "the
    solve has converged".
    """
    mesh = PeriodicMesh(L_HBN, 12)
    w1 = prescribe_cosine(mesh, 0.05)
    p1 = polarization_for_prescribed_w(mesh, w1, a=1.0, f=F_HBN)
    p2 = polarization_for_prescribed_w(mesh, prescribe_cosine(mesh, 0.15),
                                       a=1.0, f=F_HBN)
    assert p2 == pytest.approx(3.0 * p1, rel=1e-12)
    p3 = polarization_for_prescribed_w(mesh, w1, a=1.0, f=2 * F_HBN)
    assert p3 == pytest.approx(2.0 * p1, rel=1e-12)


def test_a_flat_sheet_polarizes_not_at_all():
    """Zero curvature, zero polarization -- exactly, at any resolution.

    The null test. A solver with a stray constant term passes every
    convergence check above and fails this one.
    """
    mesh = PeriodicMesh(L_HBN, 9)
    for offset in (0.0, 1.7):
        flat = np.zeros(mesh.n_w)
        flat[0::2] = offset               # a uniform displacement, any height
        p = polarization_for_prescribed_w(mesh, flat, a=1.0, f=F_HBN)
        assert p == pytest.approx(np.zeros(mesh.n_p), abs=1e-13), (
            f"a sheet displaced rigidly by {offset} nm polarizes")

    # NOT tested here: a rigid tilt. On a periodic cell it does not exist --
    # node 0 and node n_el are the same point, so w = s x jumps by s L at the
    # seam, and that jump is real curvature, not a solver artifact. Asserting
    # otherwise fails at ~2e-1 and the temptation is to loosen the tolerance,
    # which would be fixing a correct answer. The tilt is annihilated at the
    # element level, where it is admissible, and
    # test_hermite_element.py::test_a_linear_field_has_no_curvature checks it
    # there.


def test_the_sign_is_the_harmonic_solvers_sign():
    """Not just the magnitude: the sign.

    The retired point-charge route got h-BN's flexovoltage sign wrong, which
    is the kind of error that survives every magnitude check ever written. For
    ``f3131 < 0`` and a crest at ``x = 0`` (negative curvature there), the
    polarization at the crest must be *positive*.
    """
    mesh = PeriodicMesh(L_HBN, 128)
    p = polarization_for_prescribed_w(mesh, prescribe_cosine(mesh, 0.05),
                                      a=1.0, f=F_HBN)
    assert F_HBN < 0, "this test's reasoning assumes a negative f3131"
    assert p[0] > 0, (
        f"at the crest the curvature is negative and f3131 is negative, so "
        f"P = (f/2) w'' must be positive; got {p[0]:.3e}")
    assert p[mesh.n_p // 2] < 0, "and negative at the trough"
