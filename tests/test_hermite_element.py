"""The C1 element itself, before any solve is wrapped around it.

Everything downstream reads ``d2w/dx2`` through this basis, so an error here
is an error in every number the package produces -- and a wrong Hermite
element still interpolates its nodal values exactly, still assembles, and
still converges to *something*. These are the checks that distinguish "it
runs" from "it is the right element".
"""

from __future__ import annotations

import numpy as np
import pytest

from pyflex2d_fem.fem import element as el


@pytest.mark.parametrize("h", [0.1, 1.0, 7.3])
def test_the_interpolation_conditions_hold(h):
    """The defining property: each shape function is 1 in its own DOF and 0
    in the other three.

    For a Hermite basis that means *four* conditions per function, two of them
    on the derivative. The slope functions carry a factor ``h`` precisely so
    that ``dN2/dx = 1`` at node 1 rather than ``1/h``; dropping it is the
    classic error and it is this test that catches it, since the resulting
    element still interpolates values correctly.
    """
    N0, N1 = el.hermite(0.0, h), el.hermite(1.0, h)
    D0, D1 = el.hermite_d1(0.0, h), el.hermite_d1(1.0, h)
    # rows: [w(0), w'(0), w(1), w'(1)] evaluated on [N1, N2, N3, N4]
    got = np.array([N0, D0, N1, D1])
    assert got == pytest.approx(np.eye(4), abs=1e-12), (
        f"h={h}: the Hermite interpolation matrix is not the identity:\n{got}")


@pytest.mark.parametrize("h", [0.1, 1.0, 7.3])
def test_the_shape_functions_reproduce_a_constant_and_a_linear_field(h):
    """Partition of unity, and exact reproduction of a linear field.

    A basis that cannot represent a rigid translation or a uniform tilt
    produces spurious bending energy for both, which shows up as a stiffness
    that never converges to the right answer however fine the mesh.
    """
    xi = np.linspace(0, 1, 11)
    N = el.hermite(xi, h)
    # constant w = 1: DOF (1, 0, 1, 0)
    assert N @ np.array([1.0, 0.0, 1.0, 0.0]) == pytest.approx(
        np.ones_like(xi), abs=1e-12), "not a partition of unity"
    # linear w = x: DOF (0, 1, h, 1)
    assert N @ np.array([0.0, 1.0, h, 1.0]) == pytest.approx(
        xi * h, abs=1e-12), "a linear field is not reproduced exactly"


@pytest.mark.parametrize("h", [0.1, 1.0, 7.3])
def test_a_linear_field_has_no_curvature(h):
    """``d2/dx2`` of a reproduced linear field must be identically zero.

    This is the patch test for the curvature operator. A ``B`` matrix with the
    wrong ``h`` powers passes the interpolation test above and fails here.
    """
    xi = np.linspace(0, 1, 11)
    B = el.hermite_d2(xi, h)
    assert B @ np.array([0.0, 1.0, h, 1.0]) == pytest.approx(
        np.zeros_like(xi), abs=1e-11)


@pytest.mark.parametrize("h", [0.1, 1.0, 7.3])
@pytest.mark.parametrize("kappa", [1.0, -3.5])
def test_constant_curvature_is_reproduced_exactly(h, kappa):
    """The patch test proper: ``w = kappa x^2 / 2`` must give curvature
    ``kappa`` everywhere, to machine precision, on any mesh size.

    A cubic basis contains the quadratic exactly, so there is no excuse for an
    error here and no tolerance to hide in.
    """
    xi = np.linspace(0, 1, 11)
    dof = np.array([0.0, 0.0, 0.5 * kappa * h ** 2, kappa * h])
    assert el.hermite_d2(xi, h) @ dof == pytest.approx(
        np.full_like(xi, kappa), abs=1e-10)
    assert el.hermite(xi, h) @ dof == pytest.approx(
        0.5 * kappa * (xi * h) ** 2, abs=1e-12)


@pytest.mark.parametrize("h", [0.1, 1.0, 7.3])
def test_the_derivatives_are_the_derivatives(h):
    """``hermite_d1`` and ``hermite_d2`` against finite differences of
    ``hermite``.

    Three hand-differentiated functions is three chances to mistype a
    coefficient, and a mistyped ``B`` is invisible in every other test here
    except the patch test. This checks them against the thing they claim to
    differentiate.
    """
    xi = np.linspace(0.2, 0.8, 7)
    # Two different steps, because a second difference is far noisier than a
    # first: its roundoff grows as eps/d^2, so d = 1e-6 leaves ~2e-4 of
    # relative noise -- the test's own error, not the element's. d ~ eps^(1/4)
    # balances truncation against roundoff for the second difference.
    d1, d2 = 1e-6, 1e-3
    fd1 = (el.hermite(xi + d1, h) - el.hermite(xi - d1, h)) / (2 * d1 * h)
    assert el.hermite_d1(xi, h) == pytest.approx(fd1, rel=1e-6, abs=1e-9)
    fd2 = (el.hermite(xi + d2, h) - 2 * el.hermite(xi, h)
           + el.hermite(xi - d2, h)) / (d2 * h) ** 2
    # The absolute tolerance has to carry the 1/h^2 the quantity itself does.
    # At h = 0.1 the exact value of some entries is 0 while the difference
    # quotient returns ~1e-8 of roundoff amplified by 1/(d2 h)^2; a fixed
    # absolute tolerance would be comparing against the test's own noise.
    assert el.hermite_d2(xi, h) == pytest.approx(fd2, rel=1e-7,
                                                 abs=1e-7 / h ** 2)


@pytest.mark.parametrize("h", [0.1, 1.0, 7.3])
def test_the_closed_form_stiffness_equals_the_quadrature_one(h):
    """Two independent routes to ``K_ww`` must agree to machine precision.

    The closed form is the textbook beam matrix; the quadrature path uses the
    same ``hermite_d2`` everything else does. Agreement checks both at once,
    and it is why the closed form is kept rather than deleted as redundant.
    """
    assert el.bending_stiffness(h, 2.5) == pytest.approx(
        el.bending_stiffness_quadrature(h, 2.5), rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("h", [0.1, 1.0, 7.3])
def test_the_stiffness_has_exactly_two_zero_modes(h):
    """A free beam element has two rigid-body modes: translation and rotation.

    More than two means the element is rank-deficient and will admit a
    zero-energy deformation; fewer means it locks, resisting a motion that
    costs no energy.
    """
    w = np.linalg.eigvalsh(el.bending_stiffness(h, 1.0))
    n_zero = int(np.sum(np.abs(w) < 1e-9 * max(1.0, np.abs(w).max())))
    assert n_zero == 2, f"h={h}: {n_zero} zero modes, expected 2 ({w})"


def test_the_coupling_carries_the_factor_of_one_half():
    """``flexo_coupling`` must integrate ``(f/2) N''``, not ``f N''``.

    The harmonic solver's constitutive law is ``P = f3131 d(u_zx)/dx`` with
    ``u_zx = (1/2) dU_z/dx``, so the curvature enters halved. Dropping the
    half doubles every polarization this package reports, and no symmetry,
    patch or convergence test would notice -- they would all still pass, on
    the wrong number. Checked here against a direct quadrature of the
    integrand.
    """
    h, f = 0.7, -0.0663
    L = el.lagrange(el.GAUSS_XI)
    B = el.hermite_d2(el.GAUSS_XI, h)
    want = 0.5 * f * h * np.einsum("q,qi,qj->ij", el.GAUSS_W, L, B)
    assert el.flexo_coupling(h, f) == pytest.approx(want, rel=1e-12)
    # and the half is really there: double f, get exactly twice the matrix
    assert el.flexo_coupling(h, 2 * f) == pytest.approx(
        2 * el.flexo_coupling(h, f), rel=1e-12)


def test_the_gauss_rule_integrates_what_it_claims_to():
    """3-point Gauss on [0,1] is exact to degree 5. The element matrices rely
    on it, so the rule is checked rather than trusted."""
    for deg in range(6):
        got = float(np.sum(el.GAUSS_W * el.GAUSS_XI ** deg))
        assert got == pytest.approx(1.0 / (deg + 1), rel=1e-13), (
            f"degree {deg} integrated as {got}, exact is {1/(deg+1)}")
