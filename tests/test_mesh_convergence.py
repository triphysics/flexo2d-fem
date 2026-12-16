"""Convergence *rates*, not just small errors.

An error that is small on the one mesh anybody tested proves very little: it
is consistent with a correct element, with a subtly wrong one that happens to
be close at that resolution, and with a lucky cancellation. The rate is the
discriminating measurement, and it is a property of the element rather than of
the problem.

The measured rates, and why they differ
---------------------------------------
======================  =====  =============================================
quantity                rate   reason
======================  =====  =============================================
``w``                     4    cubic Hermite interpolation
``d2w/dx2``               2    two derivatives cost two orders
polarization ``P``        2    it is driven by the curvature
======================  =====  =============================================

**This is the practical fact about flexoelectric FEM and it is easy to get
wrong.** The displacement converges at fourth order, so it is tempting to
quote that as the method's accuracy. Flexoelectricity does not read the
displacement -- it reads the *curvature*, which converges two orders slower.
A mesh fine enough for the deflection can be far too coarse for the
polarization: at 8 elements per period ``w`` is already good to 1e-5 relative
while ``P`` is still 5% wrong.
"""

from __future__ import annotations

import numpy as np
import pytest

from pyflex2d_fem.fem import (PeriodicMesh, analytic_polarization_amplitude,
                              hermite, hermite_d2,
                              polarization_for_prescribed_w, prescribe_cosine)

L, A, F = 2.16853, 0.05, -0.0663
K = 2.0 * np.pi / L
MESHES = (16, 32, 64, 128, 256)


def observed_rate(ns, errors) -> float:
    """Least-squares slope of ``log(error)`` against ``log(n)``, negated.

    A fit over several refinements rather than a single ratio: one ratio is
    one number and can be flattered by a sign change in the error.
    """
    ns, errors = np.asarray(ns, float), np.asarray(errors, float)
    assert np.all(errors > 0), f"a zero error leaves no rate to measure: {errors}"
    return float(-np.polyfit(np.log(ns), np.log(errors), 1)[0])


def _sampled(mesh, dof, what):
    xs = np.linspace(0.0, L, 997, endpoint=False)
    e = np.clip((xs / mesh.h).astype(int), 0, mesh.n_el - 1)
    xi = xs / mesh.h - e
    fn = hermite if what == "w" else hermite_d2
    got = np.array([fn(xi[i], mesh.h) @ dof[mesh.w_dofs(int(e[i]))]
                    for i in range(xs.size)])
    exact = (A * np.cos(K * xs) if what == "w"
             else -A * K ** 2 * np.cos(K * xs))
    return float(np.max(np.abs(got - exact)))


def test_the_displacement_converges_at_fourth_order():
    """Cubic Hermite interpolation of a smooth field: rate 4."""
    errs = [_sampled(PeriodicMesh(L, n), prescribe_cosine(PeriodicMesh(L, n), A),
                     "w") for n in MESHES]
    rate = observed_rate(MESHES, errs)
    assert 3.7 < rate < 4.3, (
        f"displacement converges at order {rate:.2f}, expected ~4. Errors "
        f"{['%.2e' % e for e in errs]} on {MESHES}")


def test_the_curvature_converges_two_orders_slower():
    """Rate 2, and the *contrast* with the displacement is the point.

    Asserting rate 2 alone would pass for an element that is second-order in
    everything, including ``w`` -- which would be a different, worse element.
    Both rates together pin the behaviour down.
    """
    errs = [_sampled(PeriodicMesh(L, n), prescribe_cosine(PeriodicMesh(L, n), A),
                     "d2") for n in MESHES]
    rate = observed_rate(MESHES, errs)
    assert 1.8 < rate < 2.2, (
        f"curvature converges at order {rate:.2f}, expected ~2. Errors "
        f"{['%.2e' % e for e in errs]} on {MESHES}")


@pytest.mark.parametrize("c", [0.0, 0.05])
def test_the_polarization_converges_at_second_order(c):
    """``P`` follows the curvature, so rate 2 -- for both ``c`` regimes."""
    want = analytic_polarization_amplitude(A, K, a=1.0, f=F, c=c)
    errs = []
    for n in MESHES:
        mesh = PeriodicMesh(L, n)
        p = polarization_for_prescribed_w(mesh, prescribe_cosine(mesh, A),
                                          a=1.0, f=F, c=c)
        got = 2.0 * float(np.mean(p * np.cos(K * mesh.x)))
        errs.append(abs(got - want))
    rate = observed_rate(MESHES, errs)
    assert 1.8 < rate < 2.2, (
        f"c={c}: polarization converges at order {rate:.2f}, expected ~2. "
        f"Errors {['%.2e' % e for e in errs]} on {MESHES}")


def test_the_error_actually_decreases_monotonically():
    """A rate fitted through a non-monotone sequence can look right while the
    solver is oscillating. Checked separately, because the log-log fit would
    not notice."""
    want = analytic_polarization_amplitude(A, K, a=1.0, f=F)
    errs = []
    for n in MESHES:
        mesh = PeriodicMesh(L, n)
        p = polarization_for_prescribed_w(mesh, prescribe_cosine(mesh, A),
                                          a=1.0, f=F)
        errs.append(abs(2.0 * float(np.mean(p * np.cos(K * mesh.x))) - want))
    assert all(b < a for a, b in zip(errs, errs[1:])), (
        f"refinement does not monotonically reduce the error: "
        f"{['%.3e' % e for e in errs]}")


def test_the_displacement_is_converged_long_before_the_polarization_is():
    """The practical consequence, asserted rather than only described.

    If this ever stops holding, the guidance in the module docstring and in
    tutorial 04 -- pick the mesh for the curvature, not the deflection -- has
    become wrong and should be rewritten.
    """
    mesh = PeriodicMesh(L, 16)
    dof = prescribe_cosine(mesh, A)
    w_rel = _sampled(mesh, dof, "w") / A
    want = analytic_polarization_amplitude(A, K, a=1.0, f=F)
    p = polarization_for_prescribed_w(mesh, dof, a=1.0, f=F)
    p_rel = abs(2.0 * float(np.mean(p * np.cos(K * mesh.x))) / want - 1)
    assert w_rel < 1e-4 < p_rel, (
        f"at 16 elements the displacement is {w_rel:.2e} relative and the "
        f"polarization {p_rel:.2e}; the two were expected to straddle 1e-4")
