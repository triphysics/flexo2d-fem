"""Periodic tying, which for a C1 field means two conditions and not one.

A ripple cell wraps, so node ``n_el`` *is* node ``0``. For the displacement
field that identifies **two** degrees of freedom, ``w`` and ``dw/dx``, and
tying only the first is the plausible bug: the solve still runs, the matrix is
still non-singular, the field still looks like a ripple, and there is a kink
at the seam whose curvature is wrong. Since flexoelectricity reads curvature,
a wrong curvature at one node is a wrong answer, not a cosmetic blemish.

These tests are written so that they fail if the slope tying is removed.
"""

from __future__ import annotations

import types

import numpy as np
import pytest

from pyflex2d_fem.fem import (PeriodicMesh, assemble_system, hermite, hermite_d1,
                              hermite_d2, polarization_for_prescribed_w,
                              prescribe_cosine)

L, A, F = 2.16853, 0.05, -0.0663


def test_the_last_element_wraps_onto_the_first_node():
    """Connectivity, directly: element ``n_el - 1`` ends on node 0's DOF."""
    mesh = PeriodicMesh(L, 6)
    assert list(mesh.w_dofs(5)) == [10, 11, 0, 1], (
        "the last element's second node is not node 0 -- the mesh is a line, "
        "not a ring")
    assert list(mesh.p_dofs(5)) == [5, 0]
    assert mesh.n_w == 12 and mesh.n_p == 6, (
        "a tied mesh must have exactly n_el distinct nodes; "
        f"got n_w={mesh.n_w}, n_p={mesh.n_p} for 6 elements")


def test_both_the_value_and_the_slope_are_tied():
    """The test that fails if only ``w`` is tied.

    Node 0's slope DOF (index 1) must be written by *two* elements -- the
    first and the last. If the slope were untied, the last element would
    instead write to a DOF of its own and column 1 of ``K_ww`` would have
    contributions from one element only.
    """
    mesh = PeriodicMesh(L, 6)
    writers = [e for e in range(mesh.n_el) if 1 in list(mesh.w_dofs(e))]
    assert sorted(writers) == [0, 5], (
        f"node 0's slope DOF is written by elements {writers}; it must be "
        "shared by the first and the last, which is what ties the seam")
    writers_w = [e for e in range(mesh.n_el) if 0 in list(mesh.w_dofs(e))]
    assert sorted(writers_w) == [0, 5]


def test_the_assembled_stiffness_is_circulant_in_structure():
    """Every node is interior on a ring, so every diagonal block is identical.

    An untied seam makes the first and last nodes special, and their diagonal
    blocks differ from the rest. This compares all of them.
    """
    mesh = PeriodicMesh(L, 8)
    K = assemble_system(mesh, D=2.0, a=1.0, f=F)["K_ww"]
    ref = K[0:2, 0:2]
    for i in range(1, mesh.n_el):
        got = K[2 * i:2 * i + 2, 2 * i:2 * i + 2]
        assert got == pytest.approx(ref, rel=1e-12), (
            f"node {i}'s diagonal block differs from node 0's:\n{got}\nvs\n"
            f"{ref}\n-- on a periodic ring no node is special")


def test_the_field_is_continuous_and_smooth_across_the_seam():
    """Evaluate just inside each side of ``x = 0`` and compare value, slope
    and curvature.

    With the slope tied, all three agree to the interpolation error. Without
    it, the slope jumps and the curvature is unbounded there.
    """
    mesh = PeriodicMesh(L, 64)
    dof = prescribe_cosine(mesh, A)
    eps = 1e-7
    # end of the last element (xi -> 1) and start of the first (xi -> 0)
    last, first = mesh.n_el - 1, 0
    xi_hi, xi_lo = 1.0 - eps, 0.0 + eps
    for name, fn, tol in (("value", hermite, 1e-9),
                          ("slope", hermite_d1, 1e-6),
                          ("curvature", hermite_d2, 1e-4)):
        a = fn(xi_hi, mesh.h) @ dof[mesh.w_dofs(last)]
        b = fn(xi_lo, mesh.h) @ dof[mesh.w_dofs(first)]
        assert a == pytest.approx(b, abs=tol * max(1.0, abs(b))), (
            f"the {name} jumps across the seam: {a:.8e} vs {b:.8e}")


def test_the_polarization_has_no_feature_at_the_seam():
    """The observable consequence. ``P`` at node 0 must sit on the same smooth
    curve as its neighbours, not on a spike.

    Compared against the analytic cosine rather than against a local average,
    so that a solution which is smoothly wrong everywhere cannot pass by being
    locally consistent.
    """
    k = 2.0 * np.pi / L
    mesh = PeriodicMesh(L, 128)
    p = polarization_for_prescribed_w(mesh, prescribe_cosine(mesh, A),
                                      a=1.0, f=F)
    scale = np.abs(p).max()
    resid = np.abs(p - p[0] * np.cos(k * mesh.x) / np.cos(0.0))
    assert resid[0] <= resid.max(), "impossible: node 0 is its own reference"
    # the seam node's residual must not be an outlier among all residuals
    assert resid.max() < 5e-3 * scale, (
        f"the polarization departs from a cosine by {resid.max():.2e} against "
        f"a scale of {scale:.2e}; worst at node {int(np.argmax(resid))} of "
        f"{mesh.n_p} (node 0 is the seam)")


def test_a_single_element_mesh_is_refused():
    """One element tied to itself identifies both its nodes, leaving a mesh
    with no interior. Better to refuse than to return a field for it."""
    with pytest.raises(ValueError, match="n_el must be >= 2"):
        PeriodicMesh(L, 1)
    with pytest.raises(ValueError, match="length must be positive"):
        PeriodicMesh(0.0, 8)


def test_a_nodal_valued_array_is_refused_rather_than_broadcast():
    """Passing ``n_el`` values instead of ``2 n_el`` DOF is the natural
    mistake, and numpy would happily broadcast something.

    A Hermite field is not determined by its nodal values, so accepting them
    silently would return a field with the right heights and the wrong
    curvature -- which is the one quantity that matters here.
    """
    mesh = PeriodicMesh(L, 8)
    with pytest.raises(ValueError, match="value and slope"):
        polarization_for_prescribed_w(mesh, np.zeros(mesh.n_el), a=1.0, f=F)


def test_importing_assemble_by_name_cannot_silently_give_a_module():
    """``pyflex2d_fem.fem.assemble`` is a module; the function is
    ``assemble_system``.

    This is a real trap and it has already cost one test. ``from
    pyflex2d_fem.fem import assemble`` *succeeds* -- it binds the submodule --
    so a stale import after the rename raised ``NameError`` at the call site
    rather than ``ImportError`` at the top of the file, and the test that was
    supposed to guard the seam failed for an unrelated reason while reporting
    the same red. The names are pinned here so the distinction is deliberate
    rather than incidental.
    """
    from pyflex2d_fem import fem

    assert isinstance(getattr(fem, "assemble"), types.ModuleType), (
        "pyflex2d_fem.fem.assemble is no longer the submodule. If the "
        "function was renamed back, a stale `from ... import assemble` will "
        "bind silently again")
    assert callable(fem.assemble_system), (
        "assemble_system is gone or is not callable; the function the "
        "assembly actually goes through must be importable under a name that "
        "is not also a module")
    assert "assemble_system" in fem.__all__ and "assemble" not in fem.__all__, (
        f"fem.__all__ is {sorted(fem.__all__)}: it must export the function "
        f"and not the bare module name, or `from pyflex2d_fem.fem import *` "
        f"reintroduces the shadow")
