"""Solving the discretised system, and the analytic solutions to check it.

The governing equations, from the 1D flexoelectric beam functional

.. math::

    U = \\int \\left[ \\tfrac12 D (w'')^2 + \\tfrac12 a P^2
                     + \\tfrac12 c (P')^2 - \\tfrac{f}{2} P w'' \\right] dx

are, on varying ``P`` and ``w`` in turn,

.. math::

    a P - c P'' = \\tfrac{f}{2} w'' , \\qquad
    D w'''' - \\tfrac{f}{2} P'' = q(x) .

Two solves are offered, and the first is the one that matters:

:func:`polarization_for_prescribed_w`
    ``w`` is imposed and only ``P`` is solved for. This is the FEM
    counterpart of what the harmonic solver does -- there, too, the ripple is
    an *imposed* geometry and the polarization is what comes out of it -- so
    it is the case where the two can be compared directly, and it is the
    verification in ``tutorials/04-fem-verification.md``.

:func:`solve_coupled`
    Both fields solved together under a transverse load. Not used by any
    verification against the harmonic solver, because the harmonic solver has
    no equivalent: it never solves for ``w``.

Matching the harmonic convention
--------------------------------
:func:`~pyflex2d_fem.harmonic.modes.sinusoidal_bending` writes the
constitutive law as ``P_z = f3131 * d(u_zx)/dx`` with ``u_zx = (1/2) dU_z/dx``,
i.e. ``P_z = (f3131/2) w''`` with no ``P^2`` term at all. The functional above
reduces to exactly that when ``a = 1`` and ``c = 0``. So **the comparison
against the closed form is run at ``a = 1, c = 0``**, and that is a statement
about matching two conventions, not a physical claim that the inverse
susceptibility of a real sheet is unity.
"""

from __future__ import annotations

import numpy as np

from .assemble import PeriodicMesh, assemble_system


def polarization_for_prescribed_w(mesh: PeriodicMesh, w_dof: np.ndarray, *,
                                  a: float, f: float,
                                  c: float = 0.0) -> np.ndarray:
    """Nodal ``P`` for an imposed displacement field.

    Solves ``K_pp P = C w`` with ``K_pp`` the mass-plus-gradient matrix and
    ``C`` the flexoelectric coupling.

    Returns
    -------
    ndarray, shape ``(n_el,)``
        Nodal polarization, in the same order as ``mesh.x``.
    """
    w_dof = np.asarray(w_dof, dtype=float)
    if w_dof.shape != (mesh.n_w,):
        raise ValueError(
            f"w_dof has shape {w_dof.shape}, expected ({mesh.n_w},) -- "
            f"{mesh.n_el} nodes x 2 DOF (value and slope). A length-"
            f"{mesh.n_el} array is nodal values only, which does not "
            "determine a Hermite field")
    blocks = assemble_system(mesh, D=1.0, a=a, f=f, c=c)
    return np.linalg.solve(blocks["K_pp"], blocks["C"] @ w_dof)


def solve_coupled(mesh: PeriodicMesh, load: np.ndarray, *, D: float,
                  a: float, f: float, c: float = 0.0,
                  ) -> tuple[np.ndarray, np.ndarray]:
    """Solve for ``w`` and ``P`` together under a transverse load.

    Parameters
    ----------
    load
        Consistent nodal load vector, shape ``(n_w,)``.

    Returns
    -------
    (w_dof, p) : tuple of ndarray
        Shapes ``(n_w,)`` and ``(n_p,)``.

    Notes
    -----
    On a fully periodic cell the displacement is determined only up to a rigid
    translation, so ``K_ww`` is singular by one mode (uniform ``w``). That
    mode is removed by pinning the first displacement DOF, and the load must
    be self-equilibrated (zero net transverse force) or the problem has no
    periodic solution at all -- which is checked rather than assumed.
    """
    load = np.asarray(load, dtype=float)
    if load.shape != (mesh.n_w,):
        raise ValueError(f"load has shape {load.shape}, expected ({mesh.n_w},)")
    net = float(load[0::2].sum())
    scale = float(np.abs(load[0::2]).sum())
    if scale > 0 and abs(net) > 1e-10 * scale:
        raise ValueError(
            f"the load has net transverse force {net:.3e} against a scale of "
            f"{scale:.3e}. A periodic cell cannot balance it: there is no "
            "support to carry it, and the solve would return the pinned "
            "node's reaction dressed up as a displacement field")

    b = assemble_system(mesh, D=D, a=a, f=f, c=c)
    n_w, n_p = mesh.n_w, mesh.n_p
    K = np.zeros((n_w + n_p, n_w + n_p))
    K[:n_w, :n_w] = b["K_ww"]
    K[:n_w, n_w:] = -b["C"].T
    K[n_w:, :n_w] = -b["C"]
    K[n_w:, n_w:] = b["K_pp"]
    rhs = np.concatenate([load, np.zeros(n_p)])

    # pin the rigid translation: DOF 0 is w at node 0
    keep = np.ones(n_w + n_p, dtype=bool)
    keep[0] = False
    sol = np.zeros(n_w + n_p)
    sol[keep] = np.linalg.solve(K[np.ix_(keep, keep)], rhs[keep])
    return sol[:n_w], sol[n_w:]


# ------------------------------------------------------------------ analytic
def analytic_polarization_amplitude(amplitude: float, wavevector: float, *,
                                    a: float, f: float,
                                    c: float = 0.0) -> float:
    """``P0`` for ``w = A cos(k x)``, so that ``P = P0 cos(k x)``.

    Substituting into ``a P - c P'' = (f/2) w''`` with ``w'' = -A k^2 cos(kx)``
    gives ``(a + c k^2) P0 = -(f/2) A k^2``, hence

    .. math::  P_0 = \\frac{-f A k^2}{2 (a + c k^2)} .

    At ``c = 0`` and ``a = 1`` this is ``-(f/2) A k^2``, which is exactly
    :func:`~pyflex2d_fem.harmonic.modes.sinusoidal_bending`'s closed form --
    the identity the FEM solver is verified against. The ``c > 0`` case is a
    second, independent benchmark: the response is screened by
    ``1 / (1 + (c/a) k^2)``, a different function of the mesh-independent
    parameters, so a coupling matrix that happened to be right at ``c = 0``
    for the wrong reason fails it.
    """
    k2 = wavevector ** 2
    return -0.5 * f * amplitude * k2 / (a + c * k2)
