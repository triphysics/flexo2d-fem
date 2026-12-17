"""Global assembly on a periodic 1D mesh.

A ripple cell is periodic, and for a ``C1`` field that means **two** tyings
per field boundary, not one: the displacement *and* its slope must match
across the seam. Tying only ``w`` leaves a kink at ``x = 0`` -- the solution
still looks plausible, the solver still converges, and the curvature there is
wrong. ``tests/test_periodicity_is_tied.py`` exists for exactly that bug.

The mesh is ``n_el`` equal elements over ``[0, L)``, so node ``n_el`` *is*
node ``0``. Degrees of freedom, after tying:

* ``w``: ``2 * n_el`` -- ``(w, dw/dx)`` at each of ``n_el`` distinct nodes
* ``P``: ``n_el``     -- one value at each distinct node
"""

from __future__ import annotations

import numpy as np

from .element import (bending_stiffness, flexo_coupling, polarization_mass,
                      polarization_stiffness)


class PeriodicMesh:
    """``n_el`` equal elements over ``[0, L)`` with wrap-around connectivity.

    Parameters
    ----------
    length
        Cell length ``L`` in nm.
    n_el
        Number of elements. Must be at least 2; a single element tied to
        itself has every node identified with every other and no interior.
    """

    def __init__(self, length: float, n_el: int) -> None:
        if n_el < 2:
            raise ValueError(
                f"n_el must be >= 2, got {n_el}: a one-element periodic mesh "
                "identifies both of its nodes and has no interior")
        if not length > 0:
            raise ValueError(f"length must be positive, got {length}")
        self.length = float(length)
        self.n_el = int(n_el)
        self.h = self.length / self.n_el
        #: node coordinates of the *distinct* nodes, ``(n_el,)``
        self.x = np.arange(self.n_el) * self.h

    @property
    def n_w(self) -> int:
        """Number of displacement DOF after periodic tying."""
        return 2 * self.n_el

    @property
    def n_p(self) -> int:
        """Number of polarization DOF after periodic tying."""
        return self.n_el

    def w_dofs(self, e: int) -> np.ndarray:
        """Global ``w`` DOF of element ``e``: ``[w_1, w'_1, w_2, w'_2]``.

        The modulo is the periodic tying. For the last element node 2 is node
        0, and because the slope DOF rides along in the same expression it is
        tied automatically rather than as an afterthought.
        """
        i, j = e % self.n_el, (e + 1) % self.n_el
        return np.array([2 * i, 2 * i + 1, 2 * j, 2 * j + 1])

    def p_dofs(self, e: int) -> np.ndarray:
        """Global ``P`` DOF of element ``e``: ``[P_1, P_2]``."""
        return np.array([e % self.n_el, (e + 1) % self.n_el])


def assemble_system(mesh: PeriodicMesh, *, D: float, a: float, f: float,
             c: float = 0.0) -> dict[str, np.ndarray]:
    """Assemble the coupled system.

    Parameters
    ----------
    mesh
        The periodic mesh.
    D
        Bending modulus, eV (energy per unit length in 1D).
    a
        Inverse polarizability, the coefficient of ``P^2 / 2``. Must be
        positive: it is what makes the ``P`` block invertible, and with
        ``a = 0`` and ``c = 0`` the system is singular.
    f
        Flexocoupling coefficient ``f3131``.
    c
        Polarization-gradient coefficient. Zero reduces the ``P`` equation to
        an ``L2`` projection of the constitutive law.

    Returns
    -------
    dict
        ``K_ww`` ``(n_w, n_w)``, ``K_pp`` ``(n_p, n_p)``, ``C`` ``(n_p, n_w)``.
        The full system is ``[[K_ww, -C^T], [-C, K_pp]]``; it is assembled
        blockwise so the verification case -- prescribe ``w``, solve for
        ``P`` -- can use ``C`` and ``K_pp`` without forming the rest.
    """
    if not a > 0:
        raise ValueError(
            f"a must be positive, got {a}: it is the coefficient of P^2/2, "
            "and with a = 0 and c = 0 the polarization block is singular")
    h = mesh.h
    ke_w = bending_stiffness(h, D)
    ke_p = polarization_mass(h, a) + polarization_stiffness(h, c)
    ke_c = flexo_coupling(h, f)

    K_ww = np.zeros((mesh.n_w, mesh.n_w))
    K_pp = np.zeros((mesh.n_p, mesh.n_p))
    C = np.zeros((mesh.n_p, mesh.n_w))
    for e in range(mesh.n_el):
        iw, ip = mesh.w_dofs(e), mesh.p_dofs(e)
        K_ww[np.ix_(iw, iw)] += ke_w
        K_pp[np.ix_(ip, ip)] += ke_p
        C[np.ix_(ip, iw)] += ke_c
    return {"K_ww": K_ww, "K_pp": K_pp, "C": C}


def interpolate_w(mesh: PeriodicMesh, w_dof: np.ndarray,
                  x: np.ndarray) -> np.ndarray:
    """Evaluate the Hermite displacement field at arbitrary ``x``."""
    from .element import hermite
    x = np.asarray(x, dtype=float) % mesh.length
    e = np.clip((x / mesh.h).astype(int), 0, mesh.n_el - 1)
    xi = x / mesh.h - e
    out = np.empty_like(x)
    for k in range(x.size):
        N = hermite(xi.flat[k], mesh.h)
        out.flat[k] = N @ w_dof[mesh.w_dofs(int(e.flat[k]))]
    return out


def prescribe_cosine(mesh: PeriodicMesh, amplitude: float,
                     n_periods: int = 1) -> np.ndarray:
    """Nodal DOF of ``w = A cos(k x)``, ``k = 2 pi n_periods / L``.

    Both the value *and* the slope are set from the analytic field, which is
    what a Hermite interpolant needs. Setting only the values and leaving the
    slopes at zero gives a field that passes through the right points and has
    the wrong curvature between them -- the failure this element exists to
    avoid.
    """
    k = 2.0 * np.pi * n_periods / mesh.length
    dof = np.empty(mesh.n_w)
    dof[0::2] = amplitude * np.cos(k * mesh.x)
    dof[1::2] = -amplitude * k * np.sin(k * mesh.x)
    return dof
