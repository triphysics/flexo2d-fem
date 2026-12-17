"""Element matrices for a 1D flexoelectric beam.

Two fields on the same mesh, discretised differently because the physics
demands it:

``w`` -- transverse displacement
    **Cubic Hermite**, ``C1``. Nodal degrees of freedom are ``(w, dw/dx)``, so
    the slope is shared between neighbouring elements and the second
    derivative is bounded everywhere. This is not a refinement: the bending
    energy contains ``(d^2 w/dx^2)^2``, and with a ``C0`` basis the first
    derivative jumps at every node, making the second derivative a delta
    function there and the energy infinite. ``C1`` is the minimum that makes
    the functional finite.

``P`` -- polarization
    **Linear Lagrange**, ``C0``. Its energy contains at most ``(dP/dx)^2``,
    one derivative, which a ``C0`` basis handles.

Local coordinate is ``xi = (x - x_1) / h`` on ``[0, 1]``.

The shape functions
-------------------
::

    N1 = 1 - 3 xi^2 + 2 xi^3           w  at node 1
    N2 = h (xi - 2 xi^2 + xi^3)        w' at node 1
    N3 = 3 xi^2 - 2 xi^3               w  at node 2
    N4 = h (-xi^2 + xi^3)              w' at node 2

``N2`` and ``N4`` carry the factor ``h`` because their degree of freedom is a
*slope*: without it the interpolation is not ``h``-independent and the
convergence rate collapses. That factor is the single most common error in a
hand-written Hermite element, so :func:`hermite` is tested against the
interpolation conditions directly.
"""

from __future__ import annotations

import numpy as np

#: 3-point Gauss-Legendre on ``[0, 1]``: nodes and weights. Exact for
#: polynomials up to degree 5, which covers every integrand here (the worst is
#: the bending stiffness at degree 2).
GAUSS_XI = 0.5 + 0.5 * np.array([-np.sqrt(3 / 5), 0.0, np.sqrt(3 / 5)])
GAUSS_W = 0.5 * np.array([5 / 9, 8 / 9, 5 / 9])


def hermite(xi, h: float) -> np.ndarray:
    """Cubic Hermite shape functions. Shape ``(4,)`` or ``(n, 4)``."""
    xi = np.asarray(xi, dtype=float)
    x2, x3 = xi ** 2, xi ** 3
    return np.stack([
        1 - 3 * x2 + 2 * x3,
        h * (xi - 2 * x2 + x3),
        3 * x2 - 2 * x3,
        h * (-x2 + x3),
    ], axis=-1)


def hermite_d1(xi, h: float) -> np.ndarray:
    """First derivative ``dN/dx``. Shape ``(4,)`` or ``(n, 4)``."""
    xi = np.asarray(xi, dtype=float)
    x2 = xi ** 2
    return np.stack([
        (-6 * xi + 6 * x2) / h,
        1 - 4 * xi + 3 * x2,
        (6 * xi - 6 * x2) / h,
        -2 * xi + 3 * x2,
    ], axis=-1)


def hermite_d2(xi, h: float) -> np.ndarray:
    """Second derivative ``d2N/dx2`` -- the curvature operator ``B``.

    Shape ``(4,)`` or ``(n, 4)``. This is the one the whole element exists
    for: flexoelectricity couples to it directly.
    """
    xi = np.asarray(xi, dtype=float)
    return np.stack([
        (-6 + 12 * xi) / h ** 2,
        (-4 + 6 * xi) / h,
        (6 - 12 * xi) / h ** 2,
        (-2 + 6 * xi) / h,
    ], axis=-1)


def lagrange(xi) -> np.ndarray:
    """Linear Lagrange shape functions for ``P``. Shape ``(..., 2)``."""
    xi = np.asarray(xi, dtype=float)
    return np.stack([1 - xi, xi], axis=-1)


def lagrange_d1(xi, h: float) -> np.ndarray:
    """``dL/dx`` for the linear element. Shape ``(..., 2)``."""
    xi = np.asarray(xi, dtype=float)
    return np.stack([np.full_like(xi, -1.0 / h),
                     np.full_like(xi, 1.0 / h)], axis=-1)


# --------------------------------------------------------------- element matrices
def bending_stiffness(h: float, D: float) -> np.ndarray:
    """``K_ww = integral D B^T B dx``, the classic 4x4 beam stiffness.

    Returned in closed form rather than by quadrature, precisely so that the
    quadrature path has something independent to be checked against --
    :func:`bending_stiffness_quadrature` must reproduce it to machine
    precision, and a test asserts that.
    """
    return (D / h ** 3) * np.array([
        [12, 6 * h, -12, 6 * h],
        [6 * h, 4 * h ** 2, -6 * h, 2 * h ** 2],
        [-12, -6 * h, 12, -6 * h],
        [6 * h, 2 * h ** 2, -6 * h, 4 * h ** 2],
    ], dtype=float)


def bending_stiffness_quadrature(h: float, D: float) -> np.ndarray:
    """The same matrix by Gauss quadrature. Used only to check the closed form."""
    B = hermite_d2(GAUSS_XI, h)                      # (3, 4)
    return D * h * np.einsum("q,qi,qj->ij", GAUSS_W, B, B)


def polarization_mass(h: float, a: float) -> np.ndarray:
    """``M_pp = integral a L^T L dx``. ``a`` is the inverse susceptibility."""
    return (a * h / 6.0) * np.array([[2.0, 1.0], [1.0, 2.0]])


def polarization_stiffness(h: float, c: float) -> np.ndarray:
    """``K_pp = integral c L'^T L' dx``, the polarization-gradient term.

    With ``c = 0`` this vanishes and the ``P`` equation becomes a pure
    projection of the constitutive law, which is the case that must reproduce
    the harmonic solver's closed form exactly.
    """
    return (c / h) * np.array([[1.0, -1.0], [-1.0, 1.0]])


def flexo_coupling(h: float, f: float) -> np.ndarray:
    """``C = integral L^T (f/2) N'' dx``, shape ``(2, 4)``.

    The factor ``1/2`` is not cosmetic. The harmonic solver's constitutive law
    is written ``P_z = f3131 * d(u_zx)/dx`` with ``u_zx = (1/2) dU_z/dx``, so
    the curvature enters as ``(1/2) d^2 w/dx^2``. Dropping the half gives a
    polarization exactly twice too large, which no symmetry or convergence
    test would catch -- only the comparison against the closed form does.
    """
    L = lagrange(GAUSS_XI)                           # (3, 2)
    B = hermite_d2(GAUSS_XI, h)                      # (3, 4)
    return 0.5 * f * h * np.einsum("q,qi,qj->ij", GAUSS_W, L, B)
