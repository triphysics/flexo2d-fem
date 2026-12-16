"""Pyflex2D-FEM: a continuum plate model for flexoelectricity in 2D sheets.

Two solvers for the same boundary-value problem, which is the point of the
package:

:mod:`pyflex2d_fem.harmonic`
    A **spectral** solver. One global Fourier basis, a linear least-squares
    fit of the rippled configurations, and a *symbolic* match of harmonics
    that returns closed-form expressions for the coefficients. No mesh.

:mod:`pyflex2d_fem.fem`
    A **finite element** solver. Cubic Hermite C1 beam elements on a periodic
    1D mesh, assembled into the coupled displacement-polarization system and
    solved numerically.

The harmonic solver's closed form is the analytic benchmark the FEM solver is
verified against -- the standard way to establish that an element
implementation is correct, and the reason both live here. See
``tutorials/04-fem-verification.md``.

Why C1 elements, which is not a free choice
-------------------------------------------
Flexoelectricity couples polarization to the **gradient** of strain. In a
plate that gradient is curvature, so the energy density contains
``(d^2 w / dx^2)^2`` and the finite element basis must be continuously
differentiable across element boundaries. Ordinary Lagrange elements are
``C0``: their first derivative jumps at a node, the second derivative is a
delta function there, and the bending energy diverges. This is why the
flexoelectric FEM literature reaches for B-splines, Hermite or Argyris
elements rather than standard triangles -- see Codony, Marco,
Fernandez-Mendez & Arias, *An immersed boundary hierarchical B-spline method
for flexoelectricity*, CMAME **354** (2019).

Scope, stated so it is not overread
-----------------------------------
The FEM half is **1D** -- a periodic Euler-Bernoulli/Kirchhoff beam, which is
what a sinusoidal ripple actually is. There is no 2D plate, no shell, and no
fit of material parameters from an FEM solve. Those are not implemented and
are not claimed.

Before quoting any coefficient from the harmonic half, read its module
docstring: the route is retired for three independent reasons and one of them
is a sign error.
"""

from __future__ import annotations

__version__ = "0.1.0.dev0"

__all__ = ["__version__"]
