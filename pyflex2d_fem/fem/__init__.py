"""Finite element solver: cubic Hermite C1 beam elements, periodic in 1D.

Scope, stated before anything else
----------------------------------
This is **1D**: a periodic Euler-Bernoulli/Kirchhoff beam, which is what a
sinusoidal ripple in a sheet actually is. There is no 2D plate, no shell, no
immersed boundary and no fit of material parameters from an FEM solve. Those
are not implemented and are not claimed anywhere in this package.

What is here
------------
:mod:`~pyflex2d_fem.fem.element`
    Shape functions and element matrices. Cubic Hermite for ``w`` (``C1``,
    nodal DOF ``(w, dw/dx)``), linear Lagrange for ``P``.
:mod:`~pyflex2d_fem.fem.assemble`
    :class:`~pyflex2d_fem.fem.assemble.PeriodicMesh` and global assembly,
    with both ``w`` and ``dw/dx`` tied across the cell seam.
:mod:`~pyflex2d_fem.fem.solve`
    The solves, and the closed-form solutions they are verified against.

Why Hermite and not ordinary elements
-------------------------------------
The bending energy contains ``(d^2 w/dx^2)^2``. With a ``C0`` basis the slope
jumps at each node, the second derivative is a delta function there, and the
energy is infinite -- so a standard Lagrange beam does not merely converge
slowly here, it is not a discretisation of this functional at all. ``C1`` is
the minimum admissible continuity, which is why the flexoelectric FEM
literature uses B-splines, Hermite or Argyris elements; see Codony, Marco,
Fernandez-Mendez & Arias, CMAME **354** (2019).

Verification
------------
The companion :mod:`pyflex2d_fem.harmonic` solves the same boundary-value
problem on a global Fourier basis and returns a *closed form*. That closed
form is the benchmark here, which is the standard way to establish that an
element implementation is right:

1. ``test_fem_matches_the_closed_form`` -- imposed ``w = A cos(kx)``, the
   recovered ``P`` against the analytic amplitude, at ``c = 0`` and at
   ``c > 0``.
2. ``test_mesh_convergence`` -- the observed convergence *rate*, not just a
   small error.
3. ``test_hermite_element`` -- interpolation conditions, ``C1`` continuity
   across a node, and the constant-curvature patch test.
"""

from __future__ import annotations

from .assemble import (PeriodicMesh, assemble_system, interpolate_w,
                       prescribe_cosine)
from .element import (bending_stiffness, flexo_coupling, hermite, hermite_d1,
                      hermite_d2, lagrange, lagrange_d1, polarization_mass,
                      polarization_stiffness)
from .solve import (analytic_polarization_amplitude,
                    polarization_for_prescribed_w, solve_coupled)

__all__ = [
    "PeriodicMesh", "analytic_polarization_amplitude", "assemble_system",
    "bending_stiffness", "flexo_coupling", "hermite", "hermite_d1",
    "hermite_d2", "interpolate_w", "lagrange", "lagrange_d1",
    "polarization_for_prescribed_w", "polarization_mass",
    "polarization_stiffness", "prescribe_cosine", "solve_coupled",
]
