"""The harmonic (spectral) solver -- and the analytic benchmark for ``fem``.

A symmetry-adapted harmonic ansatz is fitted to a series of rippled
configurations and a coefficient tensor read off the fit. Because the ripple
wavelength is set by the supercell rather than by the fit, every ansatz is
*linear* in its unknowns: one exact least-squares solve, no initial guess and
no convergence failure. :mod:`~flexo2d_fem.harmonic.modes` then matches
harmonics **symbolically** and returns a closed form for each coefficient.

This is a spectral/Galerkin method on one global Fourier basis, not finite
elements: there is no mesh, no shape function and no element assembly. That
is exactly what makes it useful here. A closed-form solution to the same
boundary-value problem :mod:`flexo2d_fem.fem` discretises is the benchmark
an FEM implementation has to be verified against, and
``tests/test_fem_matches_the_closed_form.py`` is that comparison.

READ THIS BEFORE USING IT FOR PHYSICS
-------------------------------------
As a route to a flexoelectric coefficient this pipeline is **retired**, for
three independent reasons, each sufficient on its own. They are reproduced
here rather than in a changelog because anybody who imports this module needs
them before they quote a number:

1. **The route it depends on is unstable.** The isometric ripple construction
   survives relaxation for h-BN (101% of the imposed amplitude retained) and
   collapses for MoS2 and phosphorene (2% each). The relaxed structures are
   flat sheets under uniaxial strain wearing the labels of ripples, and a fit
   to them means nothing. See ``tutorials/03-why-mos2-is-not-here.md``.

2. **The coefficients it produces do not survive scrutiny.** ``e331`` is
   forbidden by symmetry: monolayer 1H-MoS2 is D3h and the entire third row
   of the piezoelectric matrix vanishes, so the nonzero value this pipeline
   reports is an error floor, not a result -- which makes it a useful
   *diagnostic*, since it reads out the method's own noise. The in-plane
   block (``f1111``, ``e111``) divides by a kinematic artifact: ``u_zx =
   (1/2) dU_z/dx`` is not a shear strain, and in Kirchhoff kinematics what
   remains is half the local rotation, which frame indifference forbids a
   polarization from depending on.

3. **Its charge model is not the observable.** Every coefficient here comes
   from assigning point charges to atoms. For h-BN that route gives
   +0.273 nV.m where the true flexovoltage is -0.2262 -- *wrong sign* -- and
   it matches neither the clamped-ion (-0.0502) nor the lattice-mediated
   (-0.1760) term of the standard decomposition. Those are the **GGA** values,
   from Table 5 of the Supplemental Material of Springolo, Royo & Stengel,
   PRL 127, 216801 (2021); the main text's Table I is LDA (-0.2009, -0.0381,
   -0.1628) and stood here until 2026-12-16, a 32 % difference for h-BN.
   ``flexo2d.density`` is what replaced this route: the potential step across
   a nanotube wall, with no charges assigned to anything.

If you want the in-plane block, follow Springolo, Royo & Stengel, *In-Plane
Flexoelectricity in Two-Dimensional Crystals*, PRL **131**, 236203 (2023),
rather than repairing this. The formulation here cannot be patched into that
one.

What it does
------------
Fit a set of rippled configurations to a symmetry-adapted harmonic ansatz and
read a full coefficient tensor off the fit: ``f3131``, ``e331``, ``f1111``,
``e111``. :mod:`~flexo2d_fem.harmonic.pipeline` is the entry point
(:class:`FlexoCalculation`), :mod:`~flexo2d_fem.harmonic.modes` holds the
deformation modes and their symmetry relations, and
:mod:`~flexo2d_fem.harmonic.report` formats the result.

Run it from a clone with ``python -m flexo2d_fem.harmonic``; see
``tutorials/02-hbn-ripples.md`` for a worked example on data that ships with
this repository.

"""

from __future__ import annotations

from .extrapolate import Extrapolation, extrapolate, resolvable_mask
from .fitting import Ansatz, FitResult, fit_linear
from .modes import (DeformationMode, Relation, dimension_of,
                    sinusoidal_bending)
from .pipeline import FlexoCalculation, FlexoResult
from .report import coefficient_table, format_result

__all__ = [
    "Ansatz", "DeformationMode", "Extrapolation", "FitResult",
    "FlexoCalculation", "FlexoResult", "Relation", "coefficient_table",
    "dimension_of", "extrapolate", "fit_linear", "format_result",
    "resolvable_mask", "sinusoidal_bending",
]
