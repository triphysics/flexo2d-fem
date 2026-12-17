# 1. What this is, and what it cannot give you

You probably arrived here with a rippled-sheet calculation and a wish for a
flexoelectric coefficient. This page is the part you need before the part you
want.

## The three reasons the harmonic route was retired

Each is sufficient on its own. None is repaired in this repository.

### 1. The construction it depends on is unstable

The ripples are built *isometrically*: the sheet is bent without stretching,
which means the supercell is shortened to the ripple's **projected** length —
6.35 % at the deepest amplitude used here. Relaxation then gets to choose
between staying rippled and flattening out inside that shortened cell, and
flattening is not free: a flat sheet in a 6.35 %-short cell is a sheet under
6.35 % compression.

Which way the trade goes depends on the material:

| | compression cost at 6.35 % | bending energy saved | outcome |
|---|---|---|---|
| h-BN | ~96 meV/atom | ~17 meV/atom | **stays rippled** |
| phosphorene | 12.7 meV/atom (measured) | ~32 meV/atom | **flattens** |

h-BN is in-plane stiff (~280 N/m) and bending-soft (0.92 eV), so it keeps its
ripple. Phosphorene's armchair direction is an accordion (26 N/m) with a
*higher* bending modulus (1.38 eV), so it flattens. MoS₂ fails in a third,
messier way — see `03-why-mos2-is-not-here.md`.

When the sheet flattens, the relaxed structures are flat sheets under
uniaxial strain **wearing the labels of ripples**, and the amplitude you
extrapolate against is fiction.

### 2. The coefficients do not survive scrutiny

`e331` is **forbidden by symmetry**. Monolayer 1H-MoS₂ is D3h, and the entire
third row of the piezoelectric matrix vanishes. Whatever this pipeline prints
for `e331` is therefore an **error floor, not a result** — which is the one
good thing about it: it reads out the method's own noise, for free, on every
run. For h-BN it comes out at +0.0233 against `f3131`'s −0.0663, so about
2 %.

The in-plane block (`f1111`, `e111`) is worse. It divides by `u_zx =
½ dU_z/dx`, which is not a shear strain at all. In Kirchhoff kinematics the
transverse shear vanishes identically and what is left is half the local
**rigid rotation** — and frame indifference forbids a polarization from
depending on a rigid rotation. The `--no-in-plane` flag exists because of
this, and it should be on.

### 3. The charge model is not the observable

Every number here comes from assigning point charges to atoms and summing
dipoles. For h-BN that gives **+0.273 nV·m**. The true flexovoltage is
**−0.2262 nV·m**. The sign is wrong, and it matches neither half of the
standard decomposition (clamped-ion −0.0502, lattice-mediated −0.1760).

Those reference values are **GGA — Table 5 of the Supplemental Material** of
Springolo, Royo & Stengel, PRL **127**, 216801 (2021). The main text's
Table I is LDA (−0.2009, −0.0381, −0.1628) and this page quoted it until
2026-12-16; for h-BN the two tables differ by 32 %. `flexo2d` measures
−0.2219 / −0.0498 / −0.1721 in PBE. The sign disagreement holds against all
three sets.

A point-charge dipole is not the electrostatic observable. The observable is
the potential step itself.

## What to use instead

* **Out-of-plane flexovoltage** — measure the potential step across a
  **nanotube** wall. A tube cannot flatten, which removes reason 1 outright,
  and the step is read from the DFT potential with no charges assigned to
  anything. This is what `flexo2d`'s `density` module does.
* **The in-plane block** — follow Springolo, Royo & Stengel, *In-Plane
  Flexoelectricity in Two-Dimensional Crystals*, PRL **131**, 236203 (2023).
  The formulation in this repository cannot be patched into theirs; the
  kinematics differ at the root.

## So why is the code here at all?

Because of what it *is*, as distinct from what it was used for: a
**symbolically exact** solution to a boundary-value problem. `modes.py`
matches harmonics in sympy and returns a closed form; `fitting.py` does one
linear least-squares solve. There is no initial guess and nothing to
converge.

That makes it the right benchmark for the FEM solver in `flexo2d_fem.fem`,
which discretises the same problem and must reproduce the closed form. This
is the method of manufactured solutions, and it is how FEM codes are
verified. See `04-fem-verification.md`.

Read `02-hbn-ripples.md` next if you want to see it run.
