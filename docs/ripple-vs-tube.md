# The ripple fit against the tube fit

A methodological cross-check: do the harmonic ripple fit and a nanotube fit
give the same coefficient when both are driven by the *same* point-charge
model? They do, to 0.33 %, and that agreement is worth recording because it
separates two different kinds of doubt — whether the harmonic machinery is
arithmetically sound, and whether the point-charge model is the right
observable. The answer here is yes to the first and no to the second.

This comparison used to be in `flexo2d`'s `docs/structures.md`, attributed to
`examples/nanotubes.py`. That script no longer computes it: the ripple half
left with this repository, and the script says so in a comment where the
comparison used to be. The table is here because this is the only repository
that can still produce half of it.

## What the two routes do differently

| | ripple | tube |
|---|---|---|
| curvature | `κ(x) = -∂²U_z/∂x²`, sinusoidal | `κ = 1/R`, uniform |
| extraction | fit an ansatz, match harmonics, extrapolate to zero amplitude | slope of `P_r` against `1/R` |
| what can go wrong | amplitude/wavevector confound, phase, resolvable-`W0` selection | nothing comparable |
| survives relaxation? | h-BN yes (101 %), MoS₂ and phosphorene **no** (2 %) | yes, by construction |

A tube carries curvature it cannot relax away, because its circumference is
fixed by the chiral indices and the lattice. That is the whole reason
`flexo2d` is tube-based.

## The numbers, on the shipped MoS₂ cell

| route | `f3131`, intensive |
|---|---|
| rippled sheet, rigid ion | −0.2090 e |
| nanotube, 1/R→0, rigid ion | −0.2083 e |
| rippled sheet, DFT-relaxed data | −0.2566 e |

All three in the convention of
[harmonic-derivation.md](harmonic-derivation.md) — `f3131 = -2 f_curvature`.

**Rows one and two agree to 0.33 %.** Same charge model, same cluster
scheme, two entirely different kinematics and two entirely different fits.
That is a check on the machinery, and it passes.

**Row three is 23 % larger**, and that excess is internal relaxation — the
ions moving in response to the bend. A rigid-ion model does not contain it
by construction, so the gap is the size of the term the point-charge route
omits, measured rather than assumed.

## What this does *not* establish

The agreement in rows one and two is between two implementations of the same
*model*, not between a model and an observable. Both rows assign point
charges to atoms, and that is the step
[tutorial 1](../tutorials/01-what-this-is.md) rules out: for h-BN the same
construction gives the wrong sign against the true flexovoltage.

Row three's DFT-relaxed MoS₂ configurations are also the collapsed series —
see [tutorial 3](../tutorials/03-why-mos2-is-not-here.md). The 23 % is a
real measurement of what rigid-ion omits, but it is measured on geometries
that are no longer ripples.
