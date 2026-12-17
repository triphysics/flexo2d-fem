# The harmonic derivation: ansatz, closed forms, units

Reference for `flexo2d_fem.harmonic`. This page states *what the harmonic
half computes and in which convention*; it does not argue that the numbers
mean anything physical. [Tutorial 1](../tutorials/01-what-this-is.md) is
where the three retirement reasons live, and nothing on this page overrides
them.

This material was written while the pipeline lived inside `flexo2d`, where it
was the package's documented method. It moved here with the code, because a
derivation of a route is documentation *of that route* and belongs wherever
the route is.

## The ansatz, and the law it is matched against

A flat sheet is rippled sinusoidally along one in-plane direction with
growing amplitude. For each configuration the sheet is cut into
charge-neutral local units (one metal plus its chalcogen shell, for a TMD),
and each unit gives a dipole moment **p** and a centroid **r**. Fitting those
profiles against the bending ansatz and matching harmonics against the
constitutive law gives the coefficients; extrapolating the series to zero
amplitude gives the linear-response values.

```
            U_z(x) = U0 cos(kx)                P_z(x) = dzs sin(kx) + dzc cos(kx)
            U_x(x) = V0 x + W0 sin(2kx)         P_x(x) = dxs sin(2kx) + dxc cos(2kx) + cd

  out of plane   P_z = e331 u_zx + f3131 d(u_zx)/dx,   u_zx = (1/2) dU_z/dx
  in plane       P_x = e111 dU_x/dx + f1111 d2U_x/dx2

  =>   f3131 = -2 dzc / (U0 k^2)        e331 = -2 dzs / (U0 k)
       f1111 =   -dxs / (4 W0 k^2)      e111 =  dxc / (2 W0 k)
```

Those closed forms are **not hard-coded**. `flexo2d_fem.harmonic.modes`
declares the ansatz and the constitutive law in sympy and derives them by
harmonic matching, so a new deformation mode or symmetry class only needs a
new `DeformationMode`. The derivation also finds one relation the ansatz
over-determines, `cd = e111 V0`, which the code reports as a free
consistency check.

## Pipeline

| step | module | what it does |
|---|---|---|
| 0 | `core.build` | **generate** the rippled supercells to feed to DFT (isometric bending) |
| 1 | `core.io` | read the deformation series (POSCAR, extended XYZ, native `.npz`) |
| 2 | `core.charges` | per-atom charges or Born tensors; neutralisation and Fourier smoothing |
| 3 | `core.clusters` | cut the sheet into neutral local dipole units, with periodic images |
| 4 | `core.fields` | cluster dipoles, centroids and the displacement field |
| 5 | `harmonic.modes` | declare the ansatz + constitutive law, solve symbolically |
| 6 | `harmonic.fitting` | fit the ansatz (exact linear least squares) |
| 7 | `harmonic.extrapolate` | take the zero-deformation limit |
| 8 | `harmonic.pipeline`, `.report`, `core.plotting` | orchestrate and present |

Each layer is swappable: `ClusterScheme`, `ChargeModel` and
`DeformationMode` are the three extension points. See
[another-material.md](another-material.md) for what adding one involves.

## Units

Internally: nm, elementary charge, u. Coefficients come out **per local
unit**, so `f` is in `e·nm²` and `e` in `e·nm`. `result.intensive(name)`
divides by the in-plane area per unit to give the intensive 2D coefficient —
`f` in `e` (SI: C), `e` in `e/nm` (SI: C/m). Units are derived from each
coefficient's closed form by `modes.dimension_of`, so a new
`DeformationMode` gets them right with no extra bookkeeping. The report
prints both.

For MoS₂ the intensive transverse coefficient is
`f3131 = -0.257 e = -4.11·10⁻²⁰ C`. That number is the pipeline's output on
the shipped `data/mos2_ripple.npz`, not a measurement of MoS₂: see
[tutorial 3](../tutorials/03-why-mos2-is-not-here.md) for why those
configurations are not ripples.

## The sign and factor-of-two convention

**Read this before comparing any number here with anything.** `modes.py`
declares `u_zx = ½ ∂U_z/∂x` and reports the response to `∂ₓu_zx`. The
curvature is `κ = -∂²U_z/∂x²`, so the two differ by a fixed factor:

```
f3131  =  -2 × f_transverse        where   P_z = f_transverse · κ
```

A coefficient quoted against curvature — which is what a nanotube measures,
and what much of the literature means — is **half this and of opposite
sign**. This is the classic factor-of-two trap in flexoelectricity; getting
it wrong moves MoS₂ between 0.10 and 0.26.

`flexo2d`'s `TubeFlexoResult` reports both numbers side by side, and the
attribute that carries this page's convention is named
`f_modes_convention` after `modes.py` — which is in *this* repository, not
that one. If you are reading that name over there, this is the file it
refers to.

## Design notes

* **The fits are linear.** Because `k` is fixed by the supercell, every
  ansatz is linear in its parameters, so fitting is one exact least-squares
  solve — no initial guesses, no convergence failures.
* **The wavevector is geometric,** `k = 2π·n_periods/L_x`, read off the cell
  rather than supplied.
* **Configuration selection is automatic.** `f1111` and `e111` divide by the
  fitted in-plane amplitude `W0`, which is in the noise for small ripples;
  `extrapolate.resolvable_mask` drops those configurations on a
  signal-to-noise criterion instead of by hand.
* **Local units tile the sheet exactly once.** `NeighbourShell` divides each
  shared neighbour's weight by its bond count, found from the structure, so
  no per-material bookkeeping is needed.

## Caveats on this route

These are specific to the harmonic ripple fit. They moved here with the route
itself; `flexo2d`'s `docs/validation.md` keeps only the caveats that bear on
code still shipping there.

* **`e331` is symmetry-forbidden.** Monolayer 1H-MoS₂ is D₃ₕ (6̄m2), and the
  whole third row of the piezoelectric matrix vanishes: P_z cannot respond
  linearly to any strain. Independently, `u_zx = ½∂U_z/∂x` is not a shear
  strain — in Kirchhoff plate kinematics ε_xz ≡ 0, and what is left is half
  the local rotation, which frame indifference forbids polarization from
  depending on. Whatever comes out is therefore systematic error, and an
  ideal noiseless ripple still gives −3.2·10⁻³, 77 % of the value found on
  real data. Use it as the method's error floor, not as a coefficient.
* **`f1111` and `e111` rest on a long extrapolation.** They are only
  resolvable for ripple amplitudes 4–10, so reaching back to zero covers
  0.7× the span of the data that determines them, and the answer depends on
  the extrapolation degree:

  | degree | `f3131` | `e331` | `f1111` | `e111` |
  |---|---|---|---|---|
  | 0 (mean) | −2.154·10⁻² | −4.28·10⁻³ | −1.11·10⁻² | −0.74·10⁻² |
  | 1 (linear) | −2.218·10⁻² | −4.26·10⁻³ | −0.89·10⁻² | −1.51·10⁻² |
  | 2 (quadratic) | −2.205·10⁻² | −4.08·10⁻³ | +0.003·10⁻² | −4.93·10⁻² |

  `f3131` moves by under 3 % and `e331` by under 5 %, so both are stable
  against the choice. The in-plane pair is not, and the report flags them
  automatically. To pin them down, add configurations at small ripple
  amplitude.
* **The in-plane fit parameters are largely kinematic.** For an inextensible
  sheet `w = U₀cos(kx)`, the exact projected in-plane displacement is
  `u(x) = −(U₀²k²/4)x + (U₀²k/8)sin(2kx)`, and the fitted `V0`, `W0` match
  that geometry to a few percent. So dividing by them does not give a
  strain-response coefficient — it mostly divides geometry by geometry.
* **The ripple's phase is fitted, not assumed.** The displacement field is
  Lagrangian but is sampled at the deformed (Eulerian) coordinate, and that
  mismatch appears mainly as a phase error. The default mode therefore
  carries both quadratures (`U_z = U0 cos kx + Us sin kx`) and solves the
  resulting coupled system, so the answer does not depend on where the ripple
  sits in the cell. On the synthetic benchmark this cuts the
  per-configuration error for `e111` from a factor of 6 down to 1 %.
  `sinusoidal_bending(free_phase=False)` gives the phase-locked formulation,
  which returns NaN on a ripple that has drifted in phase — as a relaxed
  structure easily can.

The reason the route was retired is separate from all four, and is in
[`tutorials/01-what-this-is.md`](../tutorials/01-what-this-is.md): the
imposed ripple does not survive relaxation in MoS₂, and the point-charge
probe gets the sign of h-BN's flexovoltage wrong.
