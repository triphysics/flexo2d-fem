# 4. Verifying the FEM solver

This is why both solvers ship together. The harmonic half gives a
**symbolically exact** solution to the boundary-value problem the FEM half
discretises, so the FEM half has something to be wrong against. That is the
method of manufactured solutions, and it is how an FEM code earns trust.

## The problem both solvers solve

A periodic Kirchhoff beam with a polarization field coupled to curvature:

```
  bending:        D w'''' = q        (transverse load q)
  polarization:   a P - c P'' = (f/2) w''
```

The `1/2` is not cosmetic. The harmonic solver's constitutive law is written
`P_z = f3131 · d(u_zx)/dx` with `u_zx = ½ dU_z/dx`, so the coupling to
curvature carries that factor. Drop it and the polarization comes out exactly
twice too large — and **no symmetry test and no convergence test would catch
it**, because a uniformly doubled field converges just as cleanly as the right
one. Only comparison against the closed form finds it. That is this page's
entire argument in one bug.

For `w = A cos(kx)` the second equation has the closed form

```
  P_0 = -f A k² / (2 (a + c k²))
```

implemented as `solve.analytic_polarization_amplitude`. At `a = 1, c = 0` it
reduces to `-(f/2) A k²`, which is exactly what
`harmonic.modes.sinusoidal_bending` returns.

## 1. The FEM solver against the closed form

Impose `w = A cos(kx)` on the mesh — **both the value and the slope** at each
node, which is what a Hermite interpolant needs — then solve
`K_pp P = C w` and project the result onto `cos(kx)`.

With `L = 1`, `A = 1e-3`, `f = 0.5`, `a = 1`, one period:

| `n_el` | `P_0` (FEM) | rel. err | gain |
|---|---|---|---|
| 8 | −1.03866e−02 | 5.24e−02 | |
| 16 | −9.99708e−03 | 1.29e−02 | 4.06× |
| 32 | −9.90135e−03 | 3.22e−03 | 4.02× |
| 64 | −9.87753e−03 | 8.03e−04 | 4.00× |
| 128 | −9.87159e−03 | 2.01e−04 | 4.00× |

against the closed form `−9.869604401e−03`.

**Run it again at `c = 0.02`.** The response is then screened by
`1/(1 + (c/a)k²)` — a different function of the parameters — so a coupling
matrix that happened to be right at `c = 0` for the wrong reason fails here:

| `n_el` | `P_0` (FEM) | rel. err | gain |
|---|---|---|---|
| 8 | −5.67287e−03 | 2.86e−02 | |
| 128 | −5.51569e−03 | 1.12e−04 | 4.00× |

against `−5.515075403e−03`. Two independent benchmarks, one basis.

## 2. Convergence rate, and why it is not 4

A cubic element is 4th-order accurate **in the displacement**. It is easy to
expect a factor of 16 per halving and conclude something is broken when a
factor of 4 arrives. Nothing is broken: flexoelectricity reads the
**curvature**, and two derivatives cost two orders.

Measured directly on the Hermite interpolant of `w = cos(2πx)`:

| `n_el` | max err `w` | rate | max err `w''` | rate |
|---|---|---|---|---|
| 8 | 9.0610e−04 | | 1.9065e+00 | |
| 16 | 6.0585e−05 | 3.90 | 4.9955e−01 | 1.93 |
| 32 | 3.8496e−06 | 3.98 | 1.2635e−01 | 1.98 |
| 64 | 2.4159e−07 | 3.99 | 3.1678e−02 | 2.00 |
| 128 | 1.5115e−08 | 4.00 | 7.9253e−03 | 2.00 |
| 256 | 9.4491e−10 | 4.00 | 1.9817e−03 | 2.00 |

`w` → **4.00**, `w''` → **2.00**, and the polarization follows the curvature,
which is why the table in section 1 shows 4× and not 16×.
`tests/test_mesh_convergence.py` asserts both rates *and the contrast between
them*, so a solver that accidentally became 4th-order in the curvature — or
2nd-order in the displacement — fails.

## 3. Patch test

A state of **constant curvature** must be reproduced exactly, not
approximately, on any mesh. For `w = κx²/2` with `κ = 0.3`:

| `n_el` | max \|`w''_h` − κ\| |
|---|---|
| 3 | 3.886e−16 |
| 7 | 9.936e−15 |
| 11 | 2.559e−14 |

Machine precision, including on an odd number of elements, which is the case
where a mesh-symmetry assumption would show up.

## 4. Periodicity ties *both* DOF

The non-obvious part of the assembly. The ripple cell is periodic, so node
`n` *is* node 0 — and for a Hermite element that means the **slope** must be
tied as well as the value. Tying only `w` leaves a kink at the seam, which is
a delta function in the curvature, which is exactly the quantity the physics
reads.

`tests/test_periodicity_is_tied.py` exists for the plausible bug rather than
the implausible one. Emulating "forgot to wrap the slope" — writing node 0's
slope contribution to DOF `[0]` instead of `[0, 7]` — moves the worst
diagonal-block mismatch from `0` to `1.633e+02`, and both the circulant-
structure test and the value-and-slope test catch it.

## A caveat worth stating plainly

This verifies that the FEM solver **solves the equations it was given**. It
says nothing about whether those equations describe a real material: the
constitutive law here is the harmonic solver's, and `01-what-this-is.md`
explains at length why that law is not a route to a physical flexoelectric
coefficient. Verification is not validation. What is verified here is the
discretisation, and that is all.
