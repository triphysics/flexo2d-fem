# flexo2d-fem

A 1D continuum-plate solver for flexoelectricity in 2D materials, shipped
with the closed-form spectral solution it is verified against.

Two halves, with different jobs:

* **`flexo2d_fem.fem`** — a periodic Euler–Bernoulli/Kirchhoff beam with
  cubic Hermite C¹ elements, coupled to a polarization field. This is the
  part the package is *for*.
* **`flexo2d_fem.harmonic`** — a sympy harmonic ansatz that solves the same
  boundary-value problem in closed form. It is the **analytic benchmark** the
  FEM half is verified against, and it is a **retired** route to a physical
  coefficient. Read the next section before quoting any number it prints.

Not on PyPI, and not intended for it. Clone it and `pip install -e .`

---

## What this cannot give you

The harmonic pipeline was retired as a route to a flexoelectric coefficient,
for three independent reasons, each sufficient on its own. They are stated
here rather than in a changelog because anybody who runs it needs them
*before* they quote a number:

1. **The route it depends on is unstable.** The isometric ripple construction
   survives relaxation for h-BN (**101 %** of the imposed amplitude retained)
   and fails for MoS₂ and phosphorene. The relaxed structures are flat sheets
   under uniaxial strain wearing the labels of ripples, and a fit to them
   means nothing. See `tutorials/03-why-mos2-is-not-here.md`.

2. **The coefficients it produces do not survive scrutiny.** `e331` is
   **forbidden by symmetry** — monolayer 1H-MoS₂ is D3h and the whole third
   row of the piezoelectric matrix vanishes — so the nonzero value this
   pipeline reports is an **error floor, not a result**. That makes it a
   useful *diagnostic*: it reads out the method's own noise. The in-plane
   block (`f1111`, `e111`) divides by a kinematic artifact — `u_zx =
   ½ dU_z/dx` is not a shear strain, and in Kirchhoff kinematics what remains
   is half the local rotation, which frame indifference forbids a
   polarization from depending on.

3. **Its charge model is not the observable.** Every coefficient here comes
   from assigning point charges to atoms. For h-BN that route gives
   **+0.273 nV·m where the true flexovoltage is −0.2262** — *wrong sign* —
   and it matches neither the clamped-ion (−0.0502) nor the lattice-mediated
   (−0.1760) term of the standard decomposition.

   Those three reference values are **GGA, from Table 5 of the Supplemental
   Material** of Springolo, Royo & Stengel, PRL **127**, 216801 (2021) — not
   the main text's Table I, which is LDA (−0.2009, −0.0381, −0.1628) and was
   quoted here until 2026-12-16. The distinction is worth up to 32 % for
   h-BN and is the kind of misquote that survives because it looks right.
   `flexo2d`'s own DFT, which is PBE, measures −0.2219 / −0.0498 / −0.1721
   on the relaxed sheet. The sign disagreement above holds against every one
   of those sets; only the magnitudes were from the wrong table.

For the in-plane block, follow Springolo, Royo & Stengel, *In-Plane
Flexoelectricity in Two-Dimensional Crystals*, PRL **131**, 236203 (2023),
rather than repairing this. The formulation here cannot be patched into that
one. For the out-of-plane flexovoltage as an *observable* — a potential step
across a nanotube wall, with no charges assigned to anything — see the
`flexo2d` package's `density` module.

**Why ship it at all?** Because a symbolically exact solution to the
boundary-value problem the FEM half discretises is precisely what verifying
an FEM implementation requires (the method of manufactured solutions).
`tests/test_fem_matches_the_closed_form.py` is that comparison. The harmonic
half is a verification asset here, not a physics route being resold.

---

## Scope of the FEM solver

**1D only, in this milestone.** The ripple is one-dimensional, so a periodic
beam solves the same problem. There is no 2D plate, no shell, and no fit of a
flexoelectric material parameter from FEM. What exists:

| | |
|---|---|
| element | 2-node cubic Hermite beam, nodal DOF `(w, dw/dx)` |
| continuity | **C¹** — required, because the energy holds `(d²w/dx²)²` |
| polarization | linear Lagrange field, coupled by `∫ L^T (f/2) N'' dx` |
| boundary | **periodic**, tying both `w` *and* `dw/dx` across the seam |
| verified against | the harmonic closed form; a constant-curvature patch test |

C⁰ Lagrange elements will not do: flexoelectricity couples to the strain
*gradient*, which in a plate is curvature, so a C⁰ basis makes the second
derivative a delta function at each node and the energy infinite. This is why
Codony, Marco, Fernández-Méndez & Arias use B-splines for this problem
(*CMAME* **354**, 2019). Cubic Hermite is the cheapest C¹ basis that works in
1D.

**Measured convergence rates** — `w` is 4th-order, but `d²w/dx²` is **2nd**,
and the polarization follows the curvature, not the displacement:

| quantity | observed rate |
|---|---|
| `w` | 4.00 |
| `d²w/dx²` | 2.00 |
| `P_z` | 2.00 |

A reader who expects "16× per halving" from a cubic element will be
disappointed by a factor of 4, and will be right to be: two derivatives cost
two orders. `tests/test_mesh_convergence.py` asserts both rates and the
contrast between them.

---

## Install and run

```sh
git clone git@github.com:triphysics/flexo2d-fem.git
cd flexo2d-fem
pip install -e .
pytest tests -q
```

The worked example, on data that ships with the repository:

```sh
python -m flexo2d_fem.harmonic \
    --poscar examples/hBN/ripples/0{0,1,2,3,4,5}.vasp/CONTCAR \
    --center B --charge B=3 --charge N=-3 --no-in-plane
```

which prints, among the rest:

```
     e331 -> +0.0232732 +- 6.8e-05  (deg 2 fit of 5/6 configs, R2=0.9993)
    f3131 -> -0.0662719 +- 2.5e-05  (deg 2 fit of 5/6 configs, R2=1.0000)
```

`f3131` is the robust number; `e331` is the symmetry-forbidden error floor
from caveat 2 above, and that it comes out at 2 % of `f3131` is the useful
part. See `tutorials/02-hbn-ripples.md`, which also records what is wrong
with the shipped data.

---

## Tutorials

| | |
|---|---|
| `tutorials/01-what-this-is.md` | the three caveats, in full, and what to use instead |
| `tutorials/02-hbn-ripples.md` | the runnable example, and the defect in its own input |
| `tutorials/03-why-mos2-is-not-here.md` | the ripple collapse, measured, and why tubes replaced it |
| `tutorials/04-fem-verification.md` | the FEM solver against the closed form |

## Reference

Behind the tutorials, in [`docs/`](docs/index.md):

| | |
|---|---|
| `docs/harmonic-derivation.md` | the ansatz, the closed forms, the pipeline, units, the sign convention |
| `docs/another-material.md` | pointing the harmonic route at a new material; the three extension points |
| `docs/ripple-vs-tube.md` | the harmonic fit against a nanotube fit on the same charge model |

These three moved over from `flexo2d` with the code they describe. Nothing in
them overrides the caveats above.

---

## Layout

```
flexo2d_fem/
  harmonic/   the retired spectral solver -- and the FEM benchmark
  fem/        element.py, assemble.py, solve.py
  core/       vendored from the upstream flexo2d package (see below)
data/
  mos2_ripple.npz        11 rigid-ion configurations, synthetic
examples/
  hBN/ripples/           6 DFT configurations, POSCAR + CONTCAR
  scripts/mos2.py        the worked MoS2 run, on the synthetic series
  scripts/new_material.py  a template for your own rippled sheet
```

### Vendored code

`flexo2d_fem/core/` is **a copy**, not a dependency. It was taken from the
`flexo2d` repository at commit `10d25f6` (2026-12-09), with `from ..x`
rewritten to `from ..core.x` and nine private plotting helpers promoted to
public names. All eight files were clean at that commit, so a future diff is
exact:

| file in `core/` | from upstream `flexo2d/` | blob at `10d25f6` |
|---|---|---|
| `structure.py` | `structure.py` | `6979991` |
| `species.py` | `species.py` | `079a20f` |
| `charges.py` | `charges.py` | `36115f0` |
| `clusters.py` | `clusters.py` | `a03e96a` |
| `fields.py` | `fields.py` | `d0f2d39` |
| `units.py` | `units.py` | `27ae1c0` |
| `io.py` | `io.py` | `2241447` |
| `plotting.py` | `plots.py` | `a6e25d9` |
| `build.py` | `build.py` | `8231ffa` † |

† `build.py` was the one file with an uncommitted change in the source tree
at the time of copying. The change is confined to an import example in its
module docstring; the code is identical to blob `8231ffa`. It is vendored
because a package about ripples that cannot *construct* a ripple would be
crippled — `ripple_series` and `isometric_ripple` live here.

Two helpers `build.py`'s messages mention — `planar_supercell` (hexagonal
sheets) and `prepare_sheet` — live in `flexo2d/tube.py` and
`flexo2d/lattice.py`, which are **not** vendored: those are the nanotube
route, which is explicitly not this package's job. The messages name the
upstream package rather than a local path that does not exist.

**This copy will drift.** A bug fixed in `flexo2d` does not reach it. The
table above is how you find out what changed.

### Data provenance

`examples/hBN/ripples/` holds the DFT inputs and the relaxed `CONTCAR`s. It
does **not** hold `POTCAR` (licensed VASP material, never redistributable),
nor `CHGCAR`/`WAVECAR`/`OUTCAR`/`vasprun.xml` — this pipeline reads none of
them, since it assigns point charges to atoms rather than reading a density.

`data/mos2_ripple.npz` is a **synthetic**, rigid-ion series: its z-spans are
perfectly linear in equal steps, so these are the *imposed* geometries,
untouched by relaxation. It is a clean test input, not a measurement.

---

## Licence

**BSD 3-Clause.** See [`LICENSE`](LICENSE). You may use, modify and
redistribute this, including commercially, provided the copyright notice and
disclaimer travel with it and the copyright holder's name is not used to
endorse derived work.

Two things the licence does **not** cover, because they are not ours to
license:

* **`POTCAR` files are absent by design.** They are licensed VASP material.
  Nothing in `examples/` is a POTCAR, `.gitignore` excludes the name, and the
  data here was copied by explicit filename rather than by globbing a
  directory, precisely so one could not arrive by accident.
* **The vendored code in `flexo2d_fem/core/`** is a copy of `flexo2d`, by the
  same author. If that package is ever released under different terms, this
  copy's terms are the ones stated here.
