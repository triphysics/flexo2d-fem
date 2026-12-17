# Commit record

The reasoning that used to live in this repository's commit messages.

Three of the early commits carried long bodies -- 49, 15 and 24 lines -- and
on 2026-12-17 their subjects were shortened and the bodies stripped, so that
`git log` reads as a list of changes rather than as prose. What the bodies
said is kept here, verbatim and in order, because some of it is reasoning the
code does not state: why `C1` is required rather than preferred, what the
measured convergence rates are, the defect that only appeared when the
example scripts were run, and why a GitHub handle cannot be a copyright
holder.

These are a record of what was decided and when. They are not instructions,
and they describe the repository as it was at the time: the package was then
called `pyflex2d_fem`, and the h-BN figure quoted below as "true" is the
**LDA** value from the reference's main-text Table I, which later work showed
is the wrong table to score a PBE calculation against. The README carries the
corrected GGA values.


## Splitting the harmonic route out, and giving it a reason to exist

*2026-12-16, originally committed as `Pyflex2D-FEM: a C1 plate solver and the spectral solution it is verified against`*

Splits the retired harmonic ripple-fitting pipeline out of `flexo2d` into a
repository of its own, and gives it a reason to exist that is not nostalgia.

Two halves with different jobs:

* `fem/` is new: a periodic Euler-Bernoulli/Kirchhoff beam with cubic Hermite
  C1 elements coupled to a polarization field. C1 is not a preference --
  flexoelectricity couples to the strain gradient, which in a plate is
  curvature, so the energy holds (d2w/dx2)^2 and a C0 basis makes it
  infinite. 1D only in this milestone; no plate, no shell.

* `harmonic/` is the old pipeline, moved verbatim. It solves the same
  boundary-value problem in closed form, which is exactly what verifying an
  FEM implementation requires (the method of manufactured solutions). It is
  shipped as a verification asset, not as a physics route.

The honesty constraint, which shapes the whole repository: the harmonic route
is retired for three independent reasons -- an unstable ripple construction,
a symmetry-forbidden e331 that is an error floor rather than a result, and a
point-charge model that gives h-BN the wrong *sign* (+0.273 against a true
-0.2009 nV.m). All three are stated in the README, in tutorial 01, and in the
package docstring, and `test_the_readme_states_the_caveats.py` pins them the
way the parent project pins its figures -- including a control document that
proves the patterns are not matching boilerplate.

Measured, not assumed:

* convergence is 4.00 in w and 2.00 in d2w/dx2, and the polarization follows
  the curvature. A reader expecting 16x per halving from a cubic element gets
  4x and is right to; two derivatives cost two orders. Both rates and the
  contrast between them are asserted.
* MoS2's ripple retention is non-monotone -- 8.4, 2.0, 12.3, 27.0, 70.4% --
  not the flat 2% that was assumed from phosphorene's number, and run 03 hit
  the ionic-step limit without converging at all. Since both competing
  energies scale as amplitude^2, that scatter is not a stability threshold
  but which basin a local relaxer stayed in, which is worse for the method
  than a clean collapse. Tutorial 03 says so.
* the shipped h-BN data was built on a sheet at a = 2.5040 A, 0.357% below
  the relaxed 2.5130 A. Tutorial 02 says that too, because an unrelaxed sheet
  silently corrupting a result is the parent project's largest finding and
  shipping a tutorial on one without saying so would repeat it.

`core/` is vendored from flexo2d at commit 10d25f6, nine private plotting
helpers promoted to public, per-file blob hashes recorded so the drift stays
diffable. POTCAR is absent by design and excluded by name.

## Moving the two attic-driven example scripts

*2026-12-16, originally committed as `Move the two attic-driven example scripts out of flexo2d`*

`examples/mos2.py` and `examples/new_material.py` were driven entirely by the
harmonic pipeline, so they belong with it rather than with the package that
retired it. Imports rewritten to `pyflex2d_fem.core.*` and
`pyflex2d_fem.harmonic`, and both verified to run here: mos2.py reproduces
its coefficient table from `data/mos2_ripple.npz`, and new_material.py prints
its no-input usage text.

One defect found by running them rather than by reading them: both compute
their paths with two `dirname` calls, which was right at `examples/<f>.py`
and wrong at `examples/scripts/<f>.py` -- mos2.py looked for the dataset
under `examples/data/` and raised FileNotFoundError. Deepened by one level.

## Naming the copyright holder

*2026-12-16, originally committed as `Name the copyright holder, and pin it so it cannot drift again`*

LICENSE said `Copyright (c) 2026, triphysics` -- a GitHub handle, not a
legal person. A BSD-3 text whose holder is a handle grants nothing
identifiable to anyone: the clauses all turn on "the copyright holder",
and an account name is not one. The sibling package names the author, so
the two also disagreed about who wrote the same split-out code.

Also declares the same name in pyproject.toml, which had `license` and
`license-files` but no `authors` at all. A licence naming a person beside
a package declaring nobody is the same inconsistency one level down, and
an index shows the metadata rather than the file.

No test in this repository looked at LICENSE, which is why the two copies
drifted silently for two commits -- the suite pins the README's three
caveats line by line and said nothing about the licence beside them. The
new test checks the holder is present, is not a placeholder, and is not a
single token; that the three clauses are actually there, so it is BSD-3
rather than BSD-2; and that pyproject.toml's `license` and `authors`
agree with the file. Sabotage-tested six ways including the exact bug it
was written for, and all six fire.

118 tests pass.
