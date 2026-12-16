# 3. Why there is no MoS₂ ripple example

There is DFT ripple data for MoS₂. It is not shipped here, and nothing is
fitted to it, because **the ripples did not survive relaxation** — and they
failed in a way that is worse than simply collapsing.

## What the imposed ripple does to the cell

The construction is *isometric*: the sheet bends without stretching, so the
supercell is shortened to the ripple's **projected** length. At the deepest
amplitude used here that is **6.35 %**, identically for every material,
because it is geometry, not chemistry.

Relaxation then chooses between two states inside that shortened cell:

* stay rippled, and pay the **bending** energy;
* go flat, and pay **6.35 % in-plane compression**.

For an in-plane-stiff, bending-soft sheet the ripple wins. For an
in-plane-soft, bending-stiff sheet, flat wins:

| | compression cost at 6.35 % | bending saved | outcome |
|---|---|---|---|
| h-BN | ~96 meV/atom | ~17 meV/atom | **stays rippled** |
| phosphorene | 12.7 meV/atom (measured) | ~32 meV/atom | **flattens** |

h-BN is ~280 N/m in-plane with a bending modulus of **0.924 ± 0.026 eV**.
MoS₂'s bending modulus, measured in the same project from a 1/R² fit over
nanotubes, is **8.662 ± 0.097 eV** — **9.4× stiffer** — while it is in-plane
*softer* than h-BN. That is the combination that favours flat, so MoS₂ should
collapse.

## What MoS₂ actually did

Measured from the archived runs, with the flat sheet's own thickness
subtracted (the definition `flexo2d` uses):

| run | imposed (Å) | relaxed (Å) | retained | relaxation |
|---|---|---|---|---|
| 01 | 1.0354 | 0.0869 | **8.4 %** | converged |
| 02 | 2.0693 | 0.0407 | **2.0 %** | converged |
| 03 | 3.1010 | 0.3807 | 12.3 % | **hit the 100-step limit, never converged** |
| 04 | 4.1296 | 1.1142 | 27.0 % | converged |
| 05 | 5.1536 | 3.6259 | **70.4 %** | converged |

Compare phosphorene, which collapses *cleanly*:

| run | 01 | 02 | 03 | 04 | 05 |
|---|---|---|---|---|---|
| retained | 16.0 % | 12.6 % | 4.5 % | 6.2 % | **2.0 %** |

Phosphorene gets flatter as the ripple gets deeper, which is what a genuine
instability looks like. **MoS₂ does the opposite**, and non-monotonically:
2.0 % in the middle of the series, 70.4 % at the deepest.

## Why the non-monotonicity is the damning part

Both competing energies scale as amplitude² to leading order — bending as
`D A²k⁴`, and the compression cost as the square of the projected shortening,
which is also `∝ A²`. A clean energetic competition is therefore
**amplitude-independent**: either every configuration flattens or none does.

A retention that runs 8 % → 2 % → 12 % → 27 % → 70 % across one series is not
reporting a stability threshold. It is reporting **which basin a local
relaxer happened to stay in**. The deepest ripple is converged — 52 ionic
steps, force criterion met — so it is a genuine local minimum, but flattening
it would require passing through intermediate strained states, and a local
relaxer does not do that. Run 03 never converged at all, so its 12.3 % is not
a measurement of anything.

That is worse for the method than phosphorene's clean collapse, which at
least fails loudly and consistently. Here the relaxed series is **not a
series of ripples of controlled amplitude**. The amplitude you would
extrapolate against is not the amplitude the structures have, and it is not
even wrong by a consistent factor. The abscissa is fiction.

`flexo2d`'s `analyse_dft_sets.py` refuses the ripple route below 80 %
retention. MoS₂ fails that gate at every amplitude, including the deepest.

## What to do instead: roll a tube

A nanotube cannot flatten. Curvature is built into its topology rather than
imposed as a displacement field, so there is no competing flat state to relax
into and no cell shortening to pay for. The strain gradient is set by the
radius, which is an exact, chosen quantity rather than a fitted one.

That is the route that replaced this one, and it is what produced the
flexovoltages the parent project reports — measured as a potential step
across the tube wall, with no charges assigned to any atom.

## A note on `data/mos2_ripple.npz`

That file *is* MoS₂ ripples, and it is shipped — as a **test input**, not a
measurement. Its z-spans are perfectly linear in equal steps, which is the
signature of the **imposed** rigid-ion geometries, untouched by relaxation.
It exercises the pipeline on a clean, known series. It is not evidence about
MoS₂.
