# 2. A worked example: h-BN ripples

This is the one runnable physics example in the repository, on data that
ships with it. h-BN is here because it is the one material whose ripples
**survive relaxation** — 101 % of the imposed amplitude retained.

Read `01-what-this-is.md` first if you have not. The number below is not a
flexoelectric coefficient you should quote.

## The data

`examples/hBN/ripples/` holds six configurations:

```
POSCAR_00.vasp .. POSCAR_05.vasp    the imposed geometries, flat one first
00.vasp/CONTCAR .. 05.vasp/CONTCAR  the relaxed results
INCAR  KPOINTS                      what produced them
```

Each cell is 5 primitive cells along a √3-rotated *x*, holding exactly one
ripple period, with the ripple amplitude stepped linearly from flat:

| run | imposed amplitude (Å) | relaxed (Å) | retained |
|---|---|---|---|
| 00 | 0.0000 | 0.0000 | — |
| 01 | 0.6751 | 0.6817 | 101.0 % |
| 02 | 1.3498 | 1.3632 | 101.0 % |
| 03 | 2.0235 | 2.0434 | 101.0 % |
| 04 | 2.6957 | 2.7305 | 101.3 % |
| 05 | 3.3658 | 3.4078 | 101.2 % |

(Amplitudes are peak-to-peak *z*-spans with the flat sheet's own thickness
subtracted, which is how `flexo2d` measures retention.) Slightly over 100 %
is the sheet settling marginally deeper than imposed, not an error.

There is no `POTCAR` here and there never will be: it is licensed VASP
material. There is no `CHGCAR`, `WAVECAR` or `vasprun.xml` either — this
pipeline reads none of them. It assigns point charges to atoms.

## Run it

```sh
python -m pyflex2d_fem.harmonic \
    --poscar examples/hBN/ripples/0{0,1,2,3,4,5}.vasp/CONTCAR \
    --center B --charge B=3 --charge N=-3 --no-in-plane
```

Three things in that command matter:

* **`--center B`** makes boron the centre of each dipole unit, with nitrogen
  in the shell. The run reports `10 clusters per configuration` and
  `worst cluster net charge: 0.00e+00 e` — that second line is the check
  that the dipoles are well defined at all, and it must stay at zero.
* **`--charge B=3 --charge N=-3`** is formal valence, not a Born charge. It
  is a *choice*, and it is the one caveat 3 of `01-what-this-is.md` is about.
* **`--no-in-plane`** skips the `f1111`/`e111` block. Leave it on. That block
  divides by half a rigid rotation.

## What it prints

```
Fit quality (R^2 per configuration)
  ansatz         0         1         2         3         4         5
      Uz        --   1.00000   1.00000   0.99998   0.99994   0.99988
      Pz        --   0.99998   0.99977   1.00000   0.99997   0.99948

Zero-deformation limit
     e331 -> +0.0232732 +- 6.8e-05  (deg 2 fit of 5/6 configs, R2=0.9993)
    f3131 -> -0.0662719 +- 2.5e-05  (deg 2 fit of 5/6 configs, R2=1.0000)
```

The fit is excellent — worst R² is 0.99948 — and that is the trap. **A good
fit to the wrong model is still wrong.** The R² measures whether a harmonic
ansatz describes these configurations, which it does; it says nothing about
whether the point-charge dipole is the polarization.

Read the two outputs differently:

* **`f3131 = −0.0663 ± 2.5e−5 e·nm²` per cluster** is the quantity the method
  is built to extract, extrapolated to zero deformation over a degree-2 fit
  of 5 configurations.
* **`e331 = +0.0233`** is the **error floor**. It is symmetry-forbidden and
  should be zero. That it is 2 % of `f3131` tells you the method's own noise
  level — which is the most useful thing on the page, and the only reason to
  run with `e331` enabled.

The per-configuration rows show the extrapolation earning its keep: `f3131`
drifts from −0.0659 at the shallowest to −0.0580 at the deepest, a 12 %
spread, because the harmonic ansatz is a small-amplitude statement. Trust the
limit, not any row.

## The defect in this very data

**The sheet these ripples were built from was not at its relaxed lattice
constant.** It is at **a = 2.5040 Å**; relaxing the h-BN primitive cell at
the same cutoff gives **2.5130 Å**. The shipped data is **0.357 % compressed**
before the first ripple was imposed.

That is not a footnote. In the parent project, re-rolling the *nanotube*
series from the corrected sheet moved the clamped-ion flexovoltage by
**+9.2 %** — an amplification of about 26 relative to the strain — and
closed the entire discrepancy against the published reference. An unrelaxed
sheet silently corrupting a result is that project's single largest finding.

It is not corrected here, for an honest reason: this is a **verification
asset**, and the number it produces is already known to be unusable for
physics for three other reasons. Re-running the DFT would buy a better wrong
answer. But do not take `−0.0663` to a paper, and do not build your own
ripples on an unrelaxed cell.

Next: `03-why-mos2-is-not-here.md`, which is what happens when the
construction does not hold.
