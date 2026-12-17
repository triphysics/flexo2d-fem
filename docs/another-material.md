# Applying the harmonic route to another 2D material

What it takes to point `flexo2d_fem.harmonic` at a material it has not seen.
Written as a reference for the extension points, not as a recommendation:
[tutorial 1](../tutorials/01-what-this-is.md) says why the coefficients this
produces are not a physical result, and
[tutorial 3](../tutorials/03-why-mos2-is-not-here.md) says why the ripple
series it consumes does not survive relaxation for most materials. Run the
retention check in tutorial 3 **before** any of this.

This recipe used to live in `flexo2d`'s `docs/lattices.md`, where it told the
reader to run a script that had already moved here. It is now in the
repository that contains both the code and the script.

## The four steps

1. **Build the structures.** `flexo2d_fem.core.build.ripple_series`, then
   relax each rippled cell's ions in DFT with the cell held fixed. Keep the
   atom ordering identical across configurations — the fit indexes atoms by
   position in the file.

2. **Find the bond cutoff.** `core.clusters.NeighbourShell` takes it
   directly. To see the coordination shells with their multiplicities first:

   ```sh
   python -m flexo2d_fem.harmonic --npz data/mos2_ripple.npz --center Mo --shells
   ```

   ```
   coordination shells around Mo in the reference configuration:
       dist/nm  per centre   pair
       0.23604           6   Mo-S
       0.39363           6   Mo-S
       0.50415          12   Mo-S

   pick --cutoff inside the gap after the shell(s) you want
   ```

   Put the cutoff in the gap *after* the shell you want — 0.30 nm here.

3. **Pick charges so that one local unit is neutral.** `NeighbourShell`
   divides each shared neighbour's weight by its bond count, so for h-BN
   (B with 3 N, each N bonded to 3 B) a unit is `1 B + 3 × (1/3) N` and
   neutrality means `q_B + q_N = 0`. The run reports the cluster net charge;
   it should sit at zero, and a nonzero value means the unit does not tile
   the sheet or the charges do not balance.

4. **Run it.** `examples/scripts/new_material.py` is a template with a
   `CONFIG` block at the top — `NPZ`, `CENTER`, `SHELL`, `CUTOFF`, `CHARGES`
   and `SHOW_SHELLS`. Set `SHOW_SHELLS = True` for step 2, then edit the rest
   and run it again.

## When the built-in mode does not fit

The built-in `DeformationMode` assumes a sheet rippled along **one** axis,
with the out-of-plane response at the fundamental and the in-plane response
at the second harmonic. That holds for any in-plane centrosymmetric 2D
material bent this way.

For something else — biaxial bending, torsion, a polar monolayer with a
non-zero intrinsic dipole — write a new `DeformationMode`: declare the
displacement ansatz and the constitutive law, and
`harmonic.modes` derives the closed forms and their units by harmonic
matching. Nothing downstream changes. See
[harmonic-derivation.md](harmonic-derivation.md) for what a mode has to
declare.

The other two extension points are `ClusterScheme` (how the sheet is cut into
neutral units) and `ChargeModel` (what charge each atom carries).
