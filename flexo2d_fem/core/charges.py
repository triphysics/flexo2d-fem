"""Charge models.

The point-charge dipole model needs one charge per atom per configuration.
Two sources are supported:

* :class:`FixedCharges` -- one charge per element, the same in every
  configuration. This is the rigid-ion model: the dipole then responds only to
  how the atoms move.
* :class:`TabulatedCharges` -- a charge for every atom in every configuration,
  e.g. from a Bader / DDEC / Hirshfeld analysis. This adds the charge-transfer
  contribution to the response.
* :class:`BornCharges` -- a 3x3 Born effective charge *tensor* per element,
  from a ``LEPSILON`` DFT run via :mod:`flexo2d.vasp`. Unlike the other two
  this is not a scalar: the charge that converts a displacement into a dipole
  depends on the direction of the displacement, and in a 2D material the
  in-plane and out-of-plane values differ by a lot -- for h-BN by a factor of
  ten. Since bending moves atoms along the local *normal*, which value is used
  decides the answer, so a scalar model cannot be trusted for curvature.

Both can be post-processed with :func:`neutralize` (remove the small net charge
that population analyses leave behind) and :func:`fourier_smooth` (suppress
numerical noise in a per-atom charge profile while keeping its leading
harmonics).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Protocol, Sequence

import numpy as np

from .clusters import local_normals
from .structure import ConfigSeries, Structure


class ChargeModel(Protocol):
    """Anything that can hand out one charge per atom for a configuration."""

    def charges(self, structure: Structure, index: int) -> np.ndarray:
        ...


@dataclass
class FixedCharges:
    """One charge per element, constant across the series (rigid-ion model).

    Parameters
    ----------
    by_species
        ``{element_symbol: charge_in_e}``.
    """

    by_species: Mapping[str, float]

    def charges(self, structure: Structure, index: int = 0) -> np.ndarray:
        try:
            return np.array(
                [float(self.by_species[s]) for s in structure.species], dtype=float
            )
        except KeyError as exc:
            missing = sorted(set(structure.species) - set(self.by_species))
            raise KeyError(
                f"no charge given for {missing}; species present: "
                f"{structure.unique_species()}"
            ) from exc

    def net_charge(self, structure: Structure) -> float:
        return float(self.charges(structure).sum())


@dataclass
class TabulatedCharges:
    """Per-atom, per-configuration charges, shape ``(n_config, n_atoms)``.

    The escape hatch: charges computed elsewhere -- a Bader partition, a
    Hirshfeld analysis, a DDEC6 run -- one row per configuration, in the
    series' order and the structure's atom order.

    Use it when the charge really does vary with the deformation, which is
    what distinguishes it from :class:`FixedCharges`. It cannot be used
    for a tube series, where each tube is its own structure rather than a
    configuration of one series; :class:`FixedCharges` or
    :class:`BornCharges` are what :func:`flexo2d.tube_flexo` takes.

    Being an input of assigned per-atom charges, it inherits the whole
    objection to that class of method: see *What is a result here, and
    what is not* in the README.
    """

    table: np.ndarray

    def __post_init__(self) -> None:
        self.table = np.asarray(self.table, dtype=float)
        if self.table.ndim != 2:
            raise ValueError(
                f"charge table must be (n_config, n_atoms), got {self.table.shape}"
            )

    def charges(self, structure: Structure, index: int) -> np.ndarray:
        if index >= len(self.table):
            raise IndexError(
                f"configuration {index} requested but the charge table has "
                f"{len(self.table)} rows"
            )
        row = self.table[index]
        if len(row) != structure.n_atoms:
            raise ValueError(
                f"charge row {index} has {len(row)} entries but the structure "
                f"has {structure.n_atoms} atoms"
            )
        return row.copy()


@dataclass
class BornCharges:
    """Born effective charge tensors, carried along a curved sheet.

    This is the rigid-ion model done properly. A scalar charge asserts that a
    displacement in any direction produces a dipole proportional to it; the
    Born tensor is the actual linear response, ``dp_i = Z*_ij u_j``, and it is
    the only charge definition with that property. A Bader or Hirshfeld charge
    is a partition of the ground-state density and is not a response at all.

    For a 2D material the distinction is not academic. In monolayer h-BN
    ``Z*_parallel = 2.705 e`` while ``Z*_perp = 0.268 e``: the sigma framework
    is strongly ionic in the plane and the pi electrons barely follow motion
    out of it. Bending displaces atoms along the local normal, so the
    out-of-plane value is the one that matters, and a model built on the
    in-plane value -- or on a formal or Bader charge near 1 e -- overstates the
    flexoelectric response several-fold.

    The tensor is given in the Cartesian frame of the *flat* cell, where the
    third axis is the sheet normal. On a rippled or rolled sheet that frame
    rotates from atom to atom, so the tensor is rotated with it: at an atom
    whose local normal is ``n``,

        ``Z*_lab = Z_parallel (I - n n^T) + Z_perp n n^T``

    with ``n`` measured from the geometry by
    :func:`flexo2d_fem.core.clusters.local_normals`. The normals are recomputed for
    every configuration, so a series of ripples of increasing amplitude is
    handled without any input beyond the flat-cell tensors.

    This form needs the in-plane part of the tensor to be isotropic, which
    hexagonal and trigonal symmetry guarantee (h-BN, MoS2, graphene-like
    sheets). It is rejected otherwise: an anisotropic in-plane tensor would
    have to have its in-plane axes transported along the curved surface, and
    for a sheet rolled into a tube there is no global way to do that. For
    phosphorene, whose two in-plane directions are inequivalent, use
    :class:`TabulatedCharges` built per atom instead.

    Parameters
    ----------
    by_species
        ``{element_symbol: (3, 3) array}`` in e, in the flat cell's Cartesian
        frame. Get it from
        :func:`flexo2d.vasp.born_charges_by_species`, which also enforces the
        acoustic sum rule -- do not skip that, or the dipole of a cluster will
        depend on where its origin is placed.
    normal_species
        Passed to :func:`~flexo2d_fem.core.clusters.local_normals`: the element whose
        sublattice defines the mid-surface. Needed for a multilayer such as
        MoS2 (use ``"Mo"``); leave as ``None`` for a single-plane sheet such
        as h-BN. If the normals come out unreliable you get a warning telling
        you to set it.
    normal_cutoff
        Neighbour cutoff in nm for the plane fit. ``None`` derives it from the
        structure.
    isotropy_tol
        Largest relative splitting of the two in-plane eigenvalues accepted
        before the tensor is refused, as a fraction of the in-plane magnitude.
    """

    by_species: Mapping[str, np.ndarray]
    normal_species: str | None = None
    normal_cutoff: float | None = None
    isotropy_tol: float = 0.02

    def __post_init__(self) -> None:
        pairs: dict[str, tuple[float, float]] = {}
        for name, raw in self.by_species.items():
            z = np.asarray(raw, dtype=float)
            if z.shape != (3, 3):
                raise ValueError(
                    f"Born tensor for {name!r} has shape {z.shape}, need (3, 3)"
                )
            z = 0.5 * (z + z.T)
            scale = max(float(np.abs(z).max()), 1e-12)
            mixing = float(max(abs(z[0, 2]), abs(z[1, 2])))
            if mixing > self.isotropy_tol * scale:
                raise ValueError(
                    f"the Born tensor for {name!r} couples in-plane motion to "
                    f"the normal (|Z_xz|, |Z_yz| up to {mixing:.4f} e, "
                    f"{100 * mixing / scale:.1f}% of the tensor), so it is not "
                    "of the form this model can rotate onto a curved sheet.\n"
                    "Either the flat cell's third axis is not the sheet normal "
                    "-- standardize the cell before the LEPSILON run -- or the "
                    "coupling is real, which happens whenever the site "
                    "symmetry of an atom permits it. Monolayer phosphorene is "
                    "the example: its Born tensor is almost purely "
                    "Z_yz = Z_zy ~ 0.28 e with every diagonal component zero, "
                    "because displacing an atom along the armchair direction "
                    "tilts the pucker and makes an out-of-plane dipole. No "
                    "pair (Z_parallel, Z_perp) describes that. Such a sheet "
                    "needs per-atom tensors contracted with displacements from "
                    "a reference, or -- with no charges assigned at all -- "
                    "flexo2d.density.radial_moment."
                )
            ev = np.linalg.eigvalsh(z[:2, :2])
            spread = float(ev.max() - ev.min())
            if spread > self.isotropy_tol * scale:
                raise ValueError(
                    f"the in-plane Born tensor for {name!r} is anisotropic "
                    f"(eigenvalues {ev[0]:.4f}, {ev[1]:.4f} e, split by "
                    f"{100 * spread / scale:.1f}%). Rotating such a tensor "
                    "onto a curved sheet needs its in-plane axes transported "
                    "along the surface, which is not possible globally on a "
                    "tube. Use TabulatedCharges with per-atom charges instead."
                )
            pairs[name] = (float(0.5 * ev.sum()), float(z[2, 2]))
        self._pairs = pairs

    @property
    def pairs(self) -> dict[str, tuple[float, float]]:
        """``{element: (Z_parallel, Z_perp)}`` in e -- what the tensors reduce to."""
        return dict(self._pairs)

    def charge_tensors(self, structure: Structure, index: int = 0) -> np.ndarray:
        """Born tensors per atom in the **crystal** frame, shape ``(n_atoms, 3, 3)``.

        No geometry enters: this is a species lookup. The rotation into the lab
        frame is applied one cluster at a time by
        :func:`~flexo2d_fem.harmonic.fields.cluster_dipole`, using the frame from
        :meth:`normals`, because the tensor has to be transported in a frame
        common to the whole cluster.

        Giving each atom its own frame instead -- the obvious thing to do --
        is wrong, and not by a little. A cluster dipole is built from bond
        vectors of order 0.15 nm, while bending displaces atoms along the
        normal by order 0.01 nm. If the atoms of one cluster carry frames that
        differ by an angle ``theta ~ bond / R`` (0.17 rad on a 0.74 nm tube),
        each bond vector leaks ``theta * 0.15 nm`` into its neighbour's normal
        direction, which is larger than the signal; for h-BN it inflates the
        coefficient by a factor of thirty. The identity that lets a dipole be
        written as a sum of ``charge x position`` at all requires the charge to
        be the *same tensor* for every member, so that the terms telescope into
        displacements.
        """
        missing = sorted(set(structure.species) - set(self._pairs))
        if missing:
            raise KeyError(
                f"no Born tensor given for {missing}; have "
                f"{sorted(self._pairs)}"
            )
        par = np.array([self._pairs[s][0] for s in structure.species])
        perp = np.array([self._pairs[s][1] for s in structure.species])
        out = np.zeros((structure.n_atoms, 3, 3))
        out[:, 0, 0] = out[:, 1, 1] = par
        out[:, 2, 2] = perp
        return out

    def normals(self, structure: Structure) -> np.ndarray:
        """Local sheet normal at every atom, shape ``(n_atoms, 3)``.

        The third crystal axis of the flat cell is the sheet normal, so this is
        where that axis has rotated to. Measured from the geometry by
        :func:`flexo2d_fem.core.clusters.local_normals` with this model's settings.
        """
        return local_normals(structure, self.normal_cutoff,
                             reference_species=self.normal_species)

    def net_charge(self, structure: Structure) -> float:
        """Largest element of ``sum_a Z*_a`` in the crystal frame, in e.

        Zero for a neutral cell whose tensors satisfy the acoustic sum rule.
        Unlike the lab-frame sum this is a property of the chemistry alone, so
        it does not drift with curvature.
        """
        return float(np.abs(self.charge_tensors(structure).sum(axis=0)).max())


def atom_charges(model: ChargeModel, structure: Structure, index: int
                 ) -> np.ndarray:
    """Per-atom charges from any model: ``(n,)`` scalars or ``(n, 3, 3)`` tensors.

    The downstream dipole and neutrality routines accept either shape, so this
    is the one place that has to know which kind of model it was handed.
    """
    tensor = getattr(model, "charge_tensors", None)
    if tensor is not None:
        return tensor(structure, index)
    return model.charges(structure, index)


# --------------------------------------------------------------- processing
def neutralize(table: np.ndarray, groups: Sequence[Sequence[int]] | None = None
               ) -> np.ndarray:
    """Remove the residual net charge of each configuration.

    Population analyses do not sum to exactly zero. Spreading the residual
    evenly over the atoms keeps every local unit neutral, which a dipole model
    requires -- otherwise the "dipole" depends on where you put the origin.

    Parameters
    ----------
    table
        ``(n_config, n_atoms)`` charges.
    groups
        Optional atom groups to spread the residual over separately (e.g. one
        group per element). ``None`` spreads it over all atoms equally.
    """
    table = np.asarray(table, dtype=float)
    out = table.copy()
    if groups is None:
        out -= table.sum(axis=1, keepdims=True) / table.shape[1]
        return out
    residual = table.sum(axis=1)
    total = sum(len(g) for g in groups)
    if total == 0:
        raise ValueError("groups are empty")
    for g in groups:
        g = np.asarray(g, dtype=int)
        out[:, g] -= (residual / total)[:, None]
    return out


def fourier_smooth(profile: np.ndarray, n_harmonics: int = 3) -> np.ndarray:
    """Keep only the `n_harmonics` strongest Fourier components of a profile.

    Take the real part of the DFT, keep the `n_harmonics` largest-magnitude
    components, zero the rest, and transform back. Use it on a per-atom charge
    profile along the ripple to remove sampling noise without touching the
    physical harmonics.

    Parameters
    ----------
    profile
        1D profile, or ``(n_config, n_points)`` to smooth each row.
    n_harmonics
        How many components to keep.
    """
    arr = np.asarray(profile, dtype=float)
    if arr.ndim == 2:
        return np.array([fourier_smooth(row, n_harmonics) for row in arr])
    if arr.ndim != 1:
        raise ValueError(f"profile must be 1D or 2D, got shape {arr.shape}")
    if n_harmonics < 1:
        raise ValueError("n_harmonics must be >= 1")

    spectrum = np.real(np.fft.fft(arr) / np.sqrt(len(arr)))
    keep = np.argsort(np.abs(spectrum))[::-1][:n_harmonics]
    filtered = np.zeros_like(spectrum)
    filtered[keep] = spectrum[keep]
    return np.real(np.fft.ifft(filtered * np.sqrt(len(arr))))


def charges_from_reference_set(name: str) -> FixedCharges:
    """A :class:`FixedCharges` model from :data:`flexo2d_fem.core.species.REFERENCE_CHARGE_SETS`."""
    from .species import REFERENCE_CHARGE_SETS

    try:
        return FixedCharges(dict(REFERENCE_CHARGE_SETS[name]))
    except KeyError as exc:
        raise KeyError(
            f"unknown charge set {name!r}; known: "
            f"{sorted(REFERENCE_CHARGE_SETS)}"
        ) from exc


def check_series(model: ChargeModel, series: ConfigSeries, tol: float = 1e-6
                 ) -> np.ndarray:
    """Net charge of every configuration under `model`; warns via the result.

    Returns the array of net charges so callers can assert on it.
    """
    out = []
    for i, s in enumerate(series):
        q = atom_charges(model, s, i)
        total = q.sum(axis=0)
        out.append(float(np.abs(total).max()) if q.ndim == 3 else float(total))
    return np.array(out, dtype=float)
