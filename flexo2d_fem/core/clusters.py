"""Partitioning a structure into local dipole units ("clusters").

A flexoelectric calculation from point charges needs the sheet cut into
charge-neutral local units whose dipole moment is well defined. For a TMD each
unit is one metal atom plus its chalcogen shell; for h-BN a B with its three N,
and so on.

:class:`NeighbourShell` does this generically from a distance cutoff, including
periodic images, and assigns each shared neighbour a weight of 1/(number of
bonds it makes) so the units tile the sheet exactly once. :class:`ExplicitGroups`
is the escape hatch for structures where you want to dictate the grouping.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Protocol, Sequence

import numpy as np

from .structure import Structure


@dataclass(frozen=True)
class Cluster:
    """One local dipole unit.

    Attributes
    ----------
    center
        Index of the central atom.
    members
        Atom indices contributing to this unit, the centre included. An atom
        may appear more than once when several of its periodic images bond to
        the same centre.
    weights
        Weight of each member, shape ``(M,)``.
    offsets
        Cartesian lattice-image offset in nm to add to each member's position,
        shape ``(M, 3)``. Needed because a dipole must be built from unwrapped
        coordinates.
    """

    center: int
    members: np.ndarray
    weights: np.ndarray
    offsets: np.ndarray

    def positions(self, structure: Structure) -> np.ndarray:
        """Unwrapped member coordinates, shape ``(M, 3)``."""
        return structure.positions[self.members] + self.offsets


class ClusterScheme(Protocol):
    """Anything that can cut a structure into local dipole units."""

    def clusters(self, structure: Structure) -> list[Cluster]:
        ...


def _image_range(structure: Structure, cutoff: float) -> list[np.ndarray]:
    """Lattice translation vectors to search, given a distance `cutoff`."""
    recip = np.linalg.inv(structure.cell).T       # rows: b_i with b_i.a_j = delta_ij
    spans = []
    for i in range(3):
        if not structure.pbc[i]:
            spans.append(np.array([0]))
            continue
        spacing = 1.0 / np.linalg.norm(recip[i])  # interplanar spacing along a_i
        n = int(np.ceil(cutoff / spacing))
        spans.append(np.arange(-n, n + 1))
    return [
        np.array([i, j, k])
        for i in spans[0]
        for j in spans[1]
        for k in spans[2]
    ]


@dataclass
class NeighbourShell:
    """Build one cluster per `center_species` atom from a distance cutoff.

    Parameters
    ----------
    center_species
        Element symbol(s) acting as cluster centres (the metal in a TMD).
    shell_species
        Element symbol(s) allowed in the shell. ``None`` means "everything
        that is not a centre".
    cutoff
        Bond cutoff in nm. Pick it in the gap between the first and second
        neighbour shell; :meth:`report_shells` helps.
    share_weights
        Divide each neighbour's weight by the number of bonds it makes, so the
        clusters tile the sheet exactly once. Leave this on unless you know
        you want overlapping units.
    require_neutral
        Tolerance for the net charge of a cluster. Checked by
        :func:`~flexo2d_fem.harmonic.fields.dipole_field`, not here.
    """

    center_species: Sequence[str] | str
    shell_species: Sequence[str] | str | None = None
    cutoff: float = 0.30
    share_weights: bool = True
    min_coordination: int = 1

    def _shell_indices(self, structure: Structure) -> np.ndarray:
        """Indices of the atoms allowed in a shell."""
        if self.shell_species is None:
            centre_set = (
                {self.center_species}
                if isinstance(self.center_species, str)
                else set(self.center_species)
            )
            return structure.indices_of(
                [s for s in structure.unique_species() if s not in centre_set]
            )
        return structure.indices_of(self.shell_species)

    def clusters(self, structure: Structure) -> list[Cluster]:
        centers = structure.indices_of(self.center_species)
        if len(centers) == 0:
            raise ValueError(
                f"no atoms of species {self.center_species!r} in the structure "
                f"(present: {structure.unique_species()})"
            )
        shell = self._shell_indices(structure)

        images = _image_range(structure, self.cutoff)
        shifts = np.array([img @ structure.cell for img in images])  # (I, 3)

        # bonds[c] = list of (shell_atom_index, cartesian_offset)
        bonds: dict[int, list[tuple[int, np.ndarray]]] = {}
        bond_count = np.zeros(structure.n_atoms, dtype=float)
        cutoff2 = self.cutoff**2
        for c in centers:
            rc = structure.positions[c]
            found: list[tuple[int, np.ndarray]] = []
            for j in shell:
                d0 = structure.positions[j] - rc
                d = d0[None, :] + shifts                      # (I, 3)
                dist2 = np.einsum("ij,ij->i", d, d)
                hit = np.nonzero(dist2 <= cutoff2)[0]
                for h in hit:
                    # an atom is never its own neighbour, but its periodic
                    # images may be (matters when centre and shell species
                    # are the same element)
                    if int(j) == int(c) and dist2[h] < 1e-12:
                        continue
                    found.append((int(j), shifts[h].copy()))
                    bond_count[j] += 1.0
            if len(found) < self.min_coordination:
                raise ValueError(
                    f"atom {c} ({structure.species[c]}) has only {len(found)} "
                    f"neighbour(s) within {self.cutoff} nm; the cutoff is too "
                    "small or the structure is broken"
                )
            bonds[int(c)] = found

        out: list[Cluster] = []
        for c in centers:
            found = bonds[int(c)]
            members = [int(c)] + [j for j, _ in found]
            offsets = [np.zeros(3)] + [o for _, o in found]
            if self.share_weights:
                weights = [1.0] + [1.0 / bond_count[j] for j, _ in found]
            else:
                weights = [1.0] * len(members)
            out.append(
                Cluster(
                    center=int(c),
                    members=np.array(members, dtype=int),
                    weights=np.array(weights, dtype=float),
                    offsets=np.array(offsets, dtype=float),
                )
            )
        return out

    # ------------------------------------------------------------ diagnostics
    def report_shells(
        self, structure: Structure, max_distance: float = 0.6, n: int = 12,
        group_tol: float = 5e-3,
    ) -> list[tuple[float, float, str, str]]:
        """Coordination shells around the centres, to help choose :attr:`cutoff`.

        Distances within `group_tol` of each other are reported as one shell.
        Look for the gap in the distance column and put :attr:`cutoff` in it.

        Returns
        -------
        list of (distance_nm, neighbours_per_centre, centre_symbol, shell_symbol)
            Sorted by distance, at most `n` entries. ``neighbours_per_centre``
            counts periodic images, so it is the multiplicity a cluster would
            actually pick up.
        """
        centers = structure.indices_of(self.center_species)
        if len(centers) == 0:
            raise ValueError(
                f"no atoms of species {self.center_species!r} in the structure "
                f"(present: {structure.unique_species()})"
            )
        shell = self._shell_indices(structure)
        images = _image_range(structure, max_distance)
        shifts = np.array([img @ structure.cell for img in images])

        rows: list[tuple[float, str, str]] = []
        for c in centers:
            rc = structure.positions[c]
            for j in shell:
                d = (structure.positions[j] - rc)[None, :] + shifts
                for dist in np.sqrt(np.einsum("ij,ij->i", d, d)):
                    if 1e-6 < dist <= max_distance:
                        rows.append(
                            (float(dist), str(structure.species[c]),
                             str(structure.species[j]))
                        )
        rows.sort()

        grouped: list[tuple[float, float, str, str]] = []
        i = 0
        n_centers = len(centers)
        while i < len(rows) and len(grouped) < n:
            j = i
            while j < len(rows) and rows[j][0] - rows[i][0] <= group_tol:
                j += 1
            chunk = rows[i:j]
            pairs = sorted({(a, b) for _, a, b in chunk})
            grouped.append((
                float(np.mean([r[0] for r in chunk])),
                len(chunk) / n_centers,
                "/".join(sorted({a for a, _ in pairs})),
                "/".join(sorted({b for _, b in pairs})),
            ))
            i = j
        return grouped


@dataclass
class ExplicitGroups:
    """Clusters given by hand.

    Parameters
    ----------
    groups
        One entry per cluster: ``(center_index, member_indices, weights)``.
        Offsets are taken to be zero, so supply coordinates that are already
        unwrapped.
    """

    groups: Sequence[tuple[int, Sequence[int], Sequence[float]]]

    def clusters(self, structure: Structure) -> list[Cluster]:
        out = []
        for center, members, weights in self.groups:
            members = np.asarray(members, dtype=int)
            weights = np.asarray(weights, dtype=float)
            if len(members) != len(weights):
                raise ValueError(
                    f"cluster at {center}: {len(members)} members but "
                    f"{len(weights)} weights"
                )
            if members.max(initial=0) >= structure.n_atoms:
                raise ValueError(
                    f"cluster at {center} refers to atom "
                    f"{members.max()} but the structure has "
                    f"{structure.n_atoms} atoms"
                )
            out.append(
                Cluster(
                    center=int(center),
                    members=members,
                    weights=weights,
                    offsets=np.zeros((len(members), 3)),
                )
            )
        return out


# ------------------------------------------------------------ local geometry
def local_normals(structure: Structure, cutoff: float | None = None, *,
                  reference_species: str | None = None,
                  planarity_tol: float = 0.15,
                  min_neighbours: int = 3) -> np.ndarray:
    """Unit normal of the sheet at every atom, shape ``(n_atoms, 3)``.

    A plane is least-squares fitted to each atom and its neighbours; the normal
    is the eigenvector of the smallest eigenvalue of their covariance. The sign
    is arbitrary and carries no meaning -- the quantity this is wanted for,
    the projector ``n n^T``, does not depend on it.

    Which neighbours is the whole question. By default an atom's *own
    sublattice* is used, because in a layered crystal each sublattice is a
    plane while a mixed-species environment need not be: the six sulphurs
    around a molybdenum form a trigonal prism, and no plane fits it.

    Parameters
    ----------
    structure
        Any configuration. Periodic images are included along the directions
        the cell says are periodic.
    cutoff
        Neighbour cutoff in nm. ``None`` picks ``1.25`` times the shortest
        same-sublattice distance in the structure, which captures the first
        ring and nothing else in a hexagonal or rectangular sheet.
    reference_species
        Fit the plane using only atoms of this element, and give every atom the
        normal of the nearest such atom. Name the element that defines the
        mid-surface -- ``"Mo"`` for MoS2 -- whenever a sublattice of the
        structure is not itself planar. In MoS2 the in-plane S-S distance
        (0.316 nm) and the S-S distance across the layer (0.313 nm) are equal
        to one percent, so no cutoff can separate them and the S sublattice has
        no normal; the Mo one does.
    planarity_tol
        Warn when the fitted neighbourhood is not flat enough for its normal to
        mean anything: the test is the ratio of the smallest to the second
        smallest eigenvalue of the covariance. Curvature raises this ratio as
        ``(cutoff / R)^2``, so it stays far below the default for any sheet
        this package can build, and a value near 1 means the neighbour set is
        three-dimensional and the normal is noise.
    min_neighbours
        Fewest neighbours that define a plane.

    Returns
    -------
    numpy.ndarray
        ``(n_atoms, 3)`` unit vectors.
    """
    pos = structure.positions
    species = list(structure.species)

    if reference_species is not None:
        if reference_species not in species:
            raise ValueError(
                f"reference_species={reference_species!r} is not in the "
                f"structure; present: {structure.unique_species()}"
            )
        groups = {reference_species: [i for i, s in enumerate(species)
                                      if s == reference_species]}
    else:
        groups = {}
        for i, s in enumerate(species):
            groups.setdefault(s, []).append(i)

    if cutoff is None:
        cutoff = 1.25 * _shortest_same_group_distance(structure, groups)

    images = np.array([im @ structure.cell for im in
                       _image_range(structure, cutoff)])

    fitted: dict[int, np.ndarray] = {}
    worst_ratio = 0.0
    for members in groups.values():
        sub = pos[members]
        cloud = (sub[None, :, :] + images[:, None, :]).reshape(-1, 3)
        for idx in members:
            d = cloud - pos[idx]
            r = np.linalg.norm(d, axis=1)
            v = d[(r > 1e-8) & (r <= cutoff)]
            if len(v) < min_neighbours:
                raise ValueError(
                    f"atom {idx} ({species[idx]}) has only {len(v)} "
                    f"same-sublattice neighbours within {cutoff:.3f} nm; a "
                    "plane needs at least three. Raise `cutoff`."
                )
            v = np.vstack([np.zeros(3), v])
            v = v - v.mean(axis=0)
            evals, evecs = np.linalg.eigh(v.T @ v)
            fitted[idx] = evecs[:, 0]
            if evals[1] > 0:
                worst_ratio = max(worst_ratio, float(evals[0] / evals[1]))

    if worst_ratio > planarity_tol:
        warnings.warn(
            f"the neighbourhoods used for the local normal are not planar "
            f"(worst eigenvalue ratio {worst_ratio:.3f} > {planarity_tol:g}), "
            "so the normals are unreliable. Pass `reference_species` naming "
            "the element whose sublattice defines the mid-surface, or reduce "
            "`cutoff`.",
            RuntimeWarning,
            stacklevel=2,
        )

    if reference_species is None:
        return np.array([fitted[i] for i in range(structure.n_atoms)])

    ref = np.array(groups[reference_species])
    ref_pos = pos[ref]
    out = np.zeros((structure.n_atoms, 3))
    for i in range(structure.n_atoms):
        d = (ref_pos[None, :, :] + images[:, None, :]).reshape(-1, 3) - pos[i]
        nearest = int(np.argmin(np.linalg.norm(d, axis=1))) % len(ref)
        out[i] = fitted[ref[nearest]]
    return out


def _shortest_same_group_distance(structure: Structure,
                                  groups: dict[str, list[int]]) -> float:
    """Shortest distance between two atoms of the same group, in nm."""
    best = np.inf
    images = np.array([im @ structure.cell for im in
                       _image_range(structure, 1.0)])
    for members in groups.values():
        if len(members) < 2 and len(images) < 2:
            continue
        sub = structure.positions[members]
        cloud = (sub[None, :, :] + images[:, None, :]).reshape(-1, 3)
        for p in sub:
            r = np.linalg.norm(cloud - p, axis=1)
            r = r[r > 1e-8]
            if len(r):
                best = min(best, float(r.min()))
    if not np.isfinite(best):
        raise ValueError(
            "could not find any same-sublattice neighbour within 1 nm; pass "
            "`cutoff` explicitly"
        )
    return best


def frames_from_normals(normals: np.ndarray) -> np.ndarray:
    """Orthonormal frames whose third axis is each given normal, ``(n, 3, 3)``.

    Columns are the crystal axes expressed in lab coordinates, so ``frame @ v``
    takes a crystal-frame vector to the lab and ``v @ frame`` brings a lab
    vector back. The first two columns are an arbitrary pair spanning the
    tangent plane: any choice gives the same answer for a tensor whose in-plane
    part is isotropic, which is the only case
    :class:`flexo2d_fem.core.charges.BornCharges` accepts.
    """
    n = np.asarray(normals, dtype=float)
    n = n / np.linalg.norm(n, axis=1)[:, None]
    # A reference axis that is never parallel to the normal.
    helper = np.where((np.abs(n[:, 0]) < 0.9)[:, None],
                      np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
    t1 = np.cross(helper, n)
    t1 /= np.linalg.norm(t1, axis=1)[:, None]
    t2 = np.cross(n, t1)
    return np.stack([t1, t2, n], axis=2)
