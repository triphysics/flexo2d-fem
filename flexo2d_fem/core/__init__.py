"""Shared machinery, vendored from ``flexo2d``.

Every module here is a copy, not a fork with intent: ``structure``,
``species``, ``charges``, ``clusters``, ``fields``, ``units``, ``io``,
``build`` and ``plotting`` were taken verbatim from the ``flexo2d``
repository so that this
package is clonable and runnable on its own, with no second install and no
dependency on a package that is not published anywhere.

The one deliberate change: ``flexo2d/plots.py``'s nine private helpers
(``_figure``, ``_slot``, ``_style``, ``_theme``, ``_titles``, ``_label``,
``_axis_labels``, ``_finish``, ``_legend``) are **public** here. The harmonic
half imported them across a package boundary while they were private, which
is a dependency that any refactor upstream would have broken silently. A
vendored copy should not also ship that hazard.

``build`` is here because a package about ripples that cannot *construct*
a ripple would be crippled: ``ripple_series`` and ``isometric_ripple`` live
in it. Its sibling helpers for hexagonal sheets -- ``planar_supercell`` and
``prepare_sheet`` -- are **not** vendored; they live in ``flexo2d/tube.py``
and ``flexo2d/lattice.py``, which are the nanotube route and explicitly not
this package's job. Where ``build``'s messages mention them they name the
upstream package, not a local path that does not exist.

The cost of vendoring, stated so it is not forgotten: these ~3,200 lines will
drift from upstream. A bug fixed in ``flexo2d/charges.py`` does not reach the
copy. The commit they were taken from is recorded in the repository README,
so a future ``diff`` is possible.
"""

from __future__ import annotations
