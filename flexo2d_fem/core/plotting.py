"""Every figure this package draws.

One module, so that there is one palette, one set of mark sizes and one idea
of what a legend is: the figures are read as a set. The second half --
:func:`plot_profiles` onwards -- is the per-result diagnostic panel that
:mod:`~flexo2d_fem.harmonic.pipeline` produces; the first half is the DFT comparison set.
``flexo2d_fem.core.plotting`` is the old name of the second half and still works.

Separate from everything else because it is the only module that needs
matplotlib: ``import flexo2d_fem`` does not pull it in, and nothing here is
imported by the physics. Each function takes plain arrays and returns a
:class:`matplotlib.figure.Figure`, so the figures can be rebuilt from saved
numbers without re-reading a CHGCAR.

Every figure here is a *check* as much as a picture. The ones worth looking at
first:

* :func:`polarization` -- the result, and its own error bar. The lower panel
  plots each route's ``P_r / kappa`` against its own mean, so a response that
  is purely ``1/R`` is a flat line at zero. Curvature there is the leading
  systematic, and it is visible long before it is large enough to notice in a
  table.
* :func:`ripple_retention` -- whether the imposed ripple survived relaxation.
  A point far below the diagonal means the configuration is a flat sheet
  under uniaxial strain wearing a ripple's label.
* :func:`bending_modulus` -- a charge-free check on the tube geometry. If the
  tubes were built wrong, the points do not lie on a line through the origin.
* :func:`born_charges` -- why a Bader charge and a Born charge give answers
  that differ by a factor of four: bending couples through ``Z*_perp``, which
  is far below both the formal and the Bader charge.

Colours come from a fixed, pre-validated three-slot categorical palette, in a
fixed order, and a route keeps its colour across every figure -- so "the blue
one" means the same thing in all of them. Series are also distinguished by
marker, and labelled directly, so nothing is carried by colour alone.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np

import matplotlib.pyplot as plt
from matplotlib.figure import Figure

__all__ = ["Route", "Theme", "LIGHT", "DARK", "ALL_PAIRS_CAP",
           "polarization", "bending_modulus", "ripple_retention",
           "born_charges", "coefficients", "shapes", "density_profile",
           "save"]


@dataclass(frozen=True)
class Theme:
    """Surfaces, inks and the categorical slots, for one mode.

    The two instances below are *selected* for their own surface, not a
    lightness flip of one another.
    """

    surface: str
    text: str
    muted: str
    grid: str
    series: tuple[str, ...]
    ramp: tuple[str, ...]


# The reference categorical palette, in its validated order. Its first three
# slots are the ones that clear the colour-vision-deficiency floors for
# *every* pair and not only for adjacent ones, so a figure whose series are
# scattered points keeps to ``series[:ALL_PAIRS_CAP]``; a figure made of lines
# or bars, where only neighbouring slots are ever compared directly, may use
# the full eight. Past eight there is no ninth hue: fold the tail together or
# facet.
ALL_PAIRS_CAP = 3

LIGHT = Theme(
    surface="#ffffff", text="#191919", muted="#666666", grid="#e9e9e9",
    series=("#257de0", "#f47230", "#00b894", "#f2a600",
            "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"),
    # One-hue ordinal ramp, no step lighter than 250 so the palest mark still
    # separates from the surface.
    ramp=("#84b9f3", "#6aabf1", "#519ced", "#257de0", "#1b64be", "#0f4a96"),
)
DARK = Theme(
    surface="#191919", text="#efefef", muted="#9c9c9c", grid="#333333",
    series=("#338ced", "#e76624", "#00a888", "#d28e05",
            "#e24d8b", "#0aac23", "#9887ef", "#eb6263"),
    ramp=("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac"),
)

MARKERS = ("o", "s", "^", "D", "v", "P", "X", "*")

# A route keeps its slot wherever it appears, so a colour means the same thing
# in every figure of a set. Anything not named here takes the next free slot in
# order of first appearance, never a generated hue.
_SLOTS = {"bader": 0, "born": 1, "density": 2}


def slot(label: str, order: list[str]) -> int:
    key = label.strip().lower()
    for name, i in _SLOTS.items():
        if name in key:
            return i
    if label not in order:
        order.append(label)
    taken = set(_SLOTS.values())
    free = [i for i in range(ALL_PAIRS_CAP) if i not in taken] or [0]
    return free[order.index(label) % len(free)]


def theme(theme: Theme | str) -> Theme:
    if isinstance(theme, Theme):
        return theme
    if theme == "light":
        return LIGHT
    if theme == "dark":
        return DARK
    raise ValueError(f"theme must be 'light', 'dark' or a Theme, got {theme!r}")


def figure(t: Theme, size, nrows=1, ncols=1, **kw) -> tuple[Figure, np.ndarray]:
    fig, axes = plt.subplots(nrows, ncols, figsize=size, **kw)
    fig.patch.set_facecolor(t.surface)
    axes = np.atleast_1d(np.asarray(axes, dtype=object)).ravel()
    for ax in axes:
        style(ax, t)
    return fig, axes


def style(ax, t: Theme, *, grid="y") -> None:
    """Hairline recessive chrome: no box, no dashes, no heavy rules."""
    ax.set_facecolor(t.surface)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.6)
        ax.spines[side].set_color(t.grid)
    ax.tick_params(colors=t.muted, labelsize=8, width=0.6, length=3)
    for lbl in ax.get_xticklabels() + ax.get_yticklabels():
        lbl.set_color(t.muted)
    if grid:
        ax.grid(True, axis=grid, color=t.grid, linewidth=0.6, linestyle="-")
        ax.set_axisbelow(True)


def titles(ax, t: Theme, title: str, subtitle: str = "") -> None:
    if subtitle:
        ax.set_title(subtitle, loc="left", fontsize=8, color=t.muted, pad=6)
    if title:
        ax.annotate(title, xy=(0, 1), xycoords="axes fraction",
                    xytext=(0, 26 if subtitle else 10),
                    textcoords="offset points", fontsize=11, color=t.text,
                    fontweight="semibold", ha="left", va="bottom")


def label(ax, t: Theme, x: float, y: float, text: str) -> None:
    """Direct label beside the last point of a series, in the text ink."""
    ax.annotate(text, xy=(x, y), xytext=(6, 0), textcoords="offset points",
                fontsize=8, color=t.text, va="center", ha="left")


def axis_labels(ax, t: Theme, xlabel: str = "", ylabel: str = "") -> None:
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=9, color=t.muted)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=9, color=t.muted)


def finish(fig: Figure) -> Figure:
    """Pack the figure.

    Panels with a locked aspect ratio -- the ripple profile, the tube
    cross-section, the retention square -- are the point of those figures, and
    tight_layout warns that it cannot honour both the aspect and its own
    spacing. It honours the aspect, which is the right answer, so the warning
    is noise.
    """
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",
                                message=".*not compatible with tight_layout.*")
        fig.tight_layout()
    return fig


def legend(ax, t: Theme, **kw) -> None:
    leg = ax.legend(frameon=False, fontsize=8, labelcolor=t.text, **kw)
    return leg


@dataclass
class Route:
    """One way of getting ``P_r`` out of the same set of tubes.

    Attributes
    ----------
    label
        Shown in the legend, and what fixes the colour. Containing "Bader",
        "Born" or "density" (in any case) pins the slot.
    curvatures, polarizations
        ``1/R`` in nm^-1 and ``P_r`` in e/nm, same length.
    slope, cubic
        The fitted ``a`` and ``c`` of ``P_r = a/R + c/R^3``, in e and e.nm^2.
        ``P_r`` is odd in curvature for any sheet whose flat state has a
        mirror plane or a two-fold axis, which is why there is no constant
        here: a free intercept fits a symmetry-forbidden term.
    """

    label: str
    curvatures: np.ndarray
    polarizations: np.ndarray
    slope: float = float("nan")
    cubic: float = 0.0

    def __post_init__(self) -> None:
        self.curvatures = np.asarray(self.curvatures, dtype=float)
        self.polarizations = np.asarray(self.polarizations, dtype=float)
        if self.curvatures.shape != self.polarizations.shape:
            raise ValueError(
                f"{self.label}: {self.curvatures.size} curvatures but "
                f"{self.polarizations.size} polarizations")
        if not np.isfinite(self.slope):
            k, p = self.curvatures, self.polarizations
            self.slope = float(np.dot(k, p) / np.dot(k, k)) if k.size else 0.0


def polarization(routes, *, name: str = "", theme="light") -> Figure:
    """``P_r`` against curvature for each route, and each route's own 1/R test.

    Upper panel: the data and the fitted ``a/R + c/R^3``, all on one axis and
    in absolute units, because the differences in *size* between the routes
    are the point. The density route is the potential step, which is the
    observable; the point-charge routes assign charge to atoms and see
    neither the electronic response nor the geometry correctly, so treat the
    gap between them as the size of the modelling error rather than as a
    decomposition into physical terms.

    Lower panel: the same data as ``P_r / kappa``, each route against its own
    mean, in percent. Pure ``1/R`` is a flat line at zero. Routes with wildly
    different magnitudes cannot be compared on one absolute axis, and a second
    y-scale would invent a relationship between them, so each is indexed to
    its own base instead. Monotonic drift here is a real higher-order term;
    scatter is noise.

    Two scalar charge models give *identical* lower panels, because ``f3131``
    is linear in the charges -- so curves that coincide are merged into one
    labelled with both names rather than hidden under each other.
    """
    t = theme(theme)
    fig, (top, bot) = plt.subplots(
        2, 1, figsize=(6.6, 6.4), sharex=True,
        gridspec_kw=dict(height_ratios=[2.0, 1.0], hspace=0.30))
    fig.patch.set_facecolor(t.surface)
    style(top, t)
    style(bot, t)

    order: list[str] = []
    drawn = []
    kmax = 0.0
    for r in routes:
        i = slot(r.label, order)
        c, mk = t.series[i], MARKERS[i]
        k = r.curvatures
        kmax = max(kmax, float(k.max()))
        fine = np.linspace(0.0, k.max() * 1.04, 200)
        top.plot(fine, r.slope * fine + r.cubic * fine ** 3,
                 color=c, linewidth=1.2, alpha=0.55, zorder=2)
        top.plot(k, r.polarizations, mk, color=c, markersize=6,
                 markeredgecolor=t.surface, markeredgewidth=1.0,
                 linestyle="none", zorder=3)
        j = int(np.argmax(k))
        label(top, t, k[j], r.polarizations[j], r.label)
        pk = r.polarizations / k
        drawn.append((r.label, c, mk, k, 100.0 * (pk / np.mean(pk) - 1.0)))

    # Merge curves that lie on top of one another, so a hidden series is never
    # mistaken for a missing one.
    groups: list[list[int]] = []
    for i, (_, _, _, k, rel) in enumerate(drawn):
        for g in groups:
            kk, rr = drawn[g[0]][3], drawn[g[0]][4]
            if kk.shape == k.shape and np.allclose(rr, rel, atol=1e-6):
                g.append(i)
                break
        else:
            groups.append([i])
    merged = False
    for g in groups:
        label, c, mk, k, rel = drawn[g[0]]
        if len(g) > 1:
            label = " = ".join(drawn[i][0] for i in g)
            merged = True
        bot.plot(k, rel, mk, color=c, markersize=5,
                 markeredgecolor=t.surface, markeredgewidth=1.0,
                 linestyle="-", linewidth=1.0, alpha=0.9, zorder=3,
                 label=label)

    top.axhline(0.0, color=t.grid, linewidth=0.8, zorder=1)
    bot.axhline(0.0, color=t.grid, linewidth=0.8, zorder=1)
    # Room on the right for the direct labels, which carry identity in the
    # upper panel so that it needs no legend box over the data.
    top.set_xlim(0.0, kmax * 1.22)
    axis_labels(top, t, "", r"$P_r$   (e/nm)")
    axis_labels(bot, t, r"curvature  $\kappa = 1/R$   (nm$^{-1}$)",
                 "deviation from\n" + r"pure $1/R$   (%)")
    titles(top, t, f"{name}: radial polarization of the tubes".strip(": "),
            r"lines are the symmetry-allowed fit  $P_r = a\kappa + c\kappa^3$;"
            r"  $f_{3131} = -2a$")
    titles(bot, t, "",
            "each route against its own mean: a flat line is a pure $1/R$ "
            "response"
            + ("   ·   coincident curves are merged" if merged else ""))
    legend(bot, t, loc="best", ncol=min(len(groups), 2))
    return finish(fig)


def bending_modulus(radii, strain_energy, *, modulus=None, spread=None,
                    name: str = "", theme="light") -> Figure:
    """Tube strain energy against ``1/R^2``: a check with no charges in it.

    `strain_energy` is per atom, in meV, relative to the flat sheet. The line
    is the through-origin fit; the points deviate from it by the amount the
    thin-plate description is wrong at that radius.
    """
    t = theme(theme)
    fig, (ax,) = figure(t, (6.4, 4.0))
    radii = np.asarray(radii, dtype=float)
    e = np.asarray(strain_energy, dtype=float)
    x = radii ** -2.0
    slope = float(np.dot(x, e) / np.dot(x, x))
    fine = np.linspace(0.0, x.max() * 1.05, 100)
    c = t.series[0]
    ax.plot(fine, slope * fine, color=c, linewidth=1.2, alpha=0.55, zorder=2)
    ax.plot(x, e, "o", color=c, markersize=6, markeredgecolor=t.surface,
            markeredgewidth=1.0, linestyle="none", zorder=3)
    for xi, ei, R in zip(x, e, radii):
        ax.annotate(f"{R:.2f}", xy=(xi, ei), xytext=(0, 8),
                    textcoords="offset points", fontsize=7, color=t.muted,
                    ha="center")
    ax.set_xlim(left=0.0)
    ax.set_ylim(bottom=0.0)
    axis_labels(ax, t, r"$1/R^2$   (nm$^{-2}$)",
                 "strain energy   (meV/atom)")
    sub = "labels are R in nm; the line is forced through the origin"
    if modulus is not None:
        sub = (f"bending modulus D = {modulus:.3f}"
               + (f" $\\pm$ {spread:.3f}" if spread is not None else "")
               + " eV   ·   " + sub)
    titles(ax, t, f"{name}: does the tube energy go as $1/R^2$?".strip(), sub)
    return finish(fig)


def ripple_retention(imposed, relaxed, *, name: str = "", theme="light"
                     ) -> Figure:
    """Relaxed ripple amplitude against the imposed one, with the diagonal.

    Both are measured as half the z-span with the flat configuration's span
    subtracted, so the sheet's own thickness is out of both. The diagonal is
    perfect retention. Points that fall away from it are configurations the
    relaxation flattened, and nothing may be fitted to those.
    """
    t = theme(theme)
    fig, (ax,) = figure(t, (5.4, 4.8))
    a_in = np.asarray(imposed, dtype=float)
    a_out = np.asarray(relaxed, dtype=float)
    hi = float(max(a_in.max(), a_out.max())) * 1.10 + 1e-12
    # Dashed because it is a threshold, not a grid line: the locus of perfect
    # retention, which is the thing the points are being judged against.
    ax.plot([0, hi], [0, hi], linestyle="--", linewidth=0.9, color=t.muted,
            alpha=0.7, zorder=2, label="imposed = relaxed")
    c = t.series[0]
    ax.plot(a_in, a_out, "o", color=c, markersize=7,
            markeredgecolor=t.surface, markeredgewidth=1.0, linestyle="none",
            zorder=3)
    live = a_in > 1e-6
    keep = np.where(live, a_out / np.where(live, a_in, 1.0), np.nan)
    low = bool(live.any() and np.nanmean(keep) < 0.5)
    if live.any():
        # Label the deepest ripple, which is the one the fit leans on most and
        # the first to flatten; the worst of the set goes in the subtitle.
        # Flattened points sit on the x axis, so the label goes above them.
        j = int(np.argmax(a_in))
        ax.annotate(f"{100 * keep[j]:.0f}% retained", xy=(a_in[j], a_out[j]),
                    xytext=(10, 10 if low else -4), textcoords="offset points",
                    fontsize=8, color=t.text, ha="left",
                    va="bottom" if low else "top")
    ax.set_xlim(0, hi)
    ax.set_ylim(0, hi)
    ax.set_aspect("equal")
    axis_labels(ax, t, "imposed amplitude   (nm)", "relaxed amplitude   (nm)")
    worst = float(np.nanmin(keep)) if live.any() else 1.0
    verdict = (f"worst {100 * worst:.0f}%: the ripples survived"
               if worst > 0.8 else
               f"worst {100 * worst:.0f}%: the ripples relaxed away, so the "
               f"ripple route is unusable here")
    titles(ax, t, f"{name}: did the imposed ripple survive?".strip(": "),
            verdict)
    # The diagonal and the points divide the square between them; the legend
    # goes in whichever corner they left empty.
    legend(ax, t, loc="upper left" if low else "lower right")
    return finish(fig)


def born_charges(pairs, *, reference=None, reference_label="Bader",
                 name: str = "", theme="light") -> Figure:
    """``Z*_parallel`` and ``Z*_perp`` per element, beside a reference charge.

    `pairs` is ``{element: (Z_parallel, Z_perp)}`` as
    :class:`flexo2d.BornCharges` reports it; `reference` an optional
    ``{element: charge}`` partition to compare against. The point of the
    figure is the gap between the second bar and the third: bending displaces
    atoms along the local normal, so it couples through ``Z*_perp`` alone, and
    a partitioned charge is nowhere near it.
    """
    t = theme(theme)
    fig, (ax,) = figure(t, (6.0, 4.0))
    els = list(pairs)
    sets = [(r"$Z^*_\parallel$ (in-plane)", [pairs[e][0] for e in els]),
            (r"$Z^*_\perp$ (normal; what bending uses)",
             [pairs[e][1] for e in els])]
    if reference:
        sets.append((f"{reference_label} charge",
                     [reference.get(e, float("nan")) for e in els]))
    xs = np.arange(len(els), dtype=float)
    n = len(sets)
    # 2px of surface between neighbouring bars rather than a drawn border.
    w = 0.78 / n
    for i, (label, vals) in enumerate(sets):
        off = (i - (n - 1) / 2) * w
        ax.bar(xs + off, vals, width=w * 0.94, color=t.series[i], label=label,
               linewidth=0.0, zorder=3)
        for x, v in zip(xs + off, vals):
            if np.isfinite(v):
                ax.annotate(f"{v:+.3f}", xy=(x, v),
                            xytext=(0, 3 if v >= 0 else -11),
                            textcoords="offset points", fontsize=7,
                            color=t.text, ha="center")
    ax.axhline(0.0, color=t.muted, linewidth=0.8, zorder=2)
    ax.set_xticks(xs)
    ax.set_xticklabels(els, fontsize=10, color=t.text)
    ax.grid(False, axis="x")
    ax.tick_params(axis="x", length=0)
    flat = np.array([v for _, vals in sets for v in vals], dtype=float)
    pad = 0.18 * float(np.nanmax(np.abs(flat)))
    ax.set_ylim(min(0.0, float(np.nanmin(flat))) - pad,
                max(0.0, float(np.nanmax(flat))) + pad)
    axis_labels(ax, t, "", "charge   (e)")
    ratio = ""
    if reference:
        f = [abs(reference[e] / pairs[e][1]) for e in els
             if e in reference and abs(pairs[e][1]) > 1e-9]
        if f:
            ratio = (f"a point charge overstates the bending coupling by "
                     f"{min(f):.1f}-{max(f):.1f}x" if len(set(np.round(f, 2))) > 1
                     else f"a point charge overstates the bending coupling by "
                          f"{f[0]:.1f}x")
    titles(ax, t, f"{name}: the Born tensor is strongly anisotropic".strip(),
            ratio or "bending couples through the normal component alone")
    legend(ax, t, loc="best")
    return finish(fig)


def coefficients(values, *, name: str = "", unit: str = "e",
                 theme="light") -> Figure:
    """Ranked ``f3131`` from every route and charge model, with the zero rule.

    `values` is ``{label: f3131}``, in whatever single unit `unit` names. One
    colour: the bar's direction already carries the sign, and colouring by
    sign as well would spend the only free channel on information the chart
    has already shown. The zero rule is what matters -- a set of bars that
    straddles it is a set of models that do not agree on the direction of the
    effect.
    """
    t = theme(theme)
    labels = list(values)
    vals = np.array([values[k] for k in labels], dtype=float)
    fig, (ax,) = figure(t, (6.8, 0.52 * len(labels) + 2.0))
    ys = np.arange(len(labels), dtype=float)[::-1]
    ax.barh(ys, vals, height=0.62, color=t.series[0], linewidth=0.0, zorder=3)
    span = float(np.abs(vals).max()) or 1.0
    for y, v in zip(ys, vals):
        ax.annotate(f"{v:+.4e}", xy=(v, y),
                    xytext=(6 if v >= 0 else -6, 0),
                    textcoords="offset points", fontsize=8, color=t.text,
                    va="center", ha="left" if v >= 0 else "right")
    ax.axvline(0.0, color=t.muted, linewidth=0.8, zorder=4)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=9, color=t.text)
    ax.set_xlim(min(0.0, vals.min()) - 0.32 * span,
                max(0.0, vals.max()) + 0.32 * span)
    ax.tick_params(axis="y", length=0)
    ax.grid(True, axis="x", color=t.grid, linewidth=0.6, linestyle="-")
    ax.grid(False, axis="y")
    ax.set_axisbelow(True)
    axis_labels(ax, t, f"$f_{{3131}}$   ({unit})", "")
    straddle = vals.min() < 0 < vals.max()
    titles(ax, t, f"{name}: $f_{{3131}}$ by route and charge model".strip(),
            "the models disagree on the sign, so the magnitude is not the "
            "open question" if straddle
            else "all routes agree on the sign")
    return finish(fig)


def shapes(*, ripple_in=None, ripple_out=None, tube=None, name: str = "",
           theme="light") -> Figure:
    """The geometries themselves: the deepest ripple, and a tube end-on.

    Both panels are at true aspect ratio, stacked rather than side by side so
    that neither is squashed to match the other's extent. The upper one
    settles an argument no table does -- the imposed profile and the relaxed
    one on the same axes. A sheet that flattened looks flat here.
    """
    t = theme(theme)
    want_rip = ripple_in is not None or ripple_out is not None
    want_tube = tube is not None
    if not (want_rip or want_tube):
        raise ValueError("nothing to draw: pass ripple_in/ripple_out or tube")
    rows = int(want_rip) + int(want_tube)
    heights = ([1.0] if want_rip else []) + ([2.0] if want_tube else [])
    tall = 1.0 + (1.8 if want_rip else 0.0) + (4.2 if want_tube else 0.0)
    fig, axes = plt.subplots(
        rows, 1, figsize=(6.0, tall),
        gridspec_kw=dict(height_ratios=heights, hspace=0.55))
    fig.patch.set_facecolor(t.surface)
    axes = np.atleast_1d(np.asarray(axes, dtype=object)).ravel()
    for ax in axes:
        style(ax, t)

    k = 0
    if want_rip:
        ax = axes[k]
        k += 1
        # Both as markers, the imposed one hollow, so that the relaxed one
        # shows through where they coincide -- which, when the ripple
        # survived, is everywhere. Nothing is joined up: a puckered sheet has
        # two sublayers at different heights, and a line through the atoms in
        # order of x saws between them and hides the ripple entirely.
        if ripple_in is not None:
            q = np.asarray(ripple_in.positions, dtype=float)
            ax.plot(q[:, 0], q[:, 2] - q[:, 2].mean(), MARKERS[0],
                    markerfacecolor="none", markeredgecolor=t.series[0],
                    markersize=6.5, markeredgewidth=1.2, linestyle="none",
                    label="as imposed", zorder=2)
        if ripple_out is not None:
            q = np.asarray(ripple_out.positions, dtype=float)
            ax.plot(q[:, 0], q[:, 2] - q[:, 2].mean(), MARKERS[1],
                    color=t.series[1], markersize=4.0, linestyle="none",
                    markeredgecolor=t.surface, markeredgewidth=0.5,
                    label="after relaxation", zorder=3)
        ax.set_aspect("equal")
        ax.margins(y=0.6)
        axis_labels(ax, t, "x   (nm)", "z   (nm)")
        titles(ax, t, f"{name}: deepest ripple".strip(": "),
                "true aspect ratio: a sheet that flattened looks flat")
        # Beside the panel: a flattened ripple leaves no empty band inside it.
        legend(ax, t, loc="center left", bbox_to_anchor=(1.01, 0.5))
    if want_tube:
        ax = axes[k]
        p = np.asarray(tube.positions, dtype=float)
        c = p[:, :2].mean(axis=0)
        for i, el in enumerate(dict.fromkeys(tube.species)):
            sel = np.array([s == el for s in tube.species])
            ax.plot(p[sel, 0] - c[0], p[sel, 1] - c[1],
                    MARKERS[i % len(MARKERS)],
                    color=t.series[i % len(t.series)], markersize=4.5,
                    linestyle="none", markeredgecolor=t.surface,
                    markeredgewidth=0.6, label=el, zorder=3)
        ax.set_aspect("equal")
        ax.grid(False)
        axis_labels(ax, t, "x   (nm)", "y   (nm)")
        titles(ax, t, f"{name}: tightest tube, end-on".strip(": "),
                "the wall has a thickness, which is why R must be defined "
                "once and kept")
        # Inside the ring: the one place on this panel with nothing in it.
        # One species needs no legend -- the title and the axes say it all.
        if len(set(tube.species)) > 1:
            legend(ax, t, loc="center")
    return finish(fig)


def density_profile(profiles, log_profiles=None, *, shells=None, labels=None,
                    name: str = "", window: float = 0.3,
                    theme="light") -> Figure:
    """Where the electrons sit relative to the nuclei, tube by tube.

    `profiles` is a list of :attr:`~flexo2d.RadialMoment.profile`,
    `log_profiles` the matching list of
    :attr:`~flexo2d.RadialMoment.log_profile`, and `shells` the reference
    radius of each -- pass :attr:`~flexo2d.RadialMoment.r0_log`, the radius
    the log moment is taken about. Without `log_profiles` only the upper
    panel is drawn: the lower one cannot be rebuilt from electron counts,
    because the log of a bin centre is not the bin's mean log and the error
    is larger than the signal.

    Upper panel: the radial distribution of the valence electrons about that
    radius, each normalized to unit integral so that tubes with different
    numbers of atoms can be compared at all. This is the shape of the wall --
    two humps for a puckered or three-layer sheet, one for a flat one.

    Lower panel: the running **log** moment per electron,
    ``-sum w ln(r / r0) / N_e``, accumulated outwards from the reference
    radius. Its end value is ``Lambda_log / N_e``, and ``Lambda_log / 2 pi L``
    is the polarization -- so the curve ends on the number the table printed.
    Where it climbs is where the potential step comes from.

    The log weight is the point. The first radial moment would use ``r - r0``
    here, and a neutral spherical cloud sitting symmetrically about ``r0``
    contributes to *that* at first order in the curvature, because
    ``r = R0 + s_r + s_t**2 / 2 R0`` -- which is why the first moment is
    mostly geometry. With ``ln`` the two second-order terms cancel and a
    symmetric cloud contributes nothing, so what is left on this curve is
    response.

    Radius is an *ordered* variable, so the curves take a one-hue ordinal
    ramp and a legend, rather than categorical hues.
    """
    t = theme(theme)
    fig, (top, bot) = plt.subplots(
        2, 1, figsize=(6.6, 6.4), sharex=False,
        gridspec_kw=dict(height_ratios=[1.3, 1.0], hspace=0.42))
    fig.patch.set_facecolor(t.surface)
    style(top, t)
    style(bot, t)

    n = len(profiles)
    far, ends = 0.0, []
    for i, (r, w) in enumerate(profiles):
        r = np.asarray(r, dtype=float)
        w = np.asarray(w, dtype=float)
        total = float(w.sum()) or 1.0
        r0 = float(shells[i]) if shells is not None else 0.0
        x = r - r0
        colour = t.ramp[int(round(i * (len(t.ramp) - 1) / max(n - 1, 1)))]
        label = labels[i] if labels is not None else str(i)
        keep = np.abs(x) <= window
        top.plot(x[keep], w[keep] / total, color=colour, linewidth=1.4,
                 label=label, zorder=3)

        if log_profiles is None:
            continue
        # Accumulate the log moment outwards from r0, adding the bin at
        # r0 + u together with the one at r0 - u before taking the running
        # sum. The two are individually large and nearly cancel, and it is
        # the residual that is the signal; accumulating them separately, in
        # order of |r - r0|, leaves the cancellation to neighbouring points
        # and the curve is all sawtooth. Binning by distance from r0 on the
        # profile's own grid pairs them exactly, with no interpolation.
        lr, lw = log_profiles[i]
        lr = np.asarray(lr, dtype=float)
        lw = np.asarray(lw, dtype=float)
        lstep = (lr[1] - lr[0]) if len(lr) > 1 else 1.0
        j = np.rint(np.abs(lr - r0) / lstep).astype(int)
        acc = np.bincount(j, weights=-lw / total)
        uu = np.arange(len(acc)) * lstep
        run = np.cumsum(acc)
        bot.plot(uu, run, color=colour, linewidth=1.4, zorder=3)
        far = max(far, float(uu[-1]))
        ends.append(abs(float(run[-1])))

    for ax in (top, bot):
        ax.axvline(0.0, color=t.muted, linewidth=0.8, zorder=2)
    bot.axhline(0.0, color=t.grid, linewidth=0.8, zorder=2)
    # Show the plateau, not the whole vacuum: everything happens within a
    # bond length of the wall, and the flat part after it is the statement
    # that the moment has converged.
    if far:
        bot.set_xlim(0.0, min(far, 4.0 * window))
    if ends and max(ends) > 0:
        # Scale to the plateau, which is the number the panel is about. The
        # first tenth of a nanometre swings an order of magnitude wider as
        # the inner and outer halves of the wall come in one bin at a time;
        # that excursion is bookkeeping, not signal, and it runs off-scale.
        bot.set_ylim(-4.0 * max(ends), 4.0 * max(ends))
    top.annotate("reference radius", xy=(0, 0),
                 xycoords=("data", "axes fraction"),
                 xytext=(5, 4), textcoords="offset points", fontsize=8,
                 color=t.muted, ha="left", va="bottom")
    axis_labels(top, t, r"$r - r_0$   (nm)",
                 "share of the valence\nelectrons per bin")
    axis_labels(bot, t, r"$u = |r - r_0|$   (nm)",
                 r"running $\Lambda_{\log} / N_e$" + "\n(dimensionless)")
    titles(top, t,
            f"{name}: the electron shell against the nuclear one".strip(": "),
            "normalized to unit integral, so tubes of different size can be "
            "compared")
    titles(bot, t, "",
            "the log moment accumulated outwards: where it ends is the "
            "polarization,\nand the log weight is what keeps a neutral "
            "spherical cloud out of it\n(scaled to the plateau; the first "
            "0.1 nm swings off-scale as the wall comes in)")
    # Six entries would cover the curves; outside the axes they cover nothing.
    legend(top, t, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    return finish(fig)


def save(fig: Figure, path: str, *, dpi: int = 200, close: bool = True) -> str:
    """Write `fig` to `path`, keeping the theme's surface as the background."""
    fig.savefig(path, dpi=dpi, bbox_inches="tight",
                facecolor=fig.patch.get_facecolor())
    if close:
        plt.close(fig)
    return path
