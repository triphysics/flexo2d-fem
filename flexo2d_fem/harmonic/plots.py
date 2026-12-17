"""Figures for a :class:`~flexo2d_fem.harmonic.FlexoResult`.

These four panels draw the output of the harmonic ripple-fitting pipeline,
which is superseded -- see :mod:`flexo2d_fem.harmonic`. They live here rather than
in :mod:`~flexo2d_fem.harmonic.plots` so that the main plotting module has no dependency
on the attic, and they keep their ``ax=`` argument so they can be dropped
into a larger figure.
"""

from __future__ import annotations

import numpy as np
from matplotlib.figure import Figure
import matplotlib.pyplot as plt

from ..core.plotting import (axis_labels, figure, finish, label, legend,
                             slot, style, theme, titles, LIGHT, DARK,
                             MARKERS, Theme, save)

__all__ = ["plot_profiles", "plot_coefficient", "plot_fit_quality",
           "summary_figure"]


# ----------------------------------------------------------------------------
# The per-result panels. These predate the rest of the module (they were
# ``flexo2d_fem.core.plotting``) and keep their ``ax=`` argument, so they can be
# dropped into a larger figure; what changed is that they now draw in the
# same palette as everything else.
# ----------------------------------------------------------------------------

def plot_profiles(result, ansatz_key: str, configs=None, ax=None,
                  theme="light"):
    """Data points and fitted curve for one ansatz, over several configurations.

    Parameters
    ----------
    result
        A :class:`~flexo2d_fem.harmonic.FlexoResult`.
    ansatz_key
        ``"Uz"``, ``"Ux"``, ``"Pz"`` or ``"Px"``.
    configs
        Which configurations to draw; default is all with a finished fit.
    """
    from .modes import K

    t = theme(theme)
    ax = ax if ax is not None else figure(t, (4.4, 4.0))[1][0]
    style(ax, t, grid="both")
    if configs is None:
        configs = [i for i, f in enumerate(result.fits) if ansatz_key in f]
    n = max(len(result.fits) - 1, 1)
    for i in configs:
        fit = result.fits[i].get(ansatz_key)
        if fit is None:
            continue
        # Amplitude is ordered, so the configurations take the one-hue ordinal
        # ramp rather than categorical hues.
        c = t.ramp[int(round(i * (len(t.ramp) - 1) / n))]
        ax.plot(fit.x, fit.y, "o", ms=4, color=c, alpha=0.9,
                markeredgecolor=t.surface, markeredgewidth=0.6)
        xs = np.linspace(fit.x.min(), fit.x.max(), 400)
        ansatz = (result.mode.displacement.get(ansatz_key)
                  or result.mode.polarization[ansatz_key])
        ax.plot(xs, ansatz.evaluate(xs, fit.values,
                                    {K: float(result.fields.wavevectors[i])}),
                "-", lw=1.2, color=c,
                label=f"cfg {i}" if len(configs) <= 6 else None)
    unit = "nm" if ansatz_key.startswith("U") else "e.nm"
    axis_labels(ax, t, "x   (nm)", f"{ansatz_key}   ({unit})")
    titles(ax, t, f"{ansatz_key}: data and fit")
    if len(configs) <= 6:
        legend(ax, t)
    return ax


def plot_coefficient(result, name: str, ax=None, theme="light"):
    """One coefficient against amplitude, with the extrapolation overlaid."""
    t = theme(theme)
    ax = ax if ax is not None else figure(t, (4.4, 4.0))[1][0]
    style(ax, t, grid="both")
    ex = result.extrapolations[name]
    vals = result.coefficients[name]
    amps = result.fields.amplitudes

    used = ex.used
    ax.plot(amps[used], vals[used], "o", ms=6, color=t.series[0],
            markeredgecolor=t.surface, markeredgewidth=1.0, linestyle="none",
            label="used in fit")
    dropped = (~used) & np.isfinite(vals)
    if dropped.any():
        # Not a series: a mark meaning "excluded", so it stays achromatic.
        ax.plot(amps[dropped], vals[dropped], "x", ms=7, color=t.muted,
                linestyle="none", label="not resolvable")
    if np.isfinite(ex.value):
        xs = np.linspace(0.0, amps.max(), 200)
        ax.plot(xs, ex.evaluate(xs), "-", lw=1.3, color=t.series[0],
                alpha=0.55, label=f"deg-{ex.degree} extrapolation")
        ax.plot([0.0], [ex.value], "*", ms=14, color=t.series[1],
                markeredgecolor=t.surface, markeredgewidth=1.0,
                linestyle="none", label=f"limit = {ex.value:+.4g}")
    unit = "e.nm$^2$" if name.startswith("f") else "e.nm"
    axis_labels(ax, t, "deformation amplitude",
                 f"{name}   ({unit} per cluster)")
    titles(ax, t, name)
    legend(ax, t)
    return ax


def plot_fit_quality(result, ax=None, theme="light"):
    """R^2 of every ansatz against amplitude -- the first thing to check."""
    t = theme(theme)
    ax = ax if ax is not None else figure(t, (4.8, 3.6))[1][0]
    style(ax, t, grid="both")
    amps = result.fields.amplitudes
    quality = result.fit_quality()
    for i, (key, r2) in enumerate(quality.items()):
        ax.plot(amps, r2, MARKERS[i % len(MARKERS)] + "-", ms=4,
                color=t.series[i % len(t.series)],
                markeredgecolor=t.surface, markeredgewidth=0.6, label=key)
    # A threshold, which is what a dashed rule is for.
    ax.axhline(0.99, ls="--", lw=1, color=t.muted, alpha=0.8)
    axis_labels(ax, t, "deformation amplitude", "$R^2$")
    ax.set_ylim(min(0.9, float(np.nanmin([r.min() for r in quality.values()]))),
                1.001)
    titles(ax, t, "fit quality", "dashed rule is $R^2 = 0.99$")
    legend(ax, t)
    return ax


def summary_figure(result, path: str | None = None, theme="light"):
    """A one-page overview: profiles, fit quality and every coefficient."""
    t = theme(theme)
    keys = list(result.fits[-1]) if result.fits else []
    names = list(result.coefficients)
    n_cols = max(len(keys), len(names), 1)
    fig = plt.figure(figsize=(3.8 * n_cols, 10.0))
    fig.patch.set_facecolor(t.surface)
    # Fit quality is one panel, so it spans the row rather than leaving three
    # empty cells beside it.
    gs = fig.add_gridspec(3, n_cols, height_ratios=[1.0, 0.7, 1.0])
    for j, key in enumerate(keys):
        plot_profiles(result, key, ax=fig.add_subplot(gs[0, j]), theme=theme)
    plot_fit_quality(result, ax=fig.add_subplot(gs[1, :]), theme=theme)
    for j, name in enumerate(names):
        plot_coefficient(result, name, ax=fig.add_subplot(gs[2, j]),
                         theme=theme)
    fig.suptitle(result.series_name or "flexo2d_fem", fontsize=13,
                 color=t.text)
    finish(fig)
    if path:
        fig.savefig(path, dpi=150, bbox_inches="tight",
                    facecolor=fig.patch.get_facecolor())
    return fig


