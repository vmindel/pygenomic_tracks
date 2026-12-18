"""Quantitative signal tracks (coverage, ChEC/ChIP-seq, bigwig-derived)."""
from __future__ import annotations

from typing import Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from matplotlib.patches import StepPatch
from matplotlib.ticker import MaxNLocator

from ._coords import DEFAULT_COLS, RegionLike, as_region
from .geometry import AGGREGATIONS as _AGGS
from .geometry import (
    bin_signal as _bin_signal,  # noqa: F401  (kept for callers of the old name)
)
from .geometry import signal_steps, to_stairs
from .geometry import to_stairs as _to_stairs  # noqa: F401
from .layout import finish_track, hide_y

_RANGE_BBOX = {"facecolor": "white", "alpha": 0.75, "edgecolor": "none", "pad": 1.0}


def signal(
    df: pd.DataFrame,
    ax,
    region: RegionLike,
    value: str = "signal",
    cols: Sequence[str] = DEFAULT_COLS,
    n_bins: Union[int, str, None] = "auto",
    agg: str = "max",
    color: str = "C0",
    neg_color=None,
    fill: bool = True,
    alpha: float = 1.0,
    linewidth: float = 0.8,
    baseline: bool = True,
    flip: bool = False,
    ylim: Union[float, Tuple[float, float], None] = None,
    range_label: bool = True,
    name: Optional[str] = None,
    label: Optional[str] = None,
):
    """Draw a quantitative signal track.

    Each row is drawn as a step over its real extent, so variable-width bins
    are correct and gaps between rows, or NaN values, stay empty instead of
    being interpolated across.

    Parameters
    ----------
    df : pandas.DataFrame
        Intervals with ``chrom``, ``start``, ``end`` and a numeric ``value``
        column, e.g. ``pymisha.gextract`` output. Rows outside ``region`` are
        ignored.
    ax : matplotlib.axes.Axes
        Axes to draw on.
    region : Region, str or tuple
        ``"chr2:1,200,000-1,350,000"``, ``("chr2", 1200000, 1350000)`` or a
        :class:`Region`. 0-based, half-open.
    value : str
        Column holding the signal.
    cols : tuple of str
        Names of the chrom, start and end columns.
    n_bins : "auto", int or None
        ``"auto"`` aggregates to about one bin per pixel of ``ax`` when there
        are more rows than pixels, or when rows overlap. An int sets the
        maximum bin count (aggregating only when rows exceed it or overlap).
        ``None`` draws every row as is and raises on overlapping rows.
    agg : {"max", "min", "mean"}
        Aggregation used when binning. ``"max"`` keeps narrow peaks visible;
        ``"mean"`` is weighted by overlap length.
    color, alpha : matplotlib colour and float
        Fill (or line) colour and opacity.
    neg_color : matplotlib colour, optional
        Separate colour for negative values (e.g. log2 ratios or signed
        differences). Defaults to ``color``.
    fill : bool
        Filled area (default) or outline only.
    linewidth : float
        Line width when ``fill=False``.
    baseline : bool
        Draw a thin line at zero when the y-range spans zero.
    flip : bool
        Invert the y-axis so positive values hang downward (useful for
        mirrored minus-strand tracks).
    ylim : float or (float, float), optional
        A single ``ymax`` (or ``ymin`` if negative) or ``(ymin, ymax)``. Pass
        the same value to several tracks to put them on one scale. By default
        the range is ``[min(0, data), max(0, data)]`` over every signal
        already drawn on ``ax``, so overlays share one scale and are not
        clipped.
    range_label : bool
        Hide the y-axis and print an IGV-style ``[min - max]`` label instead.
    name : str, optional
        Legend entry for this series; adds a legend to ``ax``. Useful when
        overlaying several signals on one axes.
    label : str, optional
        Track label printed to the left of the axes.

    Returns
    -------
    matplotlib.axes.Axes
        ``ax``, for chaining.

    Raises
    ------
    ValueError
        If ``agg`` or ``n_bins`` is invalid, or rows overlap with
        ``n_bins=None``.
    KeyError
        If a required column is missing.
    """
    if agg not in _AGGS:
        raise ValueError(f"agg must be one of {_AGGS}, got {agg!r}")
    region = as_region(region)
    if n_bins == "auto":
        n_bins = max(1, int(ax.get_window_extent().width))
    elif n_bins is not None and (
        isinstance(n_bins, bool) or not isinstance(n_bins, (int, np.integer)) or n_bins < 1
    ):
        raise ValueError(f"n_bins must be 'auto', None or a positive int, got {n_bins!r}")

    steps = signal_steps(df, region, value=value, cols=cols, n_bins=n_bins, agg=agg)
    edges, heights = to_stairs(
        steps["start"].to_numpy(float), steps["end"].to_numpy(float),
        steps["value"].to_numpy(float),
    )

    stair_base = 0 if fill else None
    lw = 0 if fill else linewidth
    if len(heights) and np.isfinite(heights).any():
        if neg_color is None:
            ax.stairs(
                heights, edges, baseline=stair_base, fill=fill, color=color, alpha=alpha,
                linewidth=lw, label=name,
            )
        else:
            pos_h = np.where(heights >= 0, heights, np.nan)
            neg_h = np.where(heights < 0, heights, np.nan)
            has_pos = bool(np.isfinite(pos_h).any())
            has_neg = bool(np.isfinite(neg_h).any())
            if has_pos:
                ax.stairs(
                    pos_h, edges, baseline=stair_base, fill=fill, color=color, alpha=alpha,
                    linewidth=lw, label=name,
                )
            if has_neg:
                ax.stairs(
                    neg_h, edges, baseline=stair_base, fill=fill, color=neg_color, alpha=alpha,
                    linewidth=lw, label=None if has_pos else name,
                )

    if ylim is not None:
        if np.isscalar(ylim):
            y = float(ylim)
            lo, hi = (y, 0.0) if y < 0 else (0.0, y)
        else:
            lo, hi = float(ylim[0]), float(ylim[1])
    else:
        series = [p.get_data().values for p in ax.patches if isinstance(p, StepPatch)]
        if series:
            drawn = np.concatenate(series)
            fin = drawn[np.isfinite(drawn)]
            if len(fin):
                lo, hi = min(0.0, float(fin.min())), max(0.0, float(fin.max()))
            else:
                lo, hi = 0.0, 1.0
        else:
            lo, hi = 0.0, 1.0
    if hi == lo:
        hi = lo + 1.0
    ax.set_ylim((hi, lo) if flip else (lo, hi))

    if baseline and lo < 0 < hi:
        if not any(line.get_gid() == "pygt-baseline" for line in ax.lines):
            ax.axhline(0, color="0.6", linewidth=0.5, zorder=0, gid="pygt-baseline")

    ax._pygt_track = "signal"
    finish_track(ax, region, label)
    existing_range = [t for t in ax.texts if t.get_gid() == "pygt-range"]
    if range_label:
        hide_y(ax)
        text = f"[{lo:.3g} - {hi:.3g}]"
        ry, va = (0.02, "bottom") if flip else (0.98, "top")
        if existing_range:
            existing_range[0].set_text(text)
            existing_range[0].set_position((0.005, ry))
            existing_range[0].set_va(va)
        else:
            ax.text(0.005, ry, text, transform=ax.transAxes, ha="left", va=va,
                    fontsize=7, gid="pygt-range", bbox=_RANGE_BBOX)
    else:
        for t in existing_range:
            t.remove()
        ax.spines["left"].set_visible(True)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=2))

    if name is not None and ax.get_legend_handles_labels()[0]:
        ax.legend(loc="upper right", frameon=False, fontsize=7)
    return ax
