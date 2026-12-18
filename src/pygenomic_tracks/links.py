"""Paired-interval arch tracks: enhancer-promoter links, loops, 2D contacts."""
from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.patches import Patch, PathPatch
from matplotlib.path import Path

from . import _features as F
from ._coords import RegionLike, as_region, check_columns
from .geometry import link_arcs
from .layout import finish_track, hide_y


def links(
    df: pd.DataFrame,
    ax,
    region: RegionLike,
    cols1: Sequence[str] = ("chrom1", "start1", "end1"),
    cols2: Sequence[str] = ("chrom2", "start2", "end2"),
    mode: str = "any",
    color="0.35",
    color_by: Optional[str] = None,
    palette=None,
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
    height_by: Optional[str] = None,
    linewidth: float = 1.0,
    alpha: float = 0.7,
    flip: bool = False,
    legend: bool = False,
    fontsize: float = 7,
    label: Optional[str] = None,
):
    """Draw arches linking pairs of genomic intervals (loops, E-P links, BEDPE).

    Each row is drawn as a smooth quadratic Bezier arch connecting the
    midpoints of its two anchors. Only intra-chromosomal links on
    ``region.chrom`` are shown.

    Parameters
    ----------
    df : pandas.DataFrame
        BEDPE-like table (e.g. ``pymisha`` 2D intervals) with ``cols1`` and
        ``cols2`` coordinate columns.
    ax : matplotlib.axes.Axes
        Axes to draw on.
    region : Region, str or tuple
        The window to draw, 0-based half-open.
    cols1, cols2 : tuple of str
        Column names of the first and second anchor.
    mode : {"any", "both"}
        ``"any"`` keeps links where at least one anchor overlaps ``region``;
        ``"both"`` requires both anchors to overlap ``region``.
    color : matplotlib colour
        Arch colour when ``color_by`` is not set, and fallback colour for
        missing categories or non-finite numeric values.
    color_by : str, optional
        Column to colour arches by (numeric -> colormap, else categorical).
    palette : str, list or dict, optional
        Colormap name, list of colours, or ``{category: colour}`` dict.
    vmin, vmax : float, optional
        Colormap limits for numeric ``color_by``.
    height_by : str, optional
        Numeric column setting arch height. By default arch height is
        proportional to anchor distance (``span``).
    linewidth : float
        Arch stroke width.
    alpha : float
        Arch opacity.
    flip : bool
        Draw arches hanging downward from the top of the track instead of
        curving upward from the bottom.
    legend : bool
        Add a legend of categories (categorical ``color_by`` only).
    fontsize : float
        Legend text size.
    label : str, optional
        Track label printed to the left of the axes.

    Returns
    -------
    matplotlib.axes.Axes
        ``ax``, for chaining.
    """
    region = as_region(region)
    check_columns(df, [c for c in (color_by, height_by) if c is not None])
    sub = link_arcs(df, region, cols1=cols1, cols2=cols2, mode=mode)
    n = len(sub)

    colors, mapping = F.resolve_colors(
        sub[color_by] if color_by is not None else None, n, color, palette, vmin, vmax
    )

    h_max = 1.0
    if n:
        x1 = sub["x1"].to_numpy(dtype=float)
        x2 = sub["x2"].to_numpy(dtype=float)
        if height_by is not None:
            raw_h = sub[height_by].to_numpy(dtype=float)
            heights = np.where(np.isfinite(raw_h), np.abs(raw_h), 0.0)
        else:
            heights = sub["span"].to_numpy(dtype=float)
        h_max = float(heights.max()) if heights.max() > 0 else 1.0

        # Quadratic Bezier with control point at y = 2*h peaks at y = h at midpoint.
        codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3]
        patches = [
            PathPatch(Path([(a, 0.0), ((a + b) / 2, 2.0 * h), (b, 0.0)], codes))
            for a, b, h in zip(x1, x2, heights)
        ]
        ax.add_collection(PatchCollection(
            patches, facecolors="none", edgecolors=colors,
            linewidths=linewidth, alpha=alpha, zorder=2,
        ))

    top = h_max * 1.08
    ax.set_ylim((top, 0.0) if flip else (0.0, top))
    finish_track(ax, region, label)
    hide_y(ax)
    if legend and mapping:
        ax.legend(handles=[Patch(color=c, label=k) for k, c in mapping.items()],
                  loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False,
                  fontsize=fontsize)
    return ax
