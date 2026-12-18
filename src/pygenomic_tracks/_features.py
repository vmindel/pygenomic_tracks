"""Shared machinery for feature tracks (intervals, genes, links): packing, labels, colours, strand."""
from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize, is_color_like

from . import geometry as G
from ._coords import Region

LABEL_PITCH = 1.8  # row pitch (in box-height units) when labels are drawn under features
PLAIN_PITCH = 1.0


def bp_per_px(ax, region: Region) -> float:
    return region.length / max(1.0, ax.get_window_extent().width)


def text_width_bp(ax, region: Region, labels: Sequence[str], fontsize: float) -> np.ndarray:
    return G.text_width_bp(labels, fontsize, bp_per_px(ax, region), ax.figure.dpi)


widen = G.widen


def assign_rows(ax, region, starts, ends, labels, fontsize, pack, gap_px=4.0):
    """Row index per feature, accounting for label width when labels are drawn."""
    return G.feature_rows(
        starts, ends, bp_per_px(ax, region), labels=labels, fontsize=fontsize,
        dpi=ax.figure.dpi, pack=pack, gap_px=gap_px,
    )


def set_row_limits(ax, n_rows: int, pitch: float, height: float, labelled: bool) -> None:
    bottom = (max(n_rows, 1) - 1) * pitch + height / 2 + (pitch - height if labelled else 0.2)
    ax.set_ylim(bottom, -height / 2 - 0.2)


def draw_labels(ax, xs, ys, labels, height, fontsize, color="0.15") -> None:
    if not is_color_like(color) and isinstance(color, (list, tuple)):
        colors = color
    else:
        colors = [color] * len(labels)
    for x, y, t, c in zip(xs, ys, labels, colors):
        if not t:
            continue
        ax.text(x, y + height / 2 + 0.08, t, ha="center", va="top", fontsize=fontsize,
                color=c, clip_on=True)


def resolve_colors(
    values: Optional[pd.Series],
    n: int,
    color,
    palette,
    vmin: Optional[float],
    vmax: Optional[float],
) -> Tuple[list, Dict[str, object]]:
    """Per-feature colours plus a {category: colour} map for a legend (empty if continuous).

    - ``values`` None: every feature gets ``color``.
    - numeric ``values``: mapped through a colormap (``palette`` name, default viridis);
      non-finite values fall back to ``color``.
    - otherwise categorical: ``palette`` may be a dict, a list of colours or a colormap name;
      missing values (NaN/NA) fall back to ``color`` and are omitted from the legend.
    """
    if values is None:
        return [color] * n, {}

    if pd.api.types.is_numeric_dtype(values) and not pd.api.types.is_bool_dtype(values):
        v = values.to_numpy(dtype=float)
        finite = v[np.isfinite(v)]
        lo = float(finite.min()) if vmin is None and len(finite) else (0.0 if vmin is None else vmin)
        hi = float(finite.max()) if vmax is None and len(finite) else (1.0 if vmax is None else vmax)
        norm = Normalize(vmin=lo, vmax=hi)
        cmap = plt.get_cmap(palette or "viridis")
        return [cmap(norm(x)) if np.isfinite(x) else color for x in v], {}

    is_na = pd.isna(values).to_numpy()
    if isinstance(values.dtype, pd.CategoricalDtype):
        raw_cats = list(values.cat.categories)
        cats = [str(c) for c in raw_cats]
    else:
        non_na = values.loc[~is_na]
        raw_cats = sorted(non_na.astype(str).unique())
        cats = raw_cats
    keys = ["" if na else str(val) for val, na in zip(values, is_na)]

    if isinstance(palette, dict):
        mapping = {
            c: palette.get(c, palette.get(rc, color))
            for c, rc in zip(cats, raw_cats)
        }
    elif isinstance(palette, (list, tuple)):
        if not palette:
            raise ValueError("palette cannot be empty")
        mapping = {c: palette[i % len(palette)] for i, c in enumerate(cats)}
    else:
        cmap = plt.get_cmap(palette or ("tab10" if len(cats) <= 10 else "tab20"))
        if cmap.N <= 20:
            mapping = {c: cmap(i % cmap.N) for i, c in enumerate(cats)}
        else:
            xs = np.linspace(0.05, 0.95, len(cats)) if len(cats) > 1 else [0.5]
            mapping = {c: cmap(float(x)) for c, x in zip(cats, xs)}
    return [color if na else mapping.get(k, color) for k, na in zip(keys, is_na)], mapping


def draw_chevrons(ax, region, starts, ends, ys, strands, color, spacing_px=40.0, size=3.5,
                  min_px=6.0, zorder=3) -> None:
    """Strand arrowheads along each feature; features narrower than ``min_px`` get none."""
    step = spacing_px * bp_per_px(ax, region)
    min_len = min_px * bp_per_px(ax, region)
    pts = {"+": ([], []), "-": ([], [])}
    for s, e, y, st in zip(starts, ends, ys, strands):
        if st not in pts or (e - s) < min_len:
            continue
        n = max(1, int((e - s) // step))
        xs = s + (np.arange(n) + 0.5) * (e - s) / n
        pts[st][0].extend(xs)
        pts[st][1].extend([y] * n)
    for st, marker in (("+", ">"), ("-", "<")):
        xs, ys_ = pts[st]
        if xs:
            ax.scatter(xs, ys_, marker=marker, s=size ** 2, c=[color], linewidths=0,
                       zorder=zorder, clip_on=True)
