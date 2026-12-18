"""Figure layout and genomic axis formatting."""
from __future__ import annotations

from typing import List, Optional, Sequence, Tuple, Union

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import is_color_like
from matplotlib.patches import ConnectionPatch, Polygon, Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator

from ._coords import DEFAULT_COLS, Region, RegionLike, as_region, chrom_mask
from .geometry import genomic_unit

_unit = genomic_unit


def _fmt_coord(val: float, scale: float, signed: bool = False) -> str:
    s = f"{val / scale:,.3f}".rstrip("0").rstrip(".")
    if s == "-0":
        s = "0"
    if signed and val > 0 and s != "0":
        return "+" + s
    return s


def format_genomic_axis(
    ax,
    region: RegionLike,
    xlabel: bool = True,
    origin: Optional[int] = None,
) -> None:
    """Set the x-limits to ``region`` and label ticks in bp, kb or Mb.

    Track functions call this themselves; use it directly for axes you draw
    on with plain matplotlib, or to switch to relative coordinates with
    ``origin=``.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    region : Region, str or tuple
    xlabel : bool
        Also set the axis label, e.g. ``"chr2 (kb)"``.
    origin : int, optional
        If given, label ticks as signed distances from ``origin`` (e.g. a
        TSS coordinate: ``-5``, ``0``, ``+5``).
    """
    region = as_region(region)
    ax._pygt_region = region
    unit, scale = _unit(region.length)
    ax.set_xlim(region.start, region.end)
    if origin is None:
        if unit == "bp":
            nbins = 3 if region.end >= 10_000_000 else 5
            ax.xaxis.set_major_locator(MaxNLocator(nbins=nbins, integer=True))
        else:
            ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: _fmt_coord(x, scale)))
        if xlabel:
            ax.set_xlabel(f"{region.chrom} ({unit})")
    else:
        origin = int(origin)
        rel_ticks = MaxNLocator(nbins=5, integer=(unit == "bp")).tick_values(
            region.start - origin, region.end - origin
        )
        abs_ticks = [t + origin for t in rel_ticks if region.start <= t + origin <= region.end]
        ax.xaxis.set_major_locator(FixedLocator(abs_ticks))
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda x, _: _fmt_coord(x - origin, scale, signed=True))
        )
        if xlabel:
            ax.set_xlabel(f"{region.chrom} relative to {origin:,} ({unit})")


def _nice_bar_length(window: int) -> int:
    target = max(1.0, window * 0.2)
    exp = int(np.floor(np.log10(target)))
    best = 1
    for e in (exp - 1, exp, exp + 1):
        base = 10 ** max(0, e)
        for mult in (1, 2, 5):
            cand = mult * base
            if cand <= window * 0.3:
                best = cand
    return max(1, int(best))


def _format_length(length: int) -> str:
    if length >= 1_000_000:
        return f"{length / 1e6:g} Mb"
    if length >= 1_000:
        return f"{length / 1e3:g} kb"
    return f"{length:g} bp"


def scalebar(
    ax,
    region: RegionLike,
    length: Optional[int] = None,
    loc: str = "upper right",
    pad: float = 0.04,
    color: str = "0.15",
    fontsize: float = 7,
    hide_axis: bool = False,
):
    """Draw a genomic scale bar on ``ax``.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    region : Region, str or tuple
    length : int, optional
        Bar length in bp. Chosen automatically (~20% of the window, rounded
        to 1, 2 or 5 × 10^k) when omitted.
    loc : {"upper right", "upper left", "lower right", "lower left"}
        Corner of the axes.
    pad : float
        Horizontal inset from the axes edge, as a fraction of window length.
    color : matplotlib colour
    fontsize : float
    hide_axis : bool
        If ``True``, also hide the bottom spine, x-ticks and x-label on ``ax``
        (common for publication figures).

    Returns
    -------
    matplotlib.axes.Axes
        ``ax``, for chaining.
    """
    valid_locs = ("upper right", "upper left", "lower right", "lower left")
    if loc not in valid_locs:
        raise ValueError(f"loc must be one of {valid_locs}, got {loc!r}")
    region = as_region(region)
    bar_len = _nice_bar_length(region.length) if length is None else int(length)
    if bar_len <= 0:
        raise ValueError(f"length must be > 0, got {bar_len}")

    x_pad = pad * region.length
    if "right" in loc:
        x1 = region.end - x_pad
        x0 = x1 - bar_len
    else:
        x0 = region.start + x_pad
        x1 = x0 + bar_len
    if "upper" in loc:
        y_bar, y_txt, va = 0.90, 0.83, "top"
    else:
        y_bar, y_txt, va = 0.10, 0.17, "bottom"

    trans = ax.get_xaxis_transform()
    ax.plot(
        [x0, x1], [y_bar, y_bar], color=color, linewidth=1.5,
        solid_capstyle="butt", transform=trans, clip_on=False, gid="pygt-scalebar",
    )
    ax.text(
        (x0 + x1) / 2, y_txt, _format_length(bar_len), transform=trans,
        ha="center", va=va, fontsize=fontsize, color=color, gid="pygt-scalebar-label",
    )
    if hide_axis:
        for sib in ax.get_shared_x_axes().get_siblings(ax):
            sib.spines["bottom"].set_visible(False)
            sib.set_xlabel("")
        ax.set_xticks([])
    return ax


def _is_shared_x(ax) -> bool:
    return len(ax.get_shared_x_axes().get_siblings(ax)) > 1


def finish_track(ax, region: Region, label: Optional[str]) -> None:
    """Common end-of-track styling: x-axis, spines, track label."""
    # Shared axes get their x-label from figure()/zoom_figure(); a standalone ax labels itself.
    format_genomic_axis(ax, region, xlabel=not _is_shared_x(ax))
    if ax.xaxis.get_ticks_position() != "top" and not getattr(ax, "_pygt_top_axis", False):
        ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if label is not None:
        ax.set_ylabel(label, rotation=0, ha="right", va="center")


def hide_y(ax) -> None:
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])


def shared_ylim(
    *axes,
    ymin: Optional[float] = None,
    ymax: Optional[float] = None,
    symmetric: bool = False,
) -> Tuple[float, float]:
    """Put several signal or logo axes on the same y-scale and update their range labels.

    Accepts either positional axes (``shared_ylim(ax1, ax2)``) or a sequence
    of axes (``shared_ylim(axes[:3])``). Preserves inverted axes created with
    ``signal(..., flip=True)``.

    Parameters
    ----------
    *axes : matplotlib.axes.Axes or sequence of Axes
        Tracks to rescale together.
    ymin, ymax : float, optional
        Override the computed shared minimum or maximum.
    symmetric : bool
        If ``True``, set limits to ``(-m, +m)`` where ``m = max(|lo|, |hi|)``
        (useful for signed ratios or WT-vs-mutant attribution logos).

    Returns
    -------
    tuple of (float, float)
        The shared ``(lo, hi)`` limits applied.
    """
    flat = []
    for item in axes:
        if isinstance(item, (list, tuple, np.ndarray)):
            flat.extend(np.asarray(item, dtype=object).ravel().tolist())
        else:
            flat.append(item)
    if not flat:
        raise ValueError("shared_ylim needs at least one axes")

    states = []
    for ax in flat:
        a, b = ax.get_ylim()
        flipped = a > b
        states.append((ax, min(a, b), max(a, b), flipped))

    lo = min(s[1] for s in states) if ymin is None else float(ymin)
    hi = max(s[2] for s in states) if ymax is None else float(ymax)
    if symmetric:
        m = max(abs(lo), abs(hi))
        lo, hi = -m, m
    if hi == lo:
        hi = lo + 1.0

    text = f"[{lo:.3g} - {hi:.3g}]"
    for ax, _, _, flipped in states:
        ax.set_ylim((hi, lo) if flipped else (lo, hi))
        for t in ax.texts:
            if t.get_gid() == "pygt-range":
                t.set_text(text)
    return lo, hi


def _flatten_axes(axes) -> list:
    if isinstance(axes, (list, tuple, np.ndarray)):
        return np.asarray(axes, dtype=object).ravel().tolist()
    return [axes]


def _normalize_heights(heights: Union[int, Sequence[float]], name: str = "heights") -> List[float]:
    if isinstance(heights, bool):
        raise TypeError(f"{name} must be a positive int or sequence of positive floats, not bool")
    if isinstance(heights, int):
        if heights < 1:
            raise ValueError(f"{name} must be >= 1, got {heights}")
        return [1.0] * heights
    out = [float(h) for h in heights]
    if not out or any(h <= 0 for h in out):
        raise ValueError(
            f"{name} must be a non-empty sequence of positive numbers, got {heights!r}"
        )
    return out


def highlight(
    axes,
    regions,
    *,
    cols: Sequence[str] = DEFAULT_COLS,
    color="gold",
    color_by: Optional[str] = None,
    palette=None,
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
    alpha: float = 0.18,
    edgecolor="none",
    linewidth: float = 0.8,
    linestyle: str = "--",
    label=None,
    label_by: Optional[str] = None,
    span_gaps: bool = True,
    fontsize: float = 7,
    zorder: float = 0,
) -> None:
    """Shade one or more genomic intervals across stacked axes.

    Parameters
    ----------
    axes : matplotlib.axes.Axes or sequence of Axes
        One axes or a stack of shared-x axes (e.g. from :func:`figure`).
    regions : (start, end), Region, str, sequence of those, or pandas.DataFrame
        Interval(s) to shade. A DataFrame needs ``start`` and ``end`` (and if a
        chrom column is present it is filtered to the axes' chromosome).
    cols : tuple of str
        ``(chrom, start, end)`` column names when ``regions`` is a DataFrame.
    color : matplotlib colour or sequence of colours
        Fill colour(s) of the highlight bands.
    color_by : str, optional
        DataFrame column to colour bands by (numeric or categorical).
    palette, vmin, vmax :
        Colour scale options when ``color_by`` is set.
    alpha : float
        Fill opacity.
    edgecolor, linewidth, linestyle :
        Optional border styling for the bands.
    label : str or sequence of str, optional
        Callout label(s) printed above the top axes.
    label_by : str, optional
        DataFrame column holding callout labels.
    span_gaps : bool
        If ``True`` (default) and several axes are given, draw one continuous
        vertical band spanning the whitespace between tracks.
    fontsize : float
        Callout label size.
    zorder : float
        Drawing order (0 puts bands behind track artwork).
    """
    from . import _features as F

    ax_list = _flatten_axes(axes)
    if not ax_list:
        raise ValueError("highlight needs at least one axes")
    top_ax, bot_ax = ax_list[0], ax_list[-1]
    fig = top_ax.figure
    xlo, xhi = sorted(top_ax.get_xlim())
    ax_reg = getattr(top_ax, "_pygt_region", None)

    items = []
    if isinstance(regions, pd.DataFrame):
        c_col, s_col, e_col = cols
        df = regions
        if ax_reg is not None and c_col in df.columns:
            df = df.loc[chrom_mask(df[c_col], ax_reg.chrom)]
        if s_col not in df.columns or e_col not in df.columns:
            raise KeyError(
                f"DataFrame needs {s_col!r} and {e_col!r} columns; has {list(df.columns)}"
            )
        in_win = (df[e_col] > xlo) & (df[s_col] < xhi) & (df[e_col] > df[s_col])
        df = df.loc[in_win.fillna(False).astype(bool)]
        if color_by is not None and color_by not in df.columns:
            raise KeyError(f"DataFrame is missing column {color_by!r}; has {list(df.columns)}")
        if label_by is not None and label_by not in df.columns:
            raise KeyError(f"DataFrame is missing column {label_by!r}; has {list(df.columns)}")
        band_colors, _ = F.resolve_colors(
            df[color_by] if color_by is not None else None, len(df), color, palette, vmin, vmax
        )
        lbls = (
            ["" if pd.isna(v) else str(v) for v in df[label_by]]
            if label_by is not None else [None] * len(df)
        )
        for s, e, col, lb in zip(df[s_col], df[e_col], band_colors, lbls):
            s_f, e_f = float(s), float(e)
            if e_f > s_f and e_f > xlo and s_f < xhi:
                items.append((max(s_f, xlo), min(e_f, xhi), col, lb))
    else:
        if (
            isinstance(regions, (Region, str))
            or (
                isinstance(regions, (tuple, list))
                and len(regions) == 2
                and np.isscalar(regions[0])
                and np.isscalar(regions[1])
            )
        ):
            raw_list = [regions]
        else:
            raw_list = list(regions)

        if label is None or isinstance(label, str):
            lbl_list = [label] * len(raw_list)
        else:
            lbl_list = list(label)
        if is_color_like(color):
            col_list = [color] * len(raw_list)
        else:
            c_seq = list(color)
            col_list = [c_seq[i % len(c_seq)] for i in range(len(raw_list))]

        for idx, item in enumerate(raw_list):
            if isinstance(item, (Region, str)):
                r = as_region(item)
                s_f, e_f = float(r.start), float(r.end)
            else:
                s_f, e_f = float(item[0]), float(item[1])
            lb = lbl_list[idx] if idx < len(lbl_list) else None
            if e_f > s_f and e_f > xlo and s_f < xhi:
                items.append((max(s_f, xlo), min(e_f, xhi), col_list[idx], lb))

    if not items:
        return

    t_top = top_ax.get_xaxis_transform()
    if span_gaps and len(ax_list) > 1:
        for ax in ax_list:
            ax.patch.set_facecolor("none")
        fig.canvas.draw()
        inv = fig.transFigure.inverted()
        t_bot = bot_ax.get_xaxis_transform()
        for s_f, e_f, col, lb in items:
            p_tl = inv.transform(t_top.transform((s_f, 1.0)))
            p_tr = inv.transform(t_top.transform((e_f, 1.0)))
            p_br = inv.transform(t_bot.transform((e_f, 0.0)))
            p_bl = inv.transform(t_bot.transform((s_f, 0.0)))
            fig.add_artist(Polygon(
                [p_tl, p_tr, p_br, p_bl],
                closed=True, transform=fig.transFigure,
                facecolor=col, alpha=alpha, edgecolor=edgecolor,
                linewidth=linewidth, linestyle=linestyle,
                zorder=zorder, clip_on=False, gid="pygt-highlight",
            ))
            if lb:
                top_ax.text(
                    (s_f + e_f) / 2, 1.08, lb, transform=t_top,
                    ha="center", va="bottom", fontsize=fontsize, color="0.2",
                    clip_on=False, gid="pygt-highlight-label",
                )
    else:
        for s_f, e_f, col, lb in items:
            for ax in ax_list:
                ax.axvspan(
                    s_f, e_f, facecolor=col, alpha=alpha, edgecolor=edgecolor,
                    linewidth=linewidth, linestyle=linestyle, zorder=zorder,
                    gid="pygt-highlight",
                )
            if lb:
                top_ax.text(
                    (s_f + e_f) / 2, 1.08, lb, transform=t_top,
                    ha="center", va="bottom", fontsize=fontsize, color="0.2",
                    clip_on=False, gid="pygt-highlight-label",
                )


def zoom_figure(
    wide_region: RegionLike,
    zoom_region: RegionLike,
    wide_heights: Union[int, Sequence[float]] = 2,
    zoom_heights: Union[int, Sequence[float]] = 2,
    width: float = 8.5,
    track_height: float = 0.85,
    hspace: float = 0.12,
    zoom_gap: float = 0.28,
) -> Tuple[plt.Figure, List, List]:
    """Create a two-block figure: a wide locus stack above a zoomed-in stack.

    The wide block places its genomic x-axis along the top so a zoom cone drawn
    with :func:`zoom_connect` never crosses axis text; the zoomed block labels
    the bottom as usual. All track labels are aligned across both blocks.

    Parameters
    ----------
    wide_region, zoom_region : Region, str or tuple
        Windows for the upper (wide) and lower (zoomed) stacks.
    wide_heights, zoom_heights : int or sequence of float
        Track counts or relative heights for each stack.
    width : float
        Figure width in inches.
    track_height : float
        Inches per height unit.
    hspace : float
        Vertical space between tracks within each stack.
    zoom_gap : float
        Vertical space between the wide and zoomed stacks for the zoom cone.

    Returns
    -------
    fig : matplotlib.figure.Figure
    wide_axes : list of matplotlib.axes.Axes
    zoom_axes : list of matplotlib.axes.Axes
    """
    wide = as_region(wide_region)
    zoom = as_region(zoom_region)
    wh = _normalize_heights(wide_heights, "wide_heights")
    zh = _normalize_heights(zoom_heights, "zoom_heights")

    fig_h = (sum(wh) + sum(zh)) * track_height + 1.1
    fig = plt.figure(figsize=(width, fig_h))
    outer = fig.add_gridspec(2, 1, height_ratios=[sum(wh), sum(zh)], hspace=zoom_gap)
    gs_top = outer[0].subgridspec(len(wh), 1, height_ratios=wh, hspace=hspace)
    gs_bot = outer[1].subgridspec(len(zh), 1, height_ratios=zh, hspace=hspace)

    wide_axes = [fig.add_subplot(gs_top[0])]
    wide_axes += [fig.add_subplot(gs_top[i], sharex=wide_axes[0]) for i in range(1, len(wh))]
    zoom_axes = [fig.add_subplot(gs_bot[0])]
    zoom_axes += [fig.add_subplot(gs_bot[i], sharex=zoom_axes[0]) for i in range(1, len(zh))]

    for ax in wide_axes + zoom_axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    for ax in wide_axes:
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", length=0, labelbottom=False)
    for ax in zoom_axes[:-1]:
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", length=0, labelbottom=False)

    format_genomic_axis(wide_axes[0], wide, xlabel=True)
    wide_axes[0]._pygt_top_axis = True
    wide_axes[0].spines["top"].set_visible(True)
    wide_axes[0].tick_params(axis="x", length=3, top=True, bottom=False, labeltop=True, labelbottom=False)
    wide_axes[0].xaxis.set_ticks_position("top")
    wide_axes[0].xaxis.set_label_position("top")

    format_genomic_axis(zoom_axes[-1], zoom, xlabel=True)
    fig.align_ylabels(wide_axes + zoom_axes)
    return fig, wide_axes, zoom_axes


def zoom_connect(
    wide_axes,
    zoom_axes,
    zoom_region: Optional[RegionLike] = None,
    *,
    color="0.35",
    fill_color="0.82",
    fill_alpha: float = 0.25,
    linewidth: float = 0.8,
    linestyle: str = "-",
    min_box_px: float = 3.0,
) -> None:
    """Connect a zoomed region in ``wide_axes`` down to ``zoom_axes`` with a zoom cone.

    Call after drawing tracks on both blocks (for instance created with
    :func:`zoom_figure`). Draws a seamless vertical highlight across
    ``wide_axes`` (widened to at least ``min_box_px`` so narrow zooms remain
    visible) and a shaded trapezoid with diagonal border lines into the top of
    ``zoom_axes``.

    Parameters
    ----------
    wide_axes : matplotlib.axes.Axes or sequence of Axes
        Upper (wide) track axes.
    zoom_axes : matplotlib.axes.Axes or sequence of Axes
        Lower (zoomed) track axes (connects to the top axes of the block).
    zoom_region : Region, str or tuple, optional
        Zoomed window. Inferred from ``zoom_axes`` if omitted.
    color : matplotlib colour
        Border and connector line colour.
    fill_color : matplotlib colour
        Fill colour of the vertical band and zoom cone.
    fill_alpha : float
        Cone fill opacity.
    linewidth, linestyle :
        Line styling for the band edges and diagonal connectors.
    min_box_px : float
        Minimum visual width (in pixels) of the highlighted band on the wide
        axes so 100 bp zooms stay visible in 150 kb loci.
    """
    wide_list = _flatten_axes(wide_axes)
    zoom_list = _flatten_axes(zoom_axes)
    if not wide_list or not zoom_list:
        raise ValueError("zoom_connect needs at least one wide axes and one zoom axes")

    top_wide, bot_wide = wide_list[0], wide_list[-1]
    top_zoom = zoom_list[0]
    fig = bot_wide.figure

    if zoom_region is not None:
        zr = as_region(zoom_region)
        zs, ze = float(zr.start), float(zr.end)
    else:
        ax_reg = getattr(top_zoom, "_pygt_region", None)
        if ax_reg is not None:
            zs, ze = float(ax_reg.start), float(ax_reg.end)
        else:
            zs, ze = sorted(top_zoom.get_xlim())

    w_lo, w_hi = sorted(bot_wide.get_xlim())
    px_w = max(1.0, bot_wide.get_window_extent().width)
    min_bp = min_box_px * (w_hi - w_lo) / px_w
    if (ze - zs) < min_bp:
        mid = (zs + ze) / 2
        zs_vis, ze_vis = mid - min_bp / 2, mid + min_bp / 2
    else:
        zs_vis, ze_vis = zs, ze

    for ax in wide_list:
        ax.patch.set_facecolor("none")

    fig.canvas.draw()
    inv = fig.transFigure.inverted()
    t_top = top_wide.get_xaxis_transform()
    t_wide = bot_wide.get_xaxis_transform()
    t_zoom = top_zoom.get_xaxis_transform()

    p_tl = inv.transform(t_top.transform((zs_vis, 1.0)))
    p_tr = inv.transform(t_top.transform((ze_vis, 1.0)))
    p_wl = inv.transform(t_wide.transform((zs_vis, 0.0)))
    p_wr = inv.transform(t_wide.transform((ze_vis, 0.0)))
    p_zl = inv.transform(t_zoom.transform((zs, 1.0)))
    p_zr = inv.transform(t_zoom.transform((ze, 1.0)))

    fig.add_artist(Polygon(
        [p_tl, p_tr, p_wr, p_wl],
        closed=True, transform=fig.transFigure,
        facecolor=fill_color, alpha=min(0.45, fill_alpha + 0.12),
        edgecolor=color, linewidth=linewidth,
        zorder=0, clip_on=False, gid="pygt-zoom-band",
    ))
    fig.add_artist(Polygon(
        [p_wl, p_wr, p_zr, p_zl],
        closed=True, transform=fig.transFigure,
        facecolor=fill_color, alpha=fill_alpha, edgecolor="none",
        zorder=0, clip_on=False, gid="pygt-zoom-cone",
    ))
    for x_w, x_z in ((zs_vis, zs), (ze_vis, ze)):
        fig.add_artist(ConnectionPatch(
            xyA=(x_w, 0.0), coordsA=t_wide,
            xyB=(x_z, 1.0), coordsB=t_zoom,
            color=color, linewidth=linewidth, linestyle=linestyle,
            zorder=5, gid="pygt-zoom-edge",
        ))


def mark_variants(
    axes,
    variants,
    *,
    cols: Sequence[str] = DEFAULT_COLS,
    pos_col: str = "pos",
    label_by: Optional[str] = None,
    color="#e74c3c",
    alpha: float = 0.16,
    edgecolor="#c0392b",
    box_color="black",
    linewidth: float = 0.9,
    show_labels: bool = True,
    fontsize: float = 6.5,
) -> None:
    """Mark SNP or multi-base edit positions across logo, sequence and signal axes.

    On :func:`sequence` axes, draws crisp outline frames around edited base
    tiles. On :func:`logo`, :func:`signal` and other axes, draws translucent
    vertical highlight columns with dotted borders. Optional variant labels are
    printed once above the top axes.

    Parameters
    ----------
    axes : matplotlib.axes.Axes or sequence of Axes
        One axes or a stack (e.g. WT logo, WT sequence, Mut logo, Mut sequence,
        Diff logo).
    variants : int, tuple, sequence or pandas.DataFrame
        Positions (0-based) to mark. Accepts:

        - a single 0-based position ``pos`` (1 bp)
        - ``(pos, label)`` (1 bp with label)
        - ``(start, end)`` or ``(start, end, label)``
        - a sequence of any of the above
        - a DataFrame with ``start, end`` (or ``pos``), optional ``chrom``
          (filtered to the axes' chromosome) and optional ``label_by`` column.
    cols : tuple of str
        ``(chrom, start, end)`` column names for a BED-like DataFrame.
    pos_col : str
        0-based position column name when a DataFrame has no ``start``/``end``.
    label_by : str, optional
        DataFrame column holding variant labels (e.g. ``"rsid"`` or ``"change"``).
    color, alpha :
        Column tint colour and opacity on logo/signal axes.
    edgecolor : matplotlib colour
        Dotted column border and callout label colour.
    box_color : matplotlib colour
        Tile frame outline colour on :func:`sequence` axes.
    linewidth : float
        Border width on logo/signal axes.
    show_labels : bool
        Print callout labels above the top axes when provided.
    fontsize : float
        Callout label size.
    """
    ax_list = _flatten_axes(axes)
    if not ax_list:
        raise ValueError("mark_variants needs at least one axes")
    top_ax = ax_list[0]
    xlo, xhi = sorted(top_ax.get_xlim())
    ax_reg = getattr(top_ax, "_pygt_region", None)

    items = []
    if isinstance(variants, pd.DataFrame):
        c_col, s_col, e_col = cols
        df = variants
        if ax_reg is not None and c_col in df.columns:
            df = df.loc[chrom_mask(df[c_col], ax_reg.chrom)]
        if s_col in df.columns and e_col in df.columns:
            starts = df[s_col].to_numpy(dtype=float)
            ends = df[e_col].to_numpy(dtype=float)
        elif pos_col in df.columns:
            starts = df[pos_col].to_numpy(dtype=float)
            ends = starts + 1.0
        else:
            raise KeyError(
                f"DataFrame needs ({s_col!r}, {e_col!r}) or {pos_col!r}; has {list(df.columns)}"
            )
        if label_by is not None:
            if label_by not in df.columns:
                raise KeyError(f"DataFrame is missing column {label_by!r}; has {list(df.columns)}")
            lbls = ["" if pd.isna(v) else str(v) for v in df[label_by]]
        else:
            lbls = [None] * len(df)
        for s_f, e_f, lb in zip(starts, ends, lbls):
            if e_f > s_f and e_f > xlo and s_f < xhi:
                items.append((max(s_f, xlo), min(e_f, xhi), lb))
    else:
        if isinstance(variants, (int, np.integer)) and not isinstance(variants, bool):
            raw_list = [variants]
        elif (
            isinstance(variants, tuple)
            and len(variants) in (2, 3)
            and isinstance(variants[0], (int, float, np.number))
            and not isinstance(variants[0], bool)
        ):
            raw_list = [variants]
        else:
            raw_list = list(variants)

        for item in raw_list:
            if isinstance(item, (int, float, np.number)) and not isinstance(item, bool):
                s_f, e_f, lb = float(item), float(item) + 1.0, None
            elif len(item) == 2:
                if item[1] is None or isinstance(item[1], str):
                    s_f, e_f, lb = float(item[0]), float(item[0]) + 1.0, item[1]
                else:
                    s_f, e_f, lb = float(item[0]), float(item[1]), None
            elif len(item) == 3:
                s_f, e_f, lb = float(item[0]), float(item[1]), item[2]
            else:
                raise ValueError(f"cannot interpret variant entry {item!r}")
            if e_f > s_f and e_f > xlo and s_f < xhi:
                items.append((max(s_f, xlo), min(e_f, xhi), lb))

    if not items:
        return

    for idx, ax in enumerate(ax_list):
        is_seq = getattr(ax, "_pygt_track", None) == "sequence"
        trans = ax.get_xaxis_transform()
        for s_f, e_f, lb in items:
            if is_seq:
                ax.add_patch(Rectangle(
                    (s_f, 0.0), e_f - s_f, 1.0,
                    facecolor="none", edgecolor=box_color, linewidth=1.3,
                    zorder=4, clip_on=False, gid="pygt-variant",
                ))
            else:
                ax.axvspan(
                    s_f, e_f, facecolor=color, alpha=alpha, edgecolor="none",
                    zorder=0, gid="pygt-variant",
                )
                for x in (s_f, e_f):
                    ax.axvline(
                        x, color=edgecolor, linewidth=linewidth, linestyle=":",
                        alpha=0.8, zorder=1, gid="pygt-variant-edge",
                    )
            if idx == 0 and show_labels and lb:
                ax.text(
                    (s_f + e_f) / 2, 1.04, lb, transform=trans,
                    ha="center", va="bottom", fontsize=fontsize, weight="bold",
                    color=edgecolor, clip_on=False, gid="pygt-variant-label",
                )


def figure(
    region: RegionLike,
    heights: Union[int, Sequence[float]] = 3,
    width: float = 8.0,
    track_height: float = 0.9,
    hspace: float = 0.15,
) -> Tuple[plt.Figure, List]:
    """Create stacked track axes sharing one genomic x-axis.

    Parameters
    ----------
    region : Region, str or tuple
        The window; sets the x-limits and the axis label of the bottom track.
    heights : int or sequence of float
        Number of tracks, or their relative heights (all positive).
    width : float
        Figure width in inches.
    track_height : float
        Inches per unit of ``heights``.
    hspace : float
        Vertical space between tracks, as a fraction of the mean track height.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : list of matplotlib.axes.Axes
        One per track, top to bottom.
    """
    region = as_region(region)
    heights = _normalize_heights(heights, "heights")
    fig, axes = plt.subplots(
        len(heights),
        1,
        figsize=(width, sum(heights) * track_height + 0.6),
        sharex=True,
        squeeze=False,
        gridspec_kw={"height_ratios": heights, "hspace": hspace},
    )
    axes = list(axes[:, 0])
    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    for ax in axes[:-1]:
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", length=0)
    format_genomic_axis(axes[-1], region)
    fig.align_ylabels(axes)
    return fig, axes
