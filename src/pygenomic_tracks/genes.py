"""Gene model tracks from long-format (GTF-like) tables."""
from __future__ import annotations

import os
from collections import defaultdict
from typing import Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle

from . import _features as F
from ._coords import DEFAULT_COLS, RegionLike, as_region
from .annotations import annotation
from .geometry import gene_models
from .layout import finish_track, hide_y


def _subtract_intervals(
    s: float, e: float, cuts: Sequence[Tuple[float, float]]
) -> list[Tuple[float, float]]:
    """Return pieces of ``[s, e)`` not covered by sorted ``cuts``."""
    pieces = [(s, e)]
    for cs, ce in cuts:
        if ce <= s:
            continue
        if cs >= e:
            break
        nxt = []
        for ps, pe in pieces:
            if ce <= ps or cs >= pe:
                nxt.append((ps, pe))
            else:
                if ps < cs:
                    nxt.append((ps, cs))
                if ce < pe:
                    nxt.append((ce, pe))
        pieces = nxt
        if not pieces:
            break
    return pieces


def genes(
    df: Union[pd.DataFrame, str, os.PathLike],
    ax,
    region: RegionLike,
    cols: Sequence[str] = DEFAULT_COLS,
    feature: str = "feature",
    transcript: str = "transcript_id",
    name: Optional[str] = "gene_name",
    strand: Optional[str] = "strand",
    transcripts: str = "all",
    track: Optional[str] = None,
    download_missing: bool = True,
    color="0.2",
    highlight: Optional[Mapping[str, object]] = None,
    height: float = 0.6,
    utr_ratio: float = 0.5,
    min_width_px: float = 1.0,
    show_names: bool = True,
    pack: bool = True,
    fontsize: float = 7,
    label: Optional[str] = None,
):
    """Draw transcript models: intron line, exons, thicker CDS, strand arrowheads, names.

    Parameters
    ----------
    df : pandas.DataFrame, str or path
        A UCSC assembly name (``"hg38"``; downloaded and cached on first use,
        see :func:`annotation`), a GTF/parquet/pickle path, or a DataFrame
        with one row per exon/CDS such as :func:`read_gtf` returns.
    ax : matplotlib.axes.Axes
        Axes to draw on.
    region : Region, str or tuple
        The window to draw. Transcripts crossing its edges are drawn clipped.
    cols : tuple of str
        Names of the chrom, start and end columns.
    feature : str
        Column with the feature type. Rows other than ``"exon"`` and
        ``"CDS"`` are ignored.
    transcript : str
        Column grouping rows into transcripts.
    name : str or None
        Column with the gene name shown under each transcript; ``None``
        shows transcript ids.
    strand : str or None
        Strand column for arrowheads; ``None`` draws none. Multi-exon
        transcripts draw arrowheads on introns; single-exon transcripts draw
        white arrowheads on the exon so strand stays visible (e.g. yeast).
    transcripts : {"all", "longest", "collapse"}
        ``"longest"`` keeps one transcript per gene name (longest span, ties
        broken by total CDS then exon length). ``"collapse"`` merges all
        exons and CDS of each gene into one meta-transcript.
    track : str, optional
        UCSC gene track when ``df`` is a genome name (e.g. ``"knownGene"``);
        see :func:`annotation`.
    download_missing : bool
        If ``False``, raise instead of downloading an uncached genome name.
    color : matplotlib colour
        Default colour of transcript models.
    highlight : dict, optional
        ``{gene_name: colour}`` mapping to highlight specific genes while
        other genes remain ``color``.
    height : float
        Height of coding exons as a fraction of a row.
    utr_ratio : float
        Height of non-coding parts of coding transcripts relative to
        ``height``. Transcripts without CDS rows are drawn at full height.
    min_width_px : float
        Exon/CDS boxes narrower than this many pixels are widened around
        their centre so short exons remain visible in wide windows.
    show_names : bool
        Print names under transcripts.
    pack : bool
        Stack overlapping transcripts into rows.
    fontsize : float
        Size of the names.
    label : str, optional
        Track label printed to the left of the axes.

    Returns
    -------
    matplotlib.axes.Axes
        ``ax``, for chaining.
    """
    df = annotation(df, track=track, download_missing=download_missing)
    region = as_region(region)
    span, parts = gene_models(
        df, region, cols=cols, feature=feature, transcript=transcript, name=name,
        strand=strand, transcripts=transcripts,
    )

    t_start = np.clip(span["start"].to_numpy(float), region.start, region.end)
    t_end = np.clip(span["end"].to_numpy(float), region.start, region.end)
    labels = ["" if pd.isna(x) else str(x) for x in span["name"]] if show_names else None
    rows = F.assign_rows(ax, region, t_start, t_end, labels, fontsize, pack)
    pitch = F.LABEL_PITCH if show_names else F.PLAIN_PITCH
    ys = rows * pitch
    y_of = dict(zip(span.index, ys))
    color_of = {
        tid: highlight.get(gname, color) if highlight else color
        for tid, gname in zip(span.index, span["name"])
    }

    if len(span):
        line_colors = [color_of[tid] for tid in span.index]
        ax.add_collection(LineCollection(
            [[(a, y), (b, y)] for a, b, y in zip(t_start, t_end, ys)],
            colors=line_colors, linewidths=0.8, zorder=1,
        ))

        # Group parts per transcript to separate pure UTR from CDS (avoids alpha overlap)
        # and identify single-exon transcripts (which have no intron for chevrons).
        cds_by_tid: dict = defaultdict(list)
        exon_by_tid: dict = defaultdict(list)
        for tid, fs, fe, feat, full in zip(
            parts["transcript"], parts["start"], parts["end"], parts["feature"], parts["full"]
        ):
            if feat == "CDS":
                cds_by_tid[tid].append((float(fs), float(fe)))
            else:
                exon_by_tid[tid].append((float(fs), float(fe), bool(full)))

        min_bp = min_width_px * F.bp_per_px(ax, region)
        box_rects = []
        box_colors = []
        single_exon_tids = set()

        for tid in span.index:
            y = y_of[tid]
            c = color_of[tid]
            cds_cuts = sorted(cds_by_tid.get(tid, ()))
            exons = exon_by_tid.get(tid, ())
            # Single-exon check: 1 exon (or no exons and 1 CDS) covers the span with no intron.
            if len(exons) == 1 or (len(exons) == 0 and len(cds_cuts) == 1):
                single_exon_tids.add(tid)

            raw_boxes = []
            for cs, ce in cds_cuts:
                raw_boxes.append((cs, ce, height))
            for es, ee, full in exons:
                if full or not cds_cuts:
                    raw_boxes.append((es, ee, height))
                else:
                    for us, ue in _subtract_intervals(es, ee, cds_cuts):
                        raw_boxes.append((us, ue, height * utr_ratio))

            for bs, be, h in raw_boxes:
                bs = max(bs, float(region.start))
                be = min(be, float(region.end))
                if be <= bs:
                    continue
                if min_bp > 0 and (be - bs) < min_bp:
                    mid = (bs + be) / 2
                    bs, be = mid - min_bp / 2, mid + min_bp / 2
                box_rects.append(Rectangle((bs, y - h / 2), be - bs, h))
                box_colors.append(c)

        if box_rects:
            ax.add_collection(PatchCollection(
                box_rects, facecolors=box_colors, edgecolors="none", zorder=2
            ))

        if strand is not None:
            strands_arr = span["strand"].astype(str).tolist()
            # Multi-exon transcripts: chevrons along intron line, grouped by colour.
            by_color: dict = defaultdict(list)
            single_idx = []
            for idx, tid in enumerate(span.index):
                if tid in single_exon_tids:
                    single_idx.append(idx)
                else:
                    by_color[to_rgba(color_of[tid])].append(idx)
            for c, idxs in by_color.items():
                F.draw_chevrons(
                    ax, region, t_start[idxs], t_end[idxs], ys[idxs],
                    [strands_arr[i] for i in idxs], c, size=3.0, zorder=1,
                )
            if single_idx:
                F.draw_chevrons(
                    ax, region, t_start[single_idx], t_end[single_idx], ys[single_idx],
                    [strands_arr[i] for i in single_idx], "white", size=3.0, zorder=3,
                )

        if labels is not None:
            label_colors = [
                highlight[gname] if (highlight and gname in highlight) else "0.15"
                for gname in span["name"]
            ]
            F.draw_labels(ax, (t_start + t_end) / 2, ys, labels, height, fontsize,
                          color=label_colors)

    F.set_row_limits(ax, int(rows.max()) + 1 if len(span) else 1, pitch, height, show_names)
    finish_track(ax, region, label)
    hide_y(ax)
    return ax
