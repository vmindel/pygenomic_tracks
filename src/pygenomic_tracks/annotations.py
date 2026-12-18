"""Download, prepare and cache gene annotations for UCSC assemblies.

Any UCSC assembly name works (hg38, hg19, mm10, mm39, sacCer3, dm6, ce11,
danRer11, ...): GTFs are fetched from the assembly's ``bigZips/genes``
directory, trying the tracks in ``DEFAULT_TRACKS`` order until one exists.
UCSC chromosome names ("chr1", "chrI") match misha databases built from UCSC
sequences.

The raw GTF and the prepared exon/CDS table are kept in :func:`cache_dir`.
Compute nodes without internet can use a cache filled beforehand on a login
node with ``python -m pygenomic_tracks download hg38``.
"""
from __future__ import annotations

import os
import pickle
import shutil
import sys
import tempfile
import urllib.error
import urllib.request
import warnings
from pathlib import Path
from typing import Dict, Optional, Sequence, Tuple, Union

import pandas as pd

from ._coords import DEFAULT_COLS, Region, check_columns
from .io import read_gtf

UCSC_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/bigZips/genes/{genome}.{track}.gtf.gz"
DEFAULT_TRACKS: Tuple[str, ...] = ("ncbiRefSeq", "refGene", "ensGene", "knownGene")
COLUMNS = ["chrom", "start", "end", "strand", "feature", "transcript_id", "gene_id", "gene_name"]
_PANDAS_MAJOR = pd.__version__.split(".", 1)[0]

_memory: Dict[Tuple[str, float], pd.DataFrame] = {}


def cache_dir() -> Path:
    """Directory holding downloaded annotations.

    ``$PYGT_CACHE_DIR`` if set, else ``$XDG_CACHE_HOME/pygenomic_tracks``,
    else ``~/.cache/pygenomic_tracks``. On a cluster, point
    ``PYGT_CACHE_DIR`` at a shared group directory to download once per lab.
    """
    if os.environ.get("PYGT_CACHE_DIR"):
        return Path(os.environ["PYGT_CACHE_DIR"]).expanduser()
    base = os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    return Path(base).expanduser() / "pygenomic_tracks"


def _atomic_write(dest: Path, write) -> None:
    """Write via a temp file and rename, so concurrent jobs never see a partial file."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=dest.parent, prefix=dest.name + ".", suffix=".part")
    try:
        with os.fdopen(fd, "wb") as fh:
            write(fh)
        os.replace(tmp, dest)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


def _is_missing(err: urllib.error.URLError) -> bool:
    if isinstance(err, urllib.error.HTTPError):
        return err.code == 404
    return isinstance(err.reason, FileNotFoundError)


def _fetch(url: str, dest: Path) -> None:
    with urllib.request.urlopen(url, timeout=60) as resp:
        _atomic_write(dest, lambda fh: shutil.copyfileobj(resp, fh, 1 << 20))


def _prepare(gtf_path: Path) -> pd.DataFrame:
    df = read_gtf(gtf_path, attributes=("gene_id", "gene_name", "transcript_id"))
    df["gene_name"] = df["gene_name"].fillna(df["gene_id"])
    df = df[COLUMNS].sort_values(["chrom", "start"], kind="stable").reset_index(drop=True)
    for col in ("chrom", "strand", "feature"):
        df[col] = df[col].astype("category")
    return df


def _gtf_path(genome: str, track: str) -> Path:
    return cache_dir() / genome / f"{genome}.{track}.gtf.gz"


def _table_path(genome: str, track: str) -> Path:
    return cache_dir() / genome / f"{genome}.{track}.pd{_PANDAS_MAJOR}.pkl"


def _cached_track(genome: str, tracks: Sequence[str]) -> Optional[str]:
    for track in tracks:
        if _table_path(genome, track).exists() or _gtf_path(genome, track).exists():
            return track
    return None


def download(genome: str, track: Optional[str] = None, force: bool = False) -> Path:
    """Download and prepare the annotation of a UCSC assembly.

    Does nothing if the annotation is already cached (unless ``force``).

    Parameters
    ----------
    genome : str
        UCSC assembly name: ``"hg38"``, ``"mm10"``, ``"sacCer3"``, ...
    track : str, optional
        UCSC gene track, e.g. ``"knownGene"`` (GENCODE on hg38/mm39),
        ``"ncbiRefSeq"``, ``"ensGene"``. By default the first of
        ``ncbiRefSeq``, ``refGene``, ``ensGene``, ``knownGene`` that UCSC
        provides for the assembly.
    force : bool
        Re-download and re-prepare.

    Returns
    -------
    pathlib.Path
        The prepared table in :func:`cache_dir`.

    Raises
    ------
    FileNotFoundError
        If UCSC has none of the tracks tried for ``genome``.
    urllib.error.URLError
        On network failure (no internet, proxy refusal).
    """
    tracks = (track,) if track else DEFAULT_TRACKS
    found = None if force else _cached_track(genome, tracks)
    if found is None:
        for t in tracks:
            url = UCSC_URL.format(genome=genome, track=t)
            try:
                print(f"pygenomic_tracks: trying {url}", file=sys.stderr)
                _fetch(url, _gtf_path(genome, t))
                found = t
                break
            except urllib.error.URLError as err:
                if not _is_missing(err):
                    raise
        if found is None:
            raise FileNotFoundError(
                f"no GTF for {genome!r} among tracks {list(tracks)}; see "
                f"https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/bigZips/genes/ "
                "and pass track=, or give read_gtf a local file"
            )

    table = _table_path(genome, found)
    if force or not table.exists():
        df = _prepare(_gtf_path(genome, found))
        _atomic_write(table, lambda fh: pickle.dump(df, fh, protocol=pickle.HIGHEST_PROTOCOL))
    return table


def _load_table(path: Path, gtf: Path) -> pd.DataFrame:
    if path.exists():
        try:
            with open(path, "rb") as fh:
                return pickle.load(fh)
        except Exception:
            pass
    # Missing or incompatible pickle (e.g. written by another pandas version):
    # rebuild from the raw GTF, and save back if the cache is writable.
    df = _prepare(gtf)
    try:
        _atomic_write(path, lambda fh: pickle.dump(df, fh, protocol=pickle.HIGHEST_PROTOCOL))
    except OSError:
        pass
    return df


def _is_primary_chrom(chrom: str) -> bool:
    """True for primary assembly chromosomes; False for alt/fix/random/unplaced contigs."""
    return "_" not in chrom and not chrom.startswith(("GL", "KI", "JH", "Un"))


def annotation(
    source: Union[str, os.PathLike, pd.DataFrame],
    track: Optional[str] = None,
    download_missing: bool = True,
) -> pd.DataFrame:
    """Gene annotation as an exon/CDS DataFrame, ready for :func:`genes`.

    Parameters
    ----------
    source : str, path or pandas.DataFrame
        A UCSC assembly name (downloaded and cached on first use), a GTF,
        parquet or pickle path (parsed/loaded, kept in memory), or a
        DataFrame (returned unchanged).
    track : str, optional
        UCSC gene track; see :func:`download`.
    download_missing : bool
        If ``False``, raise instead of downloading a genome that is not
        cached. Use this on compute nodes without internet.

    Returns
    -------
    pandas.DataFrame
        ``chrom, start, end, strand, feature, transcript_id, gene_id,
        gene_name``; 0-based, half-open. ``gene_name`` falls back to
        ``gene_id`` where the GTF has none.

    Notes
    -----
    Tables are kept in memory, so repeated calls are free. The same object is
    returned each time: copy it before modifying it.
    """
    if isinstance(source, pd.DataFrame):
        return source
    path = Path(source).expanduser()
    if path.suffix in (".parquet", ".pkl", ".pickle"):
        key = (str(path.resolve()), path.stat().st_mtime)
        if key not in _memory:
            _memory[key] = pd.read_parquet(path) if path.suffix == ".parquet" else pd.read_pickle(path)
        return _memory[key]
    if path.suffix in (".gtf", ".gz") or path.is_file():
        key = (str(path.resolve()), path.stat().st_mtime)
        if key not in _memory:
            _memory[key] = _prepare(path)
        return _memory[key]

    genome = str(source)
    tracks = (track,) if track else DEFAULT_TRACKS
    found = _cached_track(genome, tracks)
    if found is None:
        if not download_missing:
            raise FileNotFoundError(
                f"{genome!r} is not in {cache_dir()}; run "
                f"'python -m pygenomic_tracks download {genome}' on a node with internet"
            )
        download(genome, track)
        found = _cached_track(genome, tracks)
    table = _table_path(genome, found)
    gtf = _gtf_path(genome, found)
    probe = table if table.exists() else gtf
    key = (str(table), probe.stat().st_mtime)
    if key not in _memory:
        df = _load_table(table, gtf)
        # Re-read mtime after _load_table in case the pickle was rebuilt on disk.
        after = table if table.exists() else gtf
        _memory[(str(table), after.stat().st_mtime)] = df
        return df
    return _memory[key]


def gene_region(
    source: Union[str, os.PathLike, pd.DataFrame],
    gene: str,
    flank: int = 0,
    track: Optional[str] = None,
    download_missing: bool = True,
    cols: Sequence[str] = DEFAULT_COLS,
) -> Region:
    """Region spanning all transcripts of a gene, plus flanks.

    Parameters
    ----------
    source : str, path or pandas.DataFrame
        As for :func:`annotation`.
    gene : str
        Gene name or gene id. Exact match first, then case-insensitive.
    flank : int
        bp added on each side (must be >= 0).
    track : str, optional
        UCSC gene track; see :func:`download`.
    download_missing : bool
        If ``False``, raise instead of downloading an uncached genome.
    cols : tuple of str
        Names of the chrom, start and end columns.

    Returns
    -------
    Region

    Raises
    ------
    KeyError
        If the gene (or required columns) is not found.
    ValueError
        If ``flank`` is negative.
    """
    flank = int(flank)
    if flank < 0:
        raise ValueError(f"flank must be >= 0, got {flank}")
    df = annotation(source, track=track, download_missing=download_missing)
    c, s, e = cols
    check_columns(df, cols)
    id_cols = [col for col in ("gene_name", "gene_id") if col in df.columns]
    if not id_cols:
        raise KeyError(
            f"DataFrame needs 'gene_name' or 'gene_id' column; has {list(df.columns)}"
        )

    mask = pd.Series(False, index=df.index)
    for col in id_cols:
        mask = mask | (df[col] == gene).fillna(False)
    hits = df.loc[mask]
    if hits.empty:
        lower = gene.lower()
        mask = pd.Series(False, index=df.index)
        for col in id_cols:
            mask = mask | (df[col].notna() & (df[col].astype(str).str.lower() == lower))
        hits = df.loc[mask]
    if hits.empty:
        raise KeyError(f"gene {gene!r} not found")

    counts = hits[c].astype(str).value_counts()
    ranked = sorted(counts.items(), key=lambda kv: (_is_primary_chrom(kv[0]), kv[1]), reverse=True)
    chosen = ranked[0][0]
    if len(ranked) > 1:
        warnings.warn(f"{gene} is on {[k for k, _ in ranked]}; using {chosen}")
    hits = hits[hits[c].astype(str) == chosen]
    return Region(chosen, max(0, int(hits[s].min()) - flank), int(hits[e].max()) + flank)


def cached() -> pd.DataFrame:
    """Table of cached annotations: ``genome, track, prepared, size_mb``."""
    rows = []
    root = cache_dir()
    for p in sorted(root.glob("*/*.gtf.gz")):
        genome = p.parent.name
        stem = p.name[: -len(".gtf.gz")]
        prefix = genome + "."
        if stem.startswith(prefix):
            track = stem[len(prefix) :]
        elif "." in stem:
            genome, track = stem.rsplit(".", 1)
        else:
            track = stem
        table = _table_path(genome, track)
        rows.append({"genome": genome, "track": track, "prepared": table.exists(),
                     "size_mb": round(p.stat().st_size / 1e6, 1)})
    return pd.DataFrame(rows, columns=["genome", "track", "prepared", "size_mb"])
