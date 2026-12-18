# Input tables and coordinates

## Shape

Every track takes a pandas DataFrame with three coordinate columns plus
whatever value columns the track uses:

| track | needs | optional columns, named by argument |
|---|---|---|
| `pygt.signal` | `chrom, start, end` + numeric `value=` column | — |
| `pygt.intervals` | `chrom, start, end` | `color_by=`, `label_by=`, `strand=` |
| `pygt.links` | `chrom1, start1, end1, chrom2, start2, end2` | `color_by=`, `height_by=` |
| `pygt.sequence` | string/array or `chrom, start, end` + `base=` | — |
| `pygt.logo` | `chrom, start, end` + one numeric col per letter in `bases=` | — |
| `pygt.genes` | `chrom, start, end, feature, transcript_id` | `gene_name`, `strand` |

- Other columns (pymisha's `intervalID`, BED `score`, ...) are ignored.
- Column names differ? Pass `cols=("chr", "from", "to")` rather than
  renaming. The order is chrom, start, end.
- A missing column raises `KeyError` that lists the columns the DataFrame
  has.

## Coordinates

- **0-based, half-open** everywhere: BED, bedGraph, misha/pymisha, Python
  slicing. A 12 bp motif at the first base is `start=0, end=12`.
- GTF/GFF are 1-based and closed. Only `pygt.read_gtf` and
  `pygt.annotation` convert (start - 1). If you parse a GTF yourself,
  subtract 1 from `start`.
- Region strings are read as 0-based: `"chr2:1,200,000-1,350,000"` is
  `Region("chr2", 1200000, 1350000)`. Commas and underscores are ignored.
  A coordinate copied from the UCSC/IGV location bar is 1-based, so it is
  1 bp off. That doesn't matter at track scale but does when matching single
  bases.
- `region` is the drawing window. Rows overlapping it are drawn, clipped
  at its edges; the rest are ignored, so a whole-genome table can be passed
  directly. Filtering 10^7 rows costs a few hundred ms per call. For
  many figures from one large table, subset it once with `pygt.select`.

## Chromosome names

- Matching is exact string equality on `chrom`. Numeric chrom columns are
  compared as strings.
- **Silent failure:** a region on a chromosome the table does not have
  draws an empty track with no error. When no row matches, the `chr`-toggled
  name (`chr2` ↔ `2`, `chrX` ↔ `X`) and mitochondrial aliases (`chrM` ↔ `MT`)
  are tried. Other mismatches still fail silently: Ensembl vs UCSC scaffold
  names, yeast `chrI` vs `chr1`.
- Check with `df.chrom.unique()` or `scripts/check_table.py`.

## Readers

```python
peaks = pygt.read_bed("peaks.narrowPeak")       # chrom start end name score strand ... (BED names)
bg = pygt.read_bed("cov.bedGraph", names=["chrom", "start", "end", "signal"])
bw = pygt.from_bigwig("cov.bw", region)          # needs pyBigWig; chrom start end signal
gtf = pygt.read_gtf("genes.gtf.gz")              # exon + CDS rows, 0-based
```

- `pygt.read_bed` names columns by BED position. A bedGraph read without
  `names=` gets its value column called `name`, so pass `names=`.
- `pygt.read_bed` skips leading `#` comments and UCSC `track`/`browser`
  header lines automatically without truncating `#` inside field values.
- `pygt.from_bigwig` matches `chr` prefixes, clamps `region.end` to the
  chromosome length, and accepts `n_bins=800, agg="max"` to use pyBigWig's
  C-level zoom pyramids (milliseconds over Mb windows instead of pulling 10^6
  raw intervals).
- Any DataFrame works: pymisha output, `pd.read_parquet`, moodspy
  positions, pyranges after `.df` and renaming
  (`Chromosome/Start/End` → pass `cols=("Chromosome", "Start", "End")`).
