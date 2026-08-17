"""
config.py — shared paths, constants and loaders for the m6A KD analysis.
"""

from __future__ import annotations

from pathlib import Path

# "full" for all reads, or a downsample tag like "down3.6M". Appears in every
# derived filename so a full-depth and a downsampled file can never collide.
DEPTH = "full"

ROOT = Path("</path/to/your/analysis/root>")

REFERENCE_FA = Path("</path/to/GCA_000001405.15_GRCh38_no_alt_analysis_set.fa>")
GENCODE_GTF = Path("</path/to/gencode.v47.annotation.gtf>")

# From https://github.com/genometechlab/gIVT
GIVT_COMMIT = "cc9e0109cb9846fb56741874eb80716d17028d0e"
FP_CORRECTION_SCRIPT = Path("</path/to/gIVT/IVT_fp_correction.py>")
IVT_ERROR_TABLE = Path(
    "</path/to/gIVT/error_tables/"
    "GM12878_genomic_IVT_refmatch_9mer_all_threshold.dorado_1.0.tsv.gz>"
)

ANNOTATOR_SCRIPT = Path("</path/to/this/repo/Annotate_with_Gencode.py>")
DOWNSAMPLE_SCRIPT = Path("</path/to/this/repo/downsample_fastq.py>")
SEQ_STATS_SCRIPT = Path("</path/to/this/repo/seq_stats.py>")

STYLE_SHEET = Path("</path/to/this/repo/m6a_kd_paper_theme.mplstyle>")

# One aligned+filtered BAM per condition.
CONDITIONS = {
    "ctrl": {
        "label": "CTRL",
        "bam": Path("</path/to/CTRL_combined_sorted_filtered.bam>"),
    },
    "mettl3": {
        "label": "METTL3 KD",
        "bam": Path("</path/to/METTL3_combined_sorted_filtered.bam>"),
    },
    "mettl14": {
        "label": "METTL14 KD",
        "bam": Path("</path/to/METTL14_combined_sorted_filtered.bam>"),
    },
}


# Derived directories
FASTQ_DIR = ROOT / "fastq"
BAM_DIR = ROOT / "bam"
PILEUP_DIR = ROOT / "pileup"          # raw modkit output
FP_DIR = ROOT / "fp_corrected"        # after IVT_fp_correction.py
ANNOTATED_DIR = ROOT / "annotated"
PROCESSED_DIR = ROOT / "processed"    # parquet outputs
PLOTS_DIR = ROOT / "plots"
TABLES_DIR = ROOT / "tables"

ALL_DIRS = (
    FASTQ_DIR, BAM_DIR, PILEUP_DIR, FP_DIR,
    ANNOTATED_DIR, PROCESSED_DIR, PLOTS_DIR, TABLES_DIR,
)


def ensure_dirs() -> None:
    """Create the output directories. Call explicitly; importing config does
    not touch the filesystem."""
    for d in ALL_DIRS:
        d.mkdir(parents=True, exist_ok=True)



# Filename scheme
def stem(key: str) -> str:
    """Canonical per-condition stem, e.g. 'ctrl_full'."""
    if key not in CONDITIONS:
        raise KeyError(f"unknown condition {key!r}; expected one of {list(CONDITIONS)}")
    return f"{key}_{DEPTH}"


def fastq_path(key: str) -> Path:
    return FASTQ_DIR / f"{stem(key)}.fastq.gz"


def downsampled_fastq_path(key: str) -> Path:
    return FASTQ_DIR / f"{stem(key)}.downsampled.fastq.gz"


def bam_path(key: str) -> Path:
    return BAM_DIR / f"{stem(key)}.filtered.bam"


def pileup_path(key: str) -> Path:
    return PILEUP_DIR / f"{stem(key)}.pileup.bed"


def fp_path(key: str) -> Path:
    return FP_DIR / f"{stem(key)}.pileup.fp.bed"


def annotated_path(key: str) -> Path:
    """
    Where Annotate_with_Gencode.py writes its output for this condition.
    """
    return ANNOTATED_DIR / f"{fp_path(key).stem}.annotated.tsv"


def processed_path(name: str) -> Path:
    """Parquet in PROCESSED_DIR, stamped with depth."""
    return PROCESSED_DIR / f"{name}_{DEPTH}.parquet"


def plot_path(fig_id: str, name: str, ext: str = "pdf") -> Path:
    """Figure file stamped with the manuscript figure it belongs to.

    plot_path('S05C-H', 'delta_hist_drach') ->
        S05C-H_delta_hist_drach_full.pdf
    """
    return PLOTS_DIR / f"{fig_id}_{name}_{DEPTH}.{ext}"


def table_path(name: str, ext: str = "csv") -> Path:
    return TABLES_DIR / f"{name}_{DEPTH}.{ext}"



# Pipeline parameters
TARGET_READS = 3_600_000     # downsample target; only used when DEPTH != "full"

MODKIT_FILTER_THRESHOLD = 0.7

# Flags for IVT_fp_correction.py. Defined once so every caller agrees
FP_CORRECTION_FLAGS = ["--valid_only", "--filter_kmer", "--filter_mismatch"]

# Filtering thresholds
MIN_COVERAGE = 20            # modkit `score` (= n_valid_cov)
MIN_MOD_PERCENT = 20.0       # FP-adjusted modification percentage

# Co-occurrence isolation. A site is excluded when another modification lies
# within MIN_GAP_BP inclusive on either side, i.e. an 11-nt window for a value
# of 5. 
MIN_GAP_BP = 5


# Motifs and modification codes
# DNA alphabet
DRACH_REGEX = "[AGT][AG]AC[ACT]"
GGACU_KMER = "GGACT"

# Modification codes analysed in this paper.
MOD_MAPPING = {
    "a": "m6A",
    "m": "m5C",
    "17596": "Inosine",
    "17802": "Pseudouridine",
}

EXCLUDED_MOD_CODES = ("19227", "19228", "19229", "69426")

def mod_label(code) -> str:
    """Display name for a modification code. Excluded codes are named rather
    than reported as unknown."""
    code = str(code)
    if code in MOD_MAPPING:
        return MOD_MAPPING[code]
    if code in EXCLUDED_MOD_CODES:
        return f"excluded ({code})"
    return f"unrecognised ({code})"



# bedMethyl schema


# 18 modkit pileup columns plus the FP-adjusted percentage appended by
# IVT_fp_correction.py as the 19th.
BED_COLUMNS = [
    "chrom", "start", "end", "mod", "score", "strand",
    "thick_start", "thick_end", "color",
    "n_valid_cov", "mod_percent",
    "n_mod", "n_canon", "n_other_mod",
    "n_delete", "n_fail", "n_diff", "n_no_call",
    "fp_adjusted_mod_percent",
]

MODKIT_N_COLUMNS = 18
BED_N_COLUMNS = len(BED_COLUMNS)


def bed_dtypes():
    """
    Positional dtypes for BED_COLUMNS.
    """
    import polars as pl

    return [
        pl.String,   # chrom
        pl.Int64,    # start
        pl.Int64,    # end
        pl.String,   # mod
        pl.Int64,    # score
        pl.String,   # strand
        pl.Int64,    # thick_start
        pl.Int64,    # thick_end
        pl.String,   # color
        pl.Int64,    # n_valid_cov
        pl.Float64,  # mod_percent
        pl.Int64,    # n_mod
        pl.Int64,    # n_canon
        pl.Int64,    # n_other_mod
        pl.Int64,    # n_delete
        pl.Int64,    # n_fail
        pl.Int64,    # n_diff
        pl.Int64,    # n_no_call
        pl.Float64,  # fp_adjusted_mod_percent
    ]


def bed_column_count(path) -> int:
    """Tab-separated field count on the first non-comment line."""
    with open(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                return len(line.rstrip("\n").split("\t"))
    raise ValueError(f"{path}: empty or all comments")


def scan_bed(path, mod: str | None = None, min_coverage: int | None = None,
             min_mod_percent: float | None = None):
    """Lazily scan an FP-corrected bedMethyl, with optional filters pushed
    into the scan.

    Raises on a file that lacks the FP-corrected column instead of loading it
    with shifted names or silently filling nulls. Both of those have happened
    in this project.
    """
    import polars as pl

    n = bed_column_count(path)
    if n == MODKIT_N_COLUMNS:
        raise ValueError(
            f"{path}: {n} columns, so this is a raw modkit pileup with no "
            f"FP-adjusted column. Run IVT_fp_correction.py on it first."
        )
    if n != BED_N_COLUMNS:
        raise ValueError(
            f"{path}: expected {BED_N_COLUMNS} columns, found {n}."
        )

    lf = pl.scan_csv(
        path,
        separator="\t",
        has_header=False,
        new_columns=BED_COLUMNS,
        schema_overrides=bed_dtypes(),
    )
    if mod is not None:
        lf = lf.filter(pl.col("mod") == mod)
    if min_coverage is not None:
        lf = lf.filter(pl.col("score") >= min_coverage)
    if min_mod_percent is not None:
        lf = lf.filter(pl.col("fp_adjusted_mod_percent") >= min_mod_percent)
    return lf



# Plotting
COLORS_BY_CONDITION = {
    "ctrl": "#14a44a",
    "mettl3": "#3a5e8c",
    "mettl14": "#541a52",
}

COLORS_BY_MOD = {
    "m6A": "#3a6fb0",
    "m5C": "#d878a4",
    "Pseudouridine": "#e58c3a",
    "Inosine": "#3aa073",
}


def apply_style() -> None:
    """
    Load the paper style sheet.
    """
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    if not STYLE_SHEET.exists():
        raise FileNotFoundError(
            f"style sheet missing: {STYLE_SHEET}\n"
            "Set STYLE_SHEET in config.py before running figure notebooks."
        )
    plt.style.use(str(STYLE_SHEET))

    # Applied after the style sheet so they win on conflict.
    mpl.rcParams.update({
        "font.family": "Arial",
        "legend.fontsize": 9,
        "legend.title_fontsize": 9,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })