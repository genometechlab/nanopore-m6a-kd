"""
config.py — shared paths and constants for the m6A KD analysis pipeline.

All other notebooks/scripts import from here so paths only live in one place.
Edit ROOT and the per-condition file names; everything else falls out.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Filesystem layout
# ---------------------------------------------------------------------------

# Base of the analysis tree. Override this if you move things around.
ROOT = Path("/scratch/stein.an/Final_Fadia_Analysis")

# Reference data (genome FASTA, GENCODE GTF, IVT 9-mer table)
REFERENCE_FA = Path(
    "/projects/Genometechlab/referenceFastaFiles/human/genome/"
    "GCA_000001405.15_GRCh38_no_alt_analysis_set.fa"
)
GENCODE_GTF = Path(
    "/projects/Genometechlab/referenceFastaFiles/human/gencode/gencode.v47.annotation.gtf"
)
IVT_TABLE = Path(
    "/projects/Genometechlab/stuart/whole_genome_ivt/tables/"
    "GM12878_genomic_IVT_refmatch_9mer_all_threshold.tsv"
)

# Where intermediate and output artifacts live
FASTQ_DIR = ROOT / "fastq"
BAM_DIR = ROOT / "bam"
PILEUP_DIR = ROOT / "Dorado_1.4.0_Bed_Files"
FP_DIR = ROOT / "Dorado_1.4.0_Bed_Files"
ANNOTATED_DIR = ROOT / "annotated_files"
PROCESSED_DIR = ROOT / "processed_files"   # parquet outputs from notebook 02
PLOTS_DIR = ROOT / "plots"

for d in (FASTQ_DIR, BAM_DIR, PILEUP_DIR, FP_DIR, ANNOTATED_DIR, PROCESSED_DIR, PLOTS_DIR):
    d.mkdir(parents=True, exist_ok=True)

# Three-color palette for condition-discriminating plots.
COLORS_BY_CONDITION = {
    'ctrl':    '#14a44a',
    'mettl3':  '#3a5e8c',
    'mettl14': '#541a52',
}
# ---------------------------------------------------------------------------
# Per-condition inputs
# ---------------------------------------------------------------------------

CONDITIONS = {
    "ctrl": {
        "label": "CTRL",
        "raw_bam": Path(
            "CTRL_combined_dorado.1.4.0.8.mods_gca.no.alt_sorted"
        ),
        "stem": "CTRL_combined_dorado.1.4.0.8.mods_gca.no.alt_sorted",
    },
    "mettl3": {
        "label": "METTL3 KD",
        "raw_bam": Path(
            "METTL3_combined_dorado.1.4.0.8.mods_gca.no.alt_sorted"
        ),
        "stem": "METTL3_combined_dorado.1.4.0.8.mods_gca.no.alt_sorted",
    },
    "mettl14": {
        "label": "METTL14 KD",
        "raw_bam": Path(
            "METTL14_combined_dorado.1.4.0.8.mods_gca.no.alt_sorted"
        ),
        "stem": "METTL14_combined_dorado.1.4.0.8.mods_gca.no.alt_sorte",
    },
}

TARGET_READS = 3_600_000

# ---------------------------------------------------------------------------
# Filtering thresholds (centralised so every figure agrees)
# ---------------------------------------------------------------------------

MIN_COVERAGE = 20            # minimum modkit `score` (= n_valid_cov capped at 1000)
MIN_MOD_PERCENT = 20.0       # minimum (FP-corrected) modification percentage
MIN_GAP_BP = 5               # co-occurrence: minimum spacing between modifications

# DRACH consensus (DNA alphabet, since pysam returns reference base-T not U)
DRACH_REGEX = "[AGT][AG]AC[ACT]"
GGACU_KMER = "GGACT"

# Modification code mapping. These are the codes that come out of dorado /
# modkit for RNA004; the integer codes are MM/ML tag identifiers.
MOD_MAPPING = {
    "a": "m6A",
    "17596": "Inosine",
    "17802": "Pseudouridine",
    "m": "m5C",
}

# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

STYLE_SHEET = "/home/stein.an/.config/matplotlib/stylelib/m6a_kd_paper_theme.mplstyle"


def apply_style() -> None:
    """Load the m6a_kd paper style sheet plus paper-wide rcParams overrides.

    The rcParams set here are values we want enforced even if the style
    sheet doesn't carry them (legend font in particular — Illustrator's
    font substitution mangles non-Arial fonts on import).
    """
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    style_path = Path.home() / '.config/matplotlib/stylelib/m6a_kd_paper_theme.mplstyle'
    if not style_path.exists():
        raise FileNotFoundError(
            f'Style sheet missing: {style_path}\n'
            'Install it before running figure notebooks.'
        )
    plt.style.use(str(style_path))

    # Paper-wide overrides applied AFTER the style sheet so they win on conflict.
    mpl.rcParams.update({
        'font.family':     'Arial',
        'legend.fontsize':  9,
        'legend.title_fontsize': 9,
    })


# ---------------------------------------------------------------------------
# Output schema (what notebook 02 writes to PROCESSED_DIR)
# ---------------------------------------------------------------------------

# Pileup BED columns after rename_bed_columns() in notebook 02
BED_COLUMNS = [
    "chrom", "start", "end", "mod", "score", "strand",
    "thick_start", "thick_end", "color",
    "n_valid_cov", "mod_percent",
    "n_mod", "n_canon", "n_other_mod",
    "n_delete", "n_fail", "n_diff", "n_no_call",
    "fp_adjusted_mod_percent",
]


def rename_bed_columns(df):
    """Pandas pileup DataFrame -> rename 0..18 to BED_COLUMNS in place.

    Returns the same DataFrame (so it composes in chains). Asserts that the
    column count is exactly 19 — earlier code silently mis-renamed truncated
    BEDs.
    """
    if df.shape[1] != len(BED_COLUMNS):
        raise ValueError(
            f"expected {len(BED_COLUMNS)} columns (FP-corrected modkit BED), "
            f"got {df.shape[1]}. Check that the FP-correction step ran and the "
            "input file is the FP-corrected variant."
        )
    df.columns = BED_COLUMNS
    return df
