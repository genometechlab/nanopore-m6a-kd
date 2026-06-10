#!/bin/bash
# =============================================================================
# downsample_modkit_fp.sbatch
# =============================================================================
# Two-stage SLURM workflow for coverage-normalized modification analysis.
#
# Stage 1 (preflight)  count reads in each input BAM, compute the
#                      95%-of-minimum target, write a manifest.
#
# Stage 2 (array)      per BAM: downsample, modkit sample-probs to derive
#                      per-base filter thresholds (floored at 0.70),
#                      modkit pileup with those thresholds, then IVT-based
#                      FP correction.
#
# Modes:    MODE=per_replicate   (6 BAMs)
#           MODE=cross_condition (3 BAMs)
# Stages:   STAGE=preflight | STAGE=array
#
# Example:
#   sbatch --export=ALL,MODE=per_replicate,STAGE=preflight \
#          --time=00:30:00 --cpus-per-task=8 --mem=8G \
#          downsample_modkit_fp.sbatch
#   # then, after manifest is written:
#   sbatch --export=ALL,MODE=per_replicate,STAGE=array \
#          --array=0-5 --time=08:00:00 --cpus-per-task=64 --mem=128G \
#          downsample_modkit_fp.sbatch
# =============================================================================

#SBATCH --job-name=downsample_modkit
#SBATCH --output=logs/downsample_%x_%A_%a.log
#SBATCH --partition=long

set -euo pipefail

# --- Env ---------------------------------------------------------------------
set +u
source ~/.bashrc
eval "$(mamba shell hook --shell bash)"
mamba activate bioinf_tools
set -u

# --- Validate mode + stage ---------------------------------------------------
: "${MODE:?Set MODE=per_replicate or MODE=cross_condition via --export}"
: "${STAGE:?Set STAGE=preflight or STAGE=array via --export}"
case "$MODE" in per_replicate|cross_condition) ;; *) echo "Bad MODE: $MODE" >&2; exit 2 ;; esac
case "$STAGE" in preflight|array) ;; *) echo "Bad STAGE: $STAGE" >&2; exit 2 ;; esac

# --- Tools and references ----------------------------------------------------
MODKIT=/projects/Genometechlab/andrew/process_pod5_scripts/tools/modkit/modkit
REFERENCE=/projects/Genometechlab/referenceFastaFiles/human/genome/GCA_000001405.15_GRCh38_no_alt_analysis_set.fa
IVT_ERROR_TABLE=/scratch/stein.an/NEW_FADIA_REPLICATES/gIVT/error_tables/GM12878_genomic_IVT_refmatch_9mer_all_threshold.dorado_1.0.tsv.gz
FP_CORRECTION_SCRIPT=/scratch/stein.an/NEW_FADIA_REPLICATES/gIVT/IVT_fp_correction.py

for tool in "$MODKIT" "$REFERENCE" "$IVT_ERROR_TABLE" "$FP_CORRECTION_SCRIPT"; do
    [[ -e "$tool" ]] || { echo "FATAL: required tool/file missing: $tool" >&2; exit 1; }
done

# --- Paths -------------------------------------------------------------------
ROOT=/scratch/stein.an/Final_Fadia_Analysis
OUT_BASE="$ROOT/downsampled/$MODE"
MANIFEST="$OUT_BASE/manifest.tsv"
mkdir -p "$OUT_BASE/bam" "$OUT_BASE/pileup" "$OUT_BASE/fp_corrected" \
         "$OUT_BASE/sample_probs" logs

# --- Input BAM lists ---------------------------------------------------------
declare -a INPUT_BAMS SHORT_NAMES
if [[ "$MODE" == "per_replicate" ]]; then
    INPUT_BAMS=(
      "/scratch/stein.an/NEW_FADIA_REPLICATES/CTRL/bam/CTRL_replicate1_dorado_1.4.0_8_mods_GCA_no_alt_sorted_filtered.bam"
      "/scratch/stein.an/NEW_FADIA_REPLICATES/CTRL/bam/04_28_26_CTRL_replicate2_dorado_1.4.0_8_mods_GRCh38_sorted_filtered.bam"
      "/scratch/stein.an/NEW_FADIA_REPLICATES/METTL3/bam/METTL3_replicate1_dorado_1.4.0_8_mods_gca_no_alt_sorted_filtered.bam"
      "/scratch/stein.an/NEW_FADIA_REPLICATES/METTL3/bam/04_28_26_METTL3.dorado_1.4.0.sup.8mod.moves.polya_gca.no.alt_sorted_filtered.bam"
      "/scratch/stein.an/NEW_FADIA_REPLICATES/METTL14/bam/METTL14_replicate1_dorado_1.4.0_8_mods_gca.no.alt_sorted_filtered.bam"
      "/scratch/stein.an/NEW_FADIA_REPLICATES/METTL14/bam/04_28_26_METTL14_replicate2_dorado_1.4.0_8_mods_gca.no.alt_sorted_filtered.bam"
    )
    SHORT_NAMES=(
      "ctrl_rep1_minion"     "ctrl_rep2_promethion"
      "mettl3_rep1_minion"   "mettl3_rep2_promethion"
      "mettl14_rep1_minion"  "mettl14_rep2_promethion"
    )
else
    INPUT_BAMS=(
      "/scratch/stein.an/NEW_FADIA_REPLICATES/CTRL/bam/CTRL_combined_dorado.1.4.0.8.mods_gca.no.alt_sorted_filtered.bam"
      "/scratch/stein.an/NEW_FADIA_REPLICATES/METTL3/bam/METTL3_combined_dorado.1.4.0.8.mods_gca.no.alt_sorted_filtered.bam"
      "/scratch/stein.an/NEW_FADIA_REPLICATES/METTL14/bam/METTL14_combined_dorado.1.4.0.8.mods_gca.no.alt_sorted_filtered.bam"
    )
    SHORT_NAMES=( "ctrl_merged" "mettl3_merged" "mettl14_merged" )
fi
for b in "${INPUT_BAMS[@]}"; do
    [[ -f "$b" ]] || { echo "MISSING INPUT BAM: $b" >&2; exit 1; }
done


# ============================================================================
# STAGE 1: PREFLIGHT
# ============================================================================
if [[ "$STAGE" == "preflight" ]]; then
    echo "[preflight] $MODE: counting reads in ${#INPUT_BAMS[@]} BAMs..."
    declare -a COUNTS
    for i in "${!INPUT_BAMS[@]}"; do
        n=$(samtools view -c -F 2308 -@ "$SLURM_CPUS_PER_TASK" "${INPUT_BAMS[$i]}")
        COUNTS[$i]="$n"
        echo "  $(basename "${INPUT_BAMS[$i]}"): $n primary mapped reads"
    done

    MIN_COUNT=$(printf "%s\n" "${COUNTS[@]}" | sort -n | head -1)
    TARGET=$(python3 -c "print(int(0.95 * $MIN_COUNT))")
    echo "[preflight] min=$MIN_COUNT, target (95%) = $TARGET"

    : > "$MANIFEST"
    for i in "${!INPUT_BAMS[@]}"; do
        n="${COUNTS[$i]}"
        FRAC=$(python3 -c "print(f'{$TARGET / $n:.6f}')")
        printf "%s\t%s\t%s\t%s\t%s\n" \
            "${SHORT_NAMES[$i]}" "${INPUT_BAMS[$i]}" "$n" "$TARGET" "$FRAC" \
            >> "$MANIFEST"
    done

    echo "[preflight] manifest:"
    column -t -s$'\t' "$MANIFEST"
    echo ""
    echo "[preflight] Submit stage 2 with:"
    echo "  sbatch --export=ALL,MODE=$MODE,STAGE=array \\"
    echo "         --array=0-$((${#INPUT_BAMS[@]} - 1)) \\"
    echo "         --time=08:00:00 --cpus-per-task=64 --mem=128G \\"
    echo "         $(basename "$0")"
    exit 0
fi


# ============================================================================
# STAGE 2: ARRAY TASK (one BAM per task)
# ============================================================================
[[ -n "${SLURM_ARRAY_TASK_ID:-}" ]] || { echo "STAGE=array requires --array" >&2; exit 1; }
[[ -f "$MANIFEST" ]] || { echo "Manifest not found: $MANIFEST" >&2; exit 1; }

LINE=$((SLURM_ARRAY_TASK_ID + 1))
IFS=$'\t' read -r SHORT_NAME INPUT_BAM INPUT_COUNT TARGET FRAC < <(sed -n "${LINE}p" "$MANIFEST")
[[ -n "$SHORT_NAME" ]] || { echo "Manifest line $LINE empty" >&2; exit 1; }

echo "[$(date)] task=$SLURM_ARRAY_TASK_ID  name=$SHORT_NAME"
echo "  input=$INPUT_BAM"
echo "  input_count=$INPUT_COUNT  target=$TARGET  fraction=$FRAC"

N_THREADS=$SLURM_CPUS_PER_TASK
N_IO_THREADS=$(( N_THREADS / 4 ))
[[ $N_IO_THREADS -lt 1 ]] && N_IO_THREADS=1

DOWN_BAM="$OUT_BASE/bam/${SHORT_NAME}.downsampled.bam"
SP_DIR="$OUT_BASE/sample_probs/${SHORT_NAME}"
SP_THRESHOLDS="$SP_DIR/thresholds.tsv"
THRESHOLDS_DERIVED="$OUT_BASE/sample_probs/${SHORT_NAME}.thresholds_used.tsv"
PILEUP_BED="$OUT_BASE/pileup/${SHORT_NAME}.pileup.bed"
PILEUP_LOG="$OUT_BASE/pileup/${SHORT_NAME}.pileup.log"
FP_BED="$OUT_BASE/fp_corrected/${SHORT_NAME}.pileup.fp.bed"


# --- 1. Downsample with samtools view -s, sort, verify ----------------------
# Compute total SLURM memory budget in MB (for samtools sort -m).
# SLURM_MEM_PER_NODE is in MB when --mem is specified; fall back to 128 GB.
SLURM_MEM_MB="${SLURM_MEM_PER_NODE:-131072}"

if [[ ! -s "$DOWN_BAM" ]]; then
    echo "[1/4] downsampling..."
    # samtools view -s SEED.FRACTION: integer part is seed, fractional part is
    # keep probability. Encoding 42 + FRAC into the required format here.
    SEED_FRAC=$(python3 -c "print(f'42.{int(round(($FRAC) * 1e6)):06d}')")
    echo "  samtools view -s $SEED_FRAC"

    # samtools sort temp dir: this cluster has TMP_DISK=0 on every node, so
    # the default $TMPDIR points at a tiny system tmpfs that fills up during
    # merge of a multi-GB BAM. Explicitly point sort's temp files at our
    # output directory on the project filesystem.
    SORT_TMP="${OUT_BASE}/bam/sort_tmp.${SHORT_NAME}"
    rm -rf "$SORT_TMP"
    mkdir -p "$SORT_TMP"

    # Per-thread sort memory: reserve ~16 GB for everything else, divide
    # the rest across threads. Total: N_THREADS * SORT_MEM_PER_THREAD.
    SORT_MEM_PER_THREAD=$(python3 -c "
mb = $SLURM_MEM_MB
reserve = 16 * 1024
per = max(512, (mb - reserve) // $N_THREADS)
print(f'{per}M')")
    echo "  sort tmp=$SORT_TMP, mem/thread=$SORT_MEM_PER_THREAD"

    # Capture exit codes from each side of the pipe so we know which failed.
    set +e
    samtools view -bh -@ "$N_THREADS" -s "$SEED_FRAC" "$INPUT_BAM" \
        | samtools sort -@ "$N_THREADS" \
                        -m "$SORT_MEM_PER_THREAD" \
                        -T "$SORT_TMP/sort" \
                        -o "$DOWN_BAM" -
    PIPE_CODES=("${PIPESTATUS[@]}")
    set -e
    rm -rf "$SORT_TMP"

    if [[ "${PIPE_CODES[0]}" -ne 0 || "${PIPE_CODES[1]}" -ne 0 ]]; then
        echo "  ERROR: pipe exit codes: view=${PIPE_CODES[0]} sort=${PIPE_CODES[1]}" >&2
        rm -f "$DOWN_BAM"
        exit 1
    fi

    # quickcheck verifies the BGZF EOF marker + header. Catches truncation.
    if ! samtools quickcheck "$DOWN_BAM"; then
        echo "  ERROR: $DOWN_BAM failed samtools quickcheck (truncated or corrupt)" >&2
        rm -f "$DOWN_BAM"
        exit 1
    fi

    echo "  pipe completed and quickcheck passed, indexing..."
    if ! samtools index -@ "$N_THREADS" "$DOWN_BAM"; then
        echo "  BAI index failed, trying CSI..." >&2
        samtools index -c -@ "$N_THREADS" "$DOWN_BAM"
    fi

    n=$(samtools view -c -F 2308 -@ "$N_THREADS" "$DOWN_BAM")
    diff_pct=$(python3 -c "print(f'{abs($n - $TARGET) / $TARGET * 100:.2f}')")
    echo "  downsampled to $n reads (target $TARGET, diff ${diff_pct}%)"
else
    # Even on the skip path, verify the pre-existing BAM is intact.
    if ! samtools quickcheck "$DOWN_BAM"; then
        echo "  ERROR: pre-existing $DOWN_BAM is corrupt; delete it and rerun" >&2
        exit 1
    fi
    echo "[1/4] skip - $DOWN_BAM exists and passes quickcheck"
fi


# --- 2. modkit modbam sample-probs to derive per-base filter thresholds ------
if [[ ! -s "$SP_THRESHOLDS" ]]; then
    echo "[2/4] modkit modbam sample-probs (deriving per-base thresholds)..."
    mkdir -p "$SP_DIR"
    "$MODKIT" modbam sample-probs \
        --sampling-frac 0.10 \
        --seed 42 \
        --threads "$N_THREADS" \
        --io-threads "$N_IO_THREADS" \
        --percentiles 10 \
        -o "$SP_DIR" \
        --force \
        "$DOWN_BAM"

    if [[ ! -s "$SP_THRESHOLDS" ]]; then
        echo "FATAL: sample-probs did not produce $SP_THRESHOLDS" >&2
        echo "Contents of $SP_DIR:" >&2
        ls -la "$SP_DIR" >&2 || true
        exit 1
    fi
else
    echo "[2/4] skip - $SP_THRESHOLDS exists"
fi

# Parse the thresholds.tsv. Newer modkit versions added a `mod_qual` column;
# we accept any header that contains base/percentile/threshold and ignore
# anything else. File is whitespace-separated (not necessarily tab).
python3 - "$SP_THRESHOLDS" "$THRESHOLDS_DERIVED" <<'PY'
import sys

sp_path, out_path = sys.argv[1], sys.argv[2]
FLOOR = 0.70

with open(sp_path) as f:
    raw_rows = [line.rstrip("\n") for line in f if line.strip()]

if not raw_rows:
    print(f"FATAL: {sp_path} is empty", file=sys.stderr)
    sys.exit(1)

# Whitespace-split each row (handles tab- or space-separated).
header = raw_rows[0].split()
data = [r.split() for r in raw_rows[1:]]

required = {"base", "percentile", "threshold"}
missing = required - set(header)
if missing:
    print(f"FATAL: thresholds.tsv missing required columns {missing}", file=sys.stderr)
    print(f"  header parsed as: {header!r}", file=sys.stderr)
    sys.exit(1)

# Column index map. Any extra columns (e.g. mod_qual) are ignored.
idx = {col: header.index(col) for col in required}

thresholds = {}
for r in data:
    if len(r) < len(header):
        continue
    base = r[idx["base"]]
    pct  = r[idx["percentile"]]
    val  = r[idx["threshold"]]
    if pct != "10" or base not in "ACGT":
        continue
    raw = float(val)
    thresholds[base] = (raw, max(raw, FLOOR))

missing_bases = [b for b in "ACGT" if b not in thresholds]
if missing_bases:
    print(f"FATAL: no percentile=10 rows for bases: {missing_bases}", file=sys.stderr)
    sys.exit(1)

# Write the audit file.
with open(out_path, "w") as f:
    f.write("base\traw_p10\tused\tfloored\n")
    for b in "ACGT":
        raw, used = thresholds[b]
        f.write(f"{b}\t{raw:.7f}\t{used:.7f}\t{'yes' if used > raw else 'no'}\n")

# stdout: the threshold args to feed back to bash.
print(' '.join(f"{b}:{thresholds[b][1]:.7f}" for b in "ACGT"))
PY

# Re-derive the threshold string (same parser, idempotent).
THRESHOLD_ARGS=$(python3 - "$SP_THRESHOLDS" <<'PY'
import sys
FLOOR = 0.70
with open(sys.argv[1]) as f:
    raw_rows = [line.rstrip("\n") for line in f if line.strip()]
header = raw_rows[0].split()
data = [r.split() for r in raw_rows[1:]]
idx = {col: header.index(col) for col in ("base", "percentile", "threshold")}
th = {}
for r in data:
    if len(r) < len(header):
        continue
    base, pct, val = r[idx["base"]], r[idx["percentile"]], r[idx["threshold"]]
    if pct != "10" or base not in "ACGT":
        continue
    th[base] = max(float(val), FLOOR)
print(' '.join(f"{b}:{th[b]:.7f}" for b in "ACGT"))
PY
)
echo "  filter thresholds (floored at 0.70): $THRESHOLD_ARGS"


# --- 3. modkit pileup --------------------------------------------------------
if [[ ! -s "$PILEUP_BED" ]]; then
    echo "[3/4] modkit pileup..."
    # Expand "A:0.7 C:0.8 G:0.9 T:0.7" into separate --filter-threshold args.
    # shellcheck disable=SC2206
    FILTER_FLAGS=()
    for pair in $THRESHOLD_ARGS; do
        FILTER_FLAGS+=( --filter-threshold "$pair" )
    done

    "$MODKIT" pileup \
        --sampling-frac 0.10 \
        --seed 42 \
        --threads "$N_THREADS" \
        --io-threads "$N_IO_THREADS" \
        "${FILTER_FLAGS[@]}" \
        --reference "$REFERENCE" \
        --preload-references \
        --log-filepath "$PILEUP_LOG" \
        "$DOWN_BAM" "$PILEUP_BED"
    n=$(wc -l < "$PILEUP_BED")
    echo "  pileup wrote $n lines"
else
    echo "[3/4] skip - $PILEUP_BED exists"
fi


# --- 4. IVT FP correction ----------------------------------------------------
if [[ ! -s "$FP_BED" ]]; then
    echo "[4/4] IVT FP correction..."
    python "$FP_CORRECTION_SCRIPT" \
        --modkit "$PILEUP_BED" \
        --errortable "$IVT_ERROR_TABLE" \
        --reference "$REFERENCE" \
        --valid_only \
        --filter_kmer \
        --filter_mismatch \
        --outpath "$FP_BED"
    n=$(wc -l < "$FP_BED")
    echo "  FP-corrected wrote $n lines"
else
    echo "[4/4] skip - $FP_BED exists"
fi

echo "[$(date)] DONE  $SHORT_NAME  ->  $FP_BED"