#!/bin/bash

# downsample_modkit_fp.sbatch
# Coverage-normalised modification calling, in two stages.
#
#   STAGE=preflight  count reads per BAM, compute the 95%-of-minimum target,
#                    write a manifest (including the depth tag used in every
#                    output filename).
#   STAGE=array      per BAM: downsample, derive per-base filter thresholds,
#                    modkit pileup, IVT false-positive correction.
#
#   MODE=per_replicate   (6 BAMs)
#   MODE=cross_condition (3 BAMs)
#
# Reference paths, the IVT error table, the FP-correction script and its flags
# are read from config.py.
#
# mkdir -p logs before submitting; --output cannot create its own directory.
#
# Example:
#   sbatch --export=ALL,MODE=cross_condition,STAGE=preflight \
#          --time=00:30:00 --cpus-per-task=8 --mem=8G \
#          downsample_modkit_fp.sbatch
#   sbatch --export=ALL,MODE=cross_condition,STAGE=array --array=0-2 \
#          --time=08:00:00 --cpus-per-task=64 --mem=128G \
#          downsample_modkit_fp.sbatch


#SBATCH --job-name=downsample_modkit
#SBATCH --output=logs/downsample_%x_%A_%a.log
#SBATCH --partition=long

set -euo pipefail

# Env
set +u
source ~/.bashrc
eval "$(mamba shell hook --shell bash)"
mamba activate bioinf_tools
set -u

# Validate mode + stage
: "${MODE:?Set MODE=per_replicate or MODE=cross_condition via --export}"
: "${STAGE:?Set STAGE=preflight or STAGE=array via --export}"
case "$MODE" in per_replicate|cross_condition) ;; *) echo "Bad MODE: $MODE" >&2; exit 2 ;; esac
case "$STAGE" in preflight|array) ;; *) echo "Bad STAGE: $STAGE" >&2; exit 2 ;; esac

# Read shared settings from config.py
# Single python invocation emitting shell assignments, so no path or flag is
# typed twice across the repository.
REPO_DIR="${REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
CONFIG_ENV="$(mktemp)"
trap 'rm -f "$CONFIG_ENV"' EXIT

python3 - "$REPO_DIR" > "$CONFIG_ENV" <<'PY'
import shlex, sys
sys.path.insert(0, sys.argv[1])
import config

def emit(name, value):
    print(f"{name}={shlex.quote(str(value))}")

emit("REFERENCE", config.REFERENCE_FA)
emit("IVT_ERROR_TABLE", config.IVT_ERROR_TABLE)
emit("FP_CORRECTION_SCRIPT", config.FP_CORRECTION_SCRIPT)
emit("ANALYSIS_ROOT", config.ROOT)
emit("FP_FLAGS", " ".join(config.FP_CORRECTION_FLAGS))
PY

# shellcheck disable=SC1090
source "$CONFIG_ENV"
MODKIT="${MODKIT:-/projects/Genometechlab/andrew/process_pod5_scripts/tools/modkit/modkit}"

for required in "$MODKIT" "$REFERENCE" "$IVT_ERROR_TABLE" "$FP_CORRECTION_SCRIPT"; do
    [[ -e "$required" ]] || { echo "FATAL: missing: $required" >&2; exit 1; }
done

# Paths
OUT_BASE="$ANALYSIS_ROOT/downsampled/$MODE"
MANIFEST="$OUT_BASE/manifest.tsv"
mkdir -p "$OUT_BASE/bam" "$OUT_BASE/pileup" "$OUT_BASE/fp_corrected" \
         "$OUT_BASE/sample_probs" logs

# Input BAM lists
declare -a INPUT_BAMS SHORT_NAMES
if [[ "$MODE" == "per_replicate" ]]; then
    INPUT_BAMS=(
      "</path/to/CTRL_replicate1_minion_sorted_filtered.bam>"
      "</path/to/CTRL_replicate2_promethion_sorted_filtered.bam>"
      "</path/to/METTL3_replicate1_minion_sorted_filtered.bam>"
      "</path/to/METTL3_replicate2_promethion_sorted_filtered.bam>"
      "</path/to/METTL14_replicate1_minion_sorted_filtered.bam>"
      "</path/to/METTL14_replicate2_promethion_sorted_filtered.bam>"
    )
    SHORT_NAMES=(
      "ctrl_rep1_minion"     "ctrl_rep2_promethion"
      "mettl3_rep1_minion"   "mettl3_rep2_promethion"
      "mettl14_rep1_minion"  "mettl14_rep2_promethion"
    )
else
    INPUT_BAMS=(
      "</path/to/CTRL_combined_sorted_filtered.bam>"
      "</path/to/METTL3_combined_sorted_filtered.bam>"
      "</path/to/METTL14_combined_sorted_filtered.bam>"
    )
    SHORT_NAMES=( "ctrl" "mettl3" "mettl14" )
fi
for b in "${INPUT_BAMS[@]}"; do
    [[ -f "$b" ]] || { echo "MISSING INPUT BAM: $b" >&2; exit 1; }
done



# STAGE 1: PREFLIGHT
if [[ "$STAGE" == "preflight" ]]; then
    echo "[preflight] $MODE: counting reads in ${#INPUT_BAMS[@]} BAMs"
    declare -a COUNTS
    for i in "${!INPUT_BAMS[@]}"; do
        n=$(samtools view -c -F 2308 -@ "$SLURM_CPUS_PER_TASK" "${INPUT_BAMS[$i]}")
        COUNTS[$i]="$n"
        echo "  $(basename "${INPUT_BAMS[$i]}"): $n primary mapped reads"
    done

    MIN_COUNT=$(printf "%s\n" "${COUNTS[@]}" | sort -n | head -1)
    read -r TARGET DEPTH_TAG < <(python3 -c "
target = int(0.95 * $MIN_COUNT)
print(target, f'down{target/1e6:.1f}M')")
    echo "[preflight] min=$MIN_COUNT  target=$TARGET  depth tag=$DEPTH_TAG"

    # DEPTH_TAG goes in the manifest so the array stage cannot derive a
    # different one. It must match DEPTH in config.py for the notebooks to
    # find these files.
    : > "$MANIFEST"
    for i in "${!INPUT_BAMS[@]}"; do
        n="${COUNTS[$i]}"
        FRAC=$(python3 -c "print(f'{$TARGET / $n:.6f}')")
        printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
            "${SHORT_NAMES[$i]}" "${INPUT_BAMS[$i]}" "$n" "$TARGET" "$FRAC" "$DEPTH_TAG" \
            >> "$MANIFEST"
    done

    echo "[preflight] manifest:"
    column -t -s$'\t' "$MANIFEST"
    echo
    echo "[preflight] set DEPTH = \"$DEPTH_TAG\" in config.py, then submit:"
    echo "  sbatch --export=ALL,MODE=$MODE,STAGE=array \\"
    echo "         --array=0-$((${#INPUT_BAMS[@]} - 1)) \\"
    echo "         --time=08:00:00 --cpus-per-task=64 --mem=128G \\"
    echo "         $(basename "${BASH_SOURCE[0]}")"
    exit 0
fi



# STAGE 2: ARRAY TASK (one BAM per task)
[[ -n "${SLURM_ARRAY_TASK_ID:-}" ]] || { echo "STAGE=array requires --array" >&2; exit 1; }
[[ -f "$MANIFEST" ]] || { echo "Manifest not found: $MANIFEST" >&2; exit 1; }

LINE=$((SLURM_ARRAY_TASK_ID + 1))
IFS=$'\t' read -r SHORT_NAME INPUT_BAM INPUT_COUNT TARGET FRAC DEPTH_TAG \
    < <(sed -n "${LINE}p" "$MANIFEST")
[[ -n "${DEPTH_TAG:-}" ]] || { echo "Manifest line $LINE malformed" >&2; exit 1; }

echo "[$(date)] task=$SLURM_ARRAY_TASK_ID  name=$SHORT_NAME  depth=$DEPTH_TAG"
echo "  input=$INPUT_BAM"
echo "  input_count=$INPUT_COUNT  target=$TARGET  fraction=$FRAC"

N_THREADS=$SLURM_CPUS_PER_TASK
N_IO_THREADS=$(( N_THREADS / 4 ))
[[ $N_IO_THREADS -lt 1 ]] && N_IO_THREADS=1

# Filenames carry the depth tag so a downsampled file can never be mistaken
# for a full-depth one, which has happened.
STEM="${SHORT_NAME}_${DEPTH_TAG}"
DOWN_BAM="$OUT_BASE/bam/${STEM}.bam"
SP_DIR="$OUT_BASE/sample_probs/${STEM}"
SP_THRESHOLDS="$SP_DIR/thresholds.tsv"
THRESHOLDS_AUDIT="$OUT_BASE/sample_probs/${STEM}.thresholds_used.tsv"
PILEUP_BED="$OUT_BASE/pileup/${STEM}.pileup.bed"
PILEUP_LOG="$OUT_BASE/pileup/${STEM}.pileup.log"
FP_BED="$OUT_BASE/fp_corrected/${STEM}.pileup.fp.bed"


# Downsample, sort, verify
SLURM_MEM_MB="${SLURM_MEM_PER_NODE:-131072}"

if [[ ! -s "$DOWN_BAM" ]]; then
    echo "[1/4] downsampling"

    # samtools view -s SEED.FRACTION: integer part is the seed, fractional
    # part the keep probability. A FRAC of 1.0 would produce seven fractional
    # digits and be misread as 0.1, so refuse it rather than silently
    # over-downsampling tenfold.
    awk -v f="$FRAC" 'BEGIN { exit !(f > 0 && f < 1) }' \
        || { echo "FATAL: FRAC=$FRAC must be in (0,1)" >&2; exit 1; }
    SEED_FRAC=$(python3 -c "print(f'42.{int(round($FRAC * 1e6)):06d}')")
    echo "  samtools view -s $SEED_FRAC"

    # This cluster reports TMP_DISK=0, so the default TMPDIR is a small tmpfs
    # that fills during the sort merge. Point sort at the project filesystem.
    SORT_TMP="$OUT_BASE/bam/sort_tmp.${STEM}"
    rm -rf "$SORT_TMP"; mkdir -p "$SORT_TMP"

    SORT_MEM_PER_THREAD=$(python3 -c "
mb = $SLURM_MEM_MB
print(f'{max(512, (mb - 16 * 1024) // $N_THREADS)}M')")
    echo "  sort tmp=$SORT_TMP  mem/thread=$SORT_MEM_PER_THREAD"

    # pipefail plus an explicit temp output means a failure anywhere in the
    # pipe leaves no partial BAM behind.
    if ! samtools view -bh -@ "$N_THREADS" -s "$SEED_FRAC" "$INPUT_BAM" \
        | samtools sort -@ "$N_THREADS" -m "$SORT_MEM_PER_THREAD" \
                        -T "$SORT_TMP/sort" -o "$DOWN_BAM.partial" -; then
        echo "  ERROR: downsample pipeline failed" >&2
        rm -rf "$SORT_TMP" "$DOWN_BAM.partial"
        exit 1
    fi
    rm -rf "$SORT_TMP"

    if ! samtools quickcheck "$DOWN_BAM.partial"; then
        echo "  ERROR: $DOWN_BAM.partial truncated or corrupt" >&2
        rm -f "$DOWN_BAM.partial"
        exit 1
    fi
    mv "$DOWN_BAM.partial" "$DOWN_BAM"

    echo "  indexing"
    samtools index -@ "$N_THREADS" "$DOWN_BAM" \
        || samtools index -c -@ "$N_THREADS" "$DOWN_BAM"

    n=$(samtools view -c -F 2308 -@ "$N_THREADS" "$DOWN_BAM")
    diff_pct=$(python3 -c "print(f'{abs($n - $TARGET) / $TARGET * 100:.2f}')")
    echo "  $n reads (target $TARGET, diff ${diff_pct}%)"
else
    samtools quickcheck "$DOWN_BAM" \
        || { echo "ERROR: existing $DOWN_BAM is corrupt; delete and rerun" >&2; exit 1; }
    echo "[1/4] skip - $DOWN_BAM exists and passes quickcheck"
fi


# Derive per-base filter thresholds
if [[ ! -s "$SP_THRESHOLDS" ]]; then
    echo "[2/4] modkit modbam sample-probs"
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
        echo "FATAL: sample-probs produced no $SP_THRESHOLDS" >&2
        ls -la "$SP_DIR" >&2 || true
        exit 1
    fi
else
    echo "[2/4] skip - $SP_THRESHOLDS exists"
fi

# One parser: it writes the audit file and prints the threshold arguments,
# which are captured here.
THRESHOLD_ARGS=$(python3 - "$SP_THRESHOLDS" "$THRESHOLDS_AUDIT" <<'PY'
import sys

sp_path, audit_path = sys.argv[1], sys.argv[2]
FLOOR = 0.70

with open(sp_path) as f:
    rows = [line.rstrip("\n") for line in f if line.strip()]
if not rows:
    sys.exit(f"FATAL: {sp_path} is empty")

header = rows[0].split()
required = ("base", "percentile", "threshold")
missing = [c for c in required if c not in header]
if missing:
    sys.exit(f"FATAL: {sp_path} missing columns {missing}; header was {header!r}")
idx = {c: header.index(c) for c in required}

thresholds = {}
for row in rows[1:]:
    fields = row.split()
    if len(fields) < len(header):
        continue
    base = fields[idx["base"]]
    if fields[idx["percentile"]] != "10" or base not in "ACGT":
        continue
    raw = float(fields[idx["threshold"]])
    thresholds[base] = (raw, max(raw, FLOOR))

absent = [b for b in "ACGT" if b not in thresholds]
if absent:
    sys.exit(f"FATAL: no percentile=10 rows for bases {absent}")

with open(audit_path, "w") as f:
    f.write("base\traw_p10\tused\tfloored\n")
    for b in "ACGT":
        raw, used = thresholds[b]
        f.write(f"{b}\t{raw:.7f}\t{used:.7f}\t{'yes' if used > raw else 'no'}\n")

print(" ".join(f"{b}:{thresholds[b][1]:.7f}" for b in "ACGT"))
PY
)
echo "  thresholds (floored at 0.70): $THRESHOLD_ARGS"
echo "  audit: $THRESHOLDS_AUDIT"


# modkit pileup
if [[ ! -s "$PILEUP_BED" ]]; then
    echo "[3/4] modkit pileup"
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
    echo "  wrote $(wc -l < "$PILEUP_BED") lines"
else
    echo "[3/4] skip - $PILEUP_BED exists"
fi


# IVT false-positive correction
if [[ ! -s "$FP_BED" ]]; then
    echo "[4/4] IVT FP correction"
    # --min_coverage passed explicitly: the script defaults to 1, which drops
    # zero-coverage rows whether or not you asked for a coverage filter.
    # shellcheck disable=SC2086
    python "$FP_CORRECTION_SCRIPT" \
        --modkit "$PILEUP_BED" \
        --errortable "$IVT_ERROR_TABLE" \
        --reference "$REFERENCE" \
        --min_coverage 1 \
        $FP_FLAGS \
        --outpath "$FP_BED.partial"
    mv "$FP_BED.partial" "$FP_BED"
    echo "  wrote $(wc -l < "$FP_BED") lines"
else
    echo "[4/4] skip - $FP_BED exists"
fi

echo "[$(date)] DONE  $STEM  ->  $FP_BED"