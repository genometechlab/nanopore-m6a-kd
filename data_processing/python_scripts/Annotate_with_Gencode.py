#!/usr/bin/env python3
"""
Annotate_with_Gencode.py — annotate modkit pileup BED rows with GENCODE features.

Polars-native implementation. The interval-overlap join + priority pick is one
query plan executed in Rust across every core; no per-row Python loops.

For a 270M-row input on a 64-core node, expect runtime in the 5-15 minute
range with peak memory around 5-10 GB.

Requirements:
    polars >= 1.10  (stable join_where with interval predicates)
    pyarrow         (parquet read/write for the GTF cache)

Output schema (TSV with header):
    chrom, start, end, mod, score, strand,
    n_valid_cov, mod_percent, n_mod, n_canon, fp_adjusted_mod_percent,
    feature_type, gene_id, gene_name, transcript_id,
    feature_start, feature_end
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import polars as pl

# ---------------------------------------------------------------------------
# GTF parsing
# ---------------------------------------------------------------------------

FEATURE_PRIORITY = {
    "start_codon": 0,
    "stop_codon": 1,
    "five_prime_UTR": 2,
    "three_prime_UTR": 3,
    "CDS": 4,
    "exon": 5,
}
DEFAULT_PRIORITY = 99
GTF_FEATURES_OF_INTEREST = {"exon", "CDS", "UTR", "start_codon", "stop_codon"}


def _parse_attrs(attr_string: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for key in ("gene_id", "gene_name", "transcript_id"):
        needle = f'{key} "'
        i = attr_string.find(needle)
        if i == -1:
            continue
        i += len(needle)
        j = attr_string.find('"', i)
        if j != -1:
            out[key] = attr_string[i:j]
    return out


def build_features_df(gtf_file: str) -> pl.DataFrame:
    """Two-pass GTF read producing a polars DataFrame of features.

    Pass 1: collect CDS bounds per transcript (for 5'/3' UTR labeling).
    Pass 2: collect feature rows; convert to a DataFrame in one shot.

    Cached as parquet so subsequent runs skip parsing entirely.
    """
    print(f"Pass 1: collecting CDS bounds from {gtf_file}", file=sys.stderr)
    cds_min: dict[str, int] = {}
    cds_max: dict[str, int] = {}
    with open(gtf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            attrs = _parse_attrs(fields[8])
            tx = attrs.get("transcript_id")
            if not tx:
                continue
            start = int(fields[3]) - 1
            end = int(fields[4])
            cds_min[tx] = start if tx not in cds_min else min(cds_min[tx], start)
            cds_max[tx] = end if tx not in cds_max else max(cds_max[tx], end)
    print(f"  collected CDS bounds for {len(cds_min):,} transcripts",
          file=sys.stderr)

    print(f"Pass 2: collecting features from {gtf_file}", file=sys.stderr)
    chroms: list[str] = []
    fstarts: list[int] = []
    fends: list[int] = []
    labels: list[str] = []
    gids: list[str] = []
    gnames: list[str] = []
    txids: list[str] = []
    strands: list[str] = []

    with open(gtf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9:
                continue
            ftype = fields[2]
            if ftype not in GTF_FEATURES_OF_INTEREST:
                continue
            start = int(fields[3]) - 1
            end = int(fields[4])
            if end <= start:
                continue
            strand = fields[6]
            attrs = _parse_attrs(fields[8])
            tx = attrs.get("transcript_id", "")

            if ftype == "UTR":
                cmin = cds_min.get(tx)
                cmax = cds_max.get(tx)
                if cmin is None or cmax is None:
                    continue
                if strand == "+":
                    label = "five_prime_UTR" if end <= cmin else "three_prime_UTR"
                elif strand == "-":
                    label = "three_prime_UTR" if end <= cmin else "five_prime_UTR"
                else:
                    continue
            else:
                label = ftype

            chroms.append(fields[0])
            fstarts.append(start)
            fends.append(end)
            labels.append(label)
            gids.append(attrs.get("gene_id", ""))
            gnames.append(attrs.get("gene_name", ""))
            txids.append(tx)
            strands.append(strand)

    df = pl.DataFrame(
        {
            "chrom": chroms,
            "feature_start": fstarts,
            "feature_end": fends,
            "feature_type": labels,
            "gene_id": gids,
            "gene_name": gnames,
            "transcript_id": txids,
            "strand_feat": strands,  # renamed to avoid collision with bed.strand at join
        },
        schema={
            "chrom": pl.Utf8,
            "feature_start": pl.Int64,
            "feature_end": pl.Int64,
            "feature_type": pl.Utf8,
            "gene_id": pl.Utf8,
            "gene_name": pl.Utf8,
            "transcript_id": pl.Utf8,
            "strand_feat": pl.Utf8,
        },
    ).with_columns(
        pl.col("feature_type")
        .replace_strict(FEATURE_PRIORITY, default=DEFAULT_PRIORITY)
        .cast(pl.Int8)
        .alias("priority")
    )

    print(f"  loaded {df.height:,} features across "
          f"{df['chrom'].n_unique()} chromosomes", file=sys.stderr)
    for row in df.group_by("feature_type").len().sort("feature_type").iter_rows():
        label, n = row
        print(f"  {label:18s} {n:>12,}", file=sys.stderr)
    return df


# ---------------------------------------------------------------------------
# Input layout
# ---------------------------------------------------------------------------

MODKIT_REQUIRED_COLS = 18

BED_COLS_FULL = [
    "chrom", "start", "end", "mod", "score", "strand",
    "thick_start", "thick_end", "color",
    "n_valid_cov", "mod_percent",
    "n_mod", "n_canon", "n_other_mod", "n_delete", "n_fail",
    "n_diff", "n_no_call",
    "fp_adjusted_mod_percent",
]
BED_DTYPES_FULL = {
    "chrom":                   pl.Utf8,
    "start":                   pl.Int64,
    "end":                     pl.Int64,
    "mod":                     pl.Utf8,
    "score":                   pl.Int32,
    "strand":                  pl.Utf8,
    "thick_start":             pl.Int64,
    "thick_end":               pl.Int64,
    "color":                   pl.Utf8,
    "n_valid_cov":             pl.Int32,
    "mod_percent":             pl.Float32,
    "n_mod":                   pl.Int32,
    "n_canon":                 pl.Int32,
    "n_other_mod":             pl.Int32,
    "n_delete":                pl.Int32,
    "n_fail":                  pl.Int32,
    "n_diff":                  pl.Int32,
    "n_no_call":               pl.Int32,
    "fp_adjusted_mod_percent": pl.Float32,
}

KEEP_BED_COLS = [
    "chrom", "start", "end", "mod", "score", "strand",
    "n_valid_cov", "mod_percent", "n_mod", "n_canon",
    "fp_adjusted_mod_percent",
]

OUTPUT_HEADER = [
    "chrom", "start", "end", "mod", "score", "strand",
    "n_valid_cov", "mod_percent", "n_mod", "n_canon", "fp_adjusted_mod_percent",
    "feature_type", "gene_id", "gene_name", "transcript_id",
    "feature_start", "feature_end",
]


def _detect_input_layout(bed_path: str) -> tuple[list[str], dict, bool]:
    """Peek at the first non-comment line; return column list and dtypes."""
    with open(bed_path) as f:
        for line in f:
            if not line.startswith("#"):
                first = line
                break
        else:
            raise ValueError(f"{bed_path}: file is empty or all comments")
    fields = first.rstrip("\n").split("\t")
    n = len(fields)
    if n < MODKIT_REQUIRED_COLS:
        raise ValueError(
            f"{bed_path}: expected ≥{MODKIT_REQUIRED_COLS} tab-separated columns "
            f"(modkit pileup BED), found {n}. First line: {first[:200]!r}"
        )
    if fields[5] not in ("+", "-"):
        raise ValueError(
            f"{bed_path}: column 6 (strand) is {fields[5]!r}, expected '+' or '-'. "
            "Re-export with the modkit-native column order."
        )
    has_fp_col = n > MODKIT_REQUIRED_COLS
    if has_fp_col:
        return BED_COLS_FULL, BED_DTYPES_FULL, True
    cols = BED_COLS_FULL[:-1]
    dtypes = {k: BED_DTYPES_FULL[k] for k in cols}
    return cols, dtypes, False


# ---------------------------------------------------------------------------
# Annotation
# ---------------------------------------------------------------------------

def annotate_one_chrom(
    bed_chunk: pl.LazyFrame,
    features_chrom: pl.DataFrame,
) -> pl.LazyFrame:
    """Annotate one chromosome's BED rows against that chromosome's features.

    Query plan:
      1. For each strand, join_where bed[strand=s] with features[strand=s]
         on start ∈ [feature_start, feature_end). Pure-interval joins without
         the strand equality predicate are simpler for polars to plan and
         typically faster.
      2. concat per-strand results.
      3. sort by (input key, priority, feature_start) so the highest-priority
         feature for each input row is first.
      4. group_by (chrom, start, strand, mod) and take .first().

    Polars runs this multithreaded in Rust.
    """
    parts: list[pl.LazyFrame] = []
    for s in ("+", "-"):
        feat_s = features_chrom.filter(pl.col("strand_feat") == s).lazy()
        bed_s = bed_chunk.filter(pl.col("strand") == s)
        parts.append(
            bed_s.join_where(
                feat_s,
                (pl.col("start") >= pl.col("feature_start"))
                & (pl.col("start") < pl.col("feature_end")),
            )
        )
    joined = pl.concat(parts, how="diagonal")

    annotated = (
        joined
        .sort(["chrom", "start", "strand", "mod", "priority", "feature_start"])
        .group_by(["chrom", "start", "strand", "mod"], maintain_order=False)
        .agg(
            pl.col("end").first(),
            pl.col("score").first(),
            pl.col("n_valid_cov").first(),
            pl.col("mod_percent").first(),
            pl.col("n_mod").first(),
            pl.col("n_canon").first(),
            pl.col("fp_adjusted_mod_percent").first(),
            pl.col("feature_type").first(),
            pl.col("gene_id").first(),
            pl.col("gene_name").first(),
            pl.col("transcript_id").first(),
            pl.col("feature_start").first(),
            pl.col("feature_end").first(),
        )
        .select(OUTPUT_HEADER)
    )
    return annotated


def annotate_file(in_path: str, features: pl.DataFrame, out_path: str) -> None:
    """Annotate a modkit BED, writing a header-bearing TSV to out_path.

    Processes one chromosome at a time. The interval join has fanout
    (~3-5× input rows in the intermediate); per-chromosome iteration keeps
    peak memory bounded to the largest single chromosome's join result.
    """
    print(f"\n→ {in_path}", file=sys.stderr)
    cols, dtypes, has_fp = _detect_input_layout(in_path)
    if not has_fp:
        print("  WARNING: input has no FP-corrected column; output will leave "
              "fp_adjusted_mod_percent empty.", file=sys.stderr)

    bed_lazy = pl.scan_csv(
        in_path, separator="\t", has_header=False,
        new_columns=cols, schema_overrides=dtypes,
        low_memory=True,
    )

    bed_chroms = bed_lazy.select("chrom").unique().collect()["chrom"].to_list()
    print(f"  {len(bed_chroms)} chromosomes in input", file=sys.stderr)

    # Partition features by chromosome (eager — features are small).
    # partition_by returns a dict keyed by tuple in polars 1.x.
    feat_parts: dict = features.partition_by("chrom", as_dict=True)
    # Normalize keys: polars 1.x returns tuple keys, older versions string.
    feat_by_chrom = {}
    for k, v in feat_parts.items():
        key = k[0] if isinstance(k, tuple) else k
        feat_by_chrom[key] = v

    # Write the header first; per-chromosome results get appended.
    with open(out_path, "w") as outf:
        outf.write("\t".join(OUTPUT_HEADER) + "\n")

    feature_counts: dict[str, int] = {}
    total_out = 0

    # Only iterate chromosomes that exist in BOTH the BED and the GTF.
    # The BED has decoys/unplaced contigs (~74 chrs); GTF has 25. The rest
    # would have empty intersections.
    shared_chroms = sorted(set(bed_chroms) & set(feat_by_chrom.keys()))
    skipped_chroms = sorted(set(bed_chroms) - set(feat_by_chrom.keys()))
    if skipped_chroms:
        print(f"  skipping {len(skipped_chroms)} chromosomes absent from GTF "
              f"(decoys/unplaced): {skipped_chroms[:5]}"
              + (' ...' if len(skipped_chroms) > 5 else ''),
              file=sys.stderr)

    for i, chrom in enumerate(shared_chroms, 1):
        feat_chrom = feat_by_chrom[chrom]
        if feat_chrom.height == 0:
            continue

        bed_chunk = bed_lazy.filter(pl.col("chrom") == chrom)
        if not has_fp:
            bed_chunk = bed_chunk.with_columns(
                pl.lit(None, dtype=pl.Float32).alias("fp_adjusted_mod_percent")
            )
        bed_chunk = bed_chunk.select(KEEP_BED_COLS)

        # Polars 1.40: no engine= kwarg; the new streaming engine is opt-in
        # via new_streaming=True. Eager collect is fine for one-chrom chunks.
        annotated = annotate_one_chrom(bed_chunk, feat_chrom).collect()

        total_out += annotated.height
        for row in annotated.group_by("feature_type").len().iter_rows():
            label, n = row
            feature_counts[label] = feature_counts.get(label, 0) + n

        with open(out_path, "ab") as outf:
            annotated.write_csv(outf, separator="\t", include_header=False)

        print(f"  [{i}/{len(shared_chroms)}] {chrom}: "
              f"{annotated.height:,} annotated",
              file=sys.stderr)

    print(f"\n  TOTAL: {total_out:,} annotated rows",
          file=sys.stderr)
    for label in sorted(feature_counts):
        print(f"    {label:18s} {feature_counts[label]:>12,}", file=sys.stderr)
    print(f"  → {out_path}", file=sys.stderr)


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("-g", "--gtf", required=True, help="GENCODE GTF annotation")
    p.add_argument(
        "-i", "--input", nargs="+", required=True,
        help="modkit pileup BED file(s). FP-corrected variants are accepted.",
    )
    p.add_argument(
        "-o", "--output-dir", default="annotated",
        help="output directory (default: ./annotated)",
    )
    p.add_argument(
        "--cache",
        help="parquet path for the GTF feature cache. "
             "Defaults to <gtf>.features.v3_polars.parquet beside the GTF.",
    )
    p.add_argument(
        "--force", action="store_true",
        help="re-annotate even if the output file already exists.",
    )
    args = p.parse_args()

    print(f"polars {pl.__version__}, threads: {pl.thread_pool_size()}",
          file=sys.stderr)

    os.makedirs(args.output_dir, exist_ok=True)

    CACHE_VERSION = "v3_polars"
    cache_path = args.cache or (
        f"{Path(args.gtf).with_suffix('')}.features.{CACHE_VERSION}.parquet"
    )

    if os.path.exists(cache_path):
        print(f"loading feature cache from {cache_path}", file=sys.stderr)
        features = pl.read_parquet(cache_path)
    else:
        features = build_features_df(args.gtf)
        print(f"caching features to {cache_path}", file=sys.stderr)
        features.write_parquet(cache_path, compression="zstd")

    rc = 0
    for bed in args.input:
        if not os.path.exists(bed):
            print(f"missing input: {bed}", file=sys.stderr)
            rc = 1
            continue
        out_path = os.path.join(
            args.output_dir, f"{Path(bed).stem}.annotated.tsv",
        )
        if os.path.exists(out_path) and not args.force:
            print(f"skipping (exists): {out_path} — use --force to overwrite",
                  file=sys.stderr)
            continue
        try:
            annotate_file(bed, features, out_path)
        except Exception as e:
            print(f"failed on {bed}: {e}", file=sys.stderr)
            import traceback
            traceback.print_exc(file=sys.stderr)
            rc = 1
    return rc


if __name__ == "__main__":
    sys.exit(main())
    