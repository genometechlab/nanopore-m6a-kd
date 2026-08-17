#!/usr/bin/env python3
"""Annotate an FP-corrected modkit bedMethyl with GENCODE features.

One output row per input site, keeping the highest-priority overlapping
feature.

Priority order: start_codon < stop_codon < 5'UTR < 3'UTR < CDS < exon.
start_codon and stop_codon outrank CDS, so a site inside either is labelled
as the codon and does not appear in the CDS count.

Output columns:
    chrom, start, end, mod, score, strand,
    n_valid_cov, mod_percent, n_mod, n_canon, fp_adjusted_mod_percent,
    feature_type, gene_id, gene_name, transcript_id,
    feature_start, feature_end

Requires polars >= 1.10 for join_where with interval predicates.
"""

from __future__ import annotations

import argparse
import os
import sys
import traceback
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config


# GTF parsing
FEATURE_PRIORITY = {
    "start_codon": 0,
    "stop_codon": 1,
    "five_prime_UTR": 2,
    "three_prime_UTR": 3,
    "CDS": 4,
    "exon": 5,
}
GTF_FEATURES_OF_INTEREST = {"exon", "CDS", "UTR", "start_codon", "stop_codon"}

# Bump when the parsing logic changes. Priority is applied after loading, so
# reordering FEATURE_PRIORITY does not require a new cache.
CACHE_VERSION = "v4"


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
    """Two-pass GTF read. Pass 1 collects CDS bounds per transcript so bare
    'UTR' records can be labelled 5' or 3'; pass 2 collects the features."""
    print(f"pass 1: CDS bounds from {gtf_file}", file=sys.stderr)
    cds_min: dict[str, int] = {}
    cds_max: dict[str, int] = {}
    with open(gtf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            tx = _parse_attrs(fields[8]).get("transcript_id")
            if not tx:
                continue
            start, end = int(fields[3]) - 1, int(fields[4])
            cds_min[tx] = min(cds_min.get(tx, start), start)
            cds_max[tx] = max(cds_max.get(tx, end), end)
    print(f"  {len(cds_min):,} transcripts with CDS", file=sys.stderr)

    print(f"pass 2: features from {gtf_file}", file=sys.stderr)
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
            start, end = int(fields[3]) - 1, int(fields[4])
            if end <= start:
                continue
            strand = fields[6]
            attrs = _parse_attrs(fields[8])
            tx = attrs.get("transcript_id", "")

            if ftype == "UTR":
                cmin = cds_min.get(tx)
                if cmin is None or strand not in ("+", "-"):
                    continue
                # Genomically left of the CDS is 5' on the plus strand and
                # 3' on the minus strand.
                if strand == "+":
                    label = "five_prime_UTR" if end <= cmin else "three_prime_UTR"
                else:
                    label = "three_prime_UTR" if end <= cmin else "five_prime_UTR"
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
            "strand_feat": strands,
        },
        schema={
            "chrom": pl.String,
            "feature_start": pl.Int64,
            "feature_end": pl.Int64,
            "feature_type": pl.String,
            "gene_id": pl.String,
            "gene_name": pl.String,
            "transcript_id": pl.String,
            "strand_feat": pl.String,
        },
    )

    print(f"  {df.height:,} features on {df['chrom'].n_unique()} contigs",
          file=sys.stderr)
    for label, n in df.group_by("feature_type").len().sort("feature_type").iter_rows():
        print(f"    {label:18s} {n:>12,}", file=sys.stderr)
    return df


def add_priority(features: pl.DataFrame) -> pl.DataFrame:
    """Attach the priority column. Applied after cache load so the cache
    never carries a stale priority mapping."""
    unknown = set(features["feature_type"].unique()) - set(FEATURE_PRIORITY)
    if unknown:
        raise ValueError(f"feature types with no priority assigned: {sorted(unknown)}")
    return features.with_columns(
        pl.col("feature_type").replace_strict(FEATURE_PRIORITY).cast(pl.Int8).alias("priority")
    )



# Input
KEEP_BED_COLS = [
    "chrom", "start", "end", "mod", "score", "strand",
    "n_valid_cov", "mod_percent", "n_mod", "n_canon",
    "fp_adjusted_mod_percent",
]

SITE_KEYS = ["chrom", "start", "strand", "mod"]

OUTPUT_HEADER = KEEP_BED_COLS + [
    "feature_type", "gene_id", "gene_name", "transcript_id",
    "feature_start", "feature_end",
]


def scan_bed(bed_path: str) -> pl.LazyFrame:
    """Scan an FP-corrected bedMethyl. Raises on a raw modkit pileup rather
    than filling fp_adjusted_mod_percent with nulls and continuing."""
    n = config.bed_column_count(bed_path)
    if n == config.MODKIT_N_COLUMNS:
        raise ValueError(
            f"{bed_path}: {n} columns, so this is a raw modkit pileup. "
            "Run IVT_fp_correction.py on it first."
        )
    if n != config.BED_N_COLUMNS:
        raise ValueError(
            f"{bed_path}: expected {config.BED_N_COLUMNS} columns, found {n}."
        )

    with open(bed_path) as fh:
        strand = fh.readline().rstrip("\n").split("\t")[5]
    if strand not in ("+", "-"):
        raise ValueError(
            f"{bed_path}: column 6 is {strand!r}, expected '+' or '-'. "
            "The columns are not in modkit-native order."
        )

    return pl.scan_csv(
        bed_path,
        separator="\t",
        has_header=False,
        new_columns=config.BED_COLUMNS,
        schema_overrides=config.bed_dtypes(),
        low_memory=True,
    ).select(KEEP_BED_COLS)



# Annotation
def annotate_one_chrom(bed_chunk: pl.LazyFrame,
                       features_chrom: pl.DataFrame) -> pl.DataFrame:
    """
    Annotate one chromosome. Interval-joins per strand, then keeps the
    highest-priority feature per site.
    """
    parts = []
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

    return (
        pl.concat(parts, how="diagonal")
        .sort(SITE_KEYS + ["priority", "feature_start", "transcript_id", "gene_id"])
        .unique(subset=SITE_KEYS, keep="first", maintain_order=True)
        .select(OUTPUT_HEADER)
        .collect()
    )


def annotate_file(in_path: str, features: pl.DataFrame, out_path: str) -> None:
    print(f"\n-> {in_path}", file=sys.stderr)
    bed_lazy = scan_bed(in_path)

    # One pass gives both the contig list and the per-contig input counts,
    # which is what makes the dropped-site accounting below possible.
    per_chrom = bed_lazy.group_by("chrom").len().collect()
    input_counts = dict(per_chrom.iter_rows())
    total_in = sum(input_counts.values())
    print(f"  {total_in:,} input sites on {len(input_counts)} contigs",
          file=sys.stderr)

    feat_by_chrom = {
        key[0]: part
        for key, part in features.partition_by("chrom", as_dict=True).items()
    }

    shared = sorted(set(input_counts) & set(feat_by_chrom))
    absent = sorted(set(input_counts) - set(feat_by_chrom))
    if absent:
        n_absent = sum(input_counts[c] for c in absent)
        print(f"  {len(absent)} contigs absent from the GTF (decoys, unplaced): "
              f"{n_absent:,} sites dropped", file=sys.stderr)

    with open(out_path, "w") as outf:
        outf.write("\t".join(OUTPUT_HEADER) + "\n")

    feature_counts: dict[str, int] = {}
    total_out = 0
    for i, chrom in enumerate(shared, 1):
        annotated = annotate_one_chrom(
            bed_lazy.filter(pl.col("chrom") == chrom), feat_by_chrom[chrom]
        )
        total_out += annotated.height
        for label, n in annotated.group_by("feature_type").len().iter_rows():
            feature_counts[label] = feature_counts.get(label, 0) + n
        with open(out_path, "ab") as outf:
            annotated.write_csv(outf, separator="\t", include_header=False)
        print(f"  [{i}/{len(shared)}] {chrom}: {annotated.height:,} of "
              f"{input_counts[chrom]:,} annotated", file=sys.stderr)

    dropped = total_in - total_out
    pct = 100 * dropped / total_in if total_in else 0.0
    print(f"\n  {total_out:,} annotated, {dropped:,} dropped ({pct:.1f}%)",
          file=sys.stderr)
    print("  Dropped sites overlap no exon, CDS, UTR or codon feature: they "
          "are intronic, intergenic, or on a contig absent from the GTF.",
          file=sys.stderr)
    print("  Downstream counts are therefore over annotated exonic sites, "
          "not all called sites.", file=sys.stderr)
    for label in sorted(feature_counts):
        print(f"    {label:18s} {feature_counts[label]:>12,}", file=sys.stderr)
    print(f"  -> {out_path}", file=sys.stderr)



# CLI
def main() -> int:
    p = argparse.ArgumentParser(
        description="Annotate FP-corrected modkit bedMethyl files with GENCODE features."
    )
    p.add_argument("-g", "--gtf", required=True, help="GENCODE GTF")
    p.add_argument("-i", "--input", nargs="+", required=True,
                   help="FP-corrected modkit bedMethyl file(s)")
    p.add_argument("-o", "--output-dir", default="annotated", help="output directory")
    p.add_argument("--cache", help="parquet cache for the parsed GTF features")
    p.add_argument("--force", action="store_true",
                   help="re-annotate even if the output exists")
    args = p.parse_args()

    print(f"polars {pl.__version__}, threads {pl.thread_pool_size()}", file=sys.stderr)
    os.makedirs(args.output_dir, exist_ok=True)

    cache_path = args.cache or (
        f"{Path(args.gtf).with_suffix('')}.features.{CACHE_VERSION}.parquet"
    )
    if os.path.exists(cache_path):
        print(f"feature cache: {cache_path}", file=sys.stderr)
        features = pl.read_parquet(cache_path)
    else:
        features = build_features_df(args.gtf)
        features.write_parquet(cache_path, compression="zstd")
        print(f"cached features: {cache_path}", file=sys.stderr)
    features = add_priority(features)

    rc = 0
    for bed in args.input:
        if not os.path.exists(bed):
            print(f"missing input: {bed}", file=sys.stderr)
            rc = 1
            continue
        out_path = os.path.join(args.output_dir, f"{Path(bed).stem}.annotated.tsv")
        if os.path.exists(out_path) and not args.force:
            print(f"exists, skipping: {out_path}  (--force to overwrite)",
                  file=sys.stderr)
            continue
        try:
            annotate_file(bed, features, out_path)
        except Exception as e:
            print(f"failed on {bed}: {e}", file=sys.stderr)
            traceback.print_exc(file=sys.stderr)
            rc = 1
    return rc


if __name__ == "__main__":
    sys.exit(main())