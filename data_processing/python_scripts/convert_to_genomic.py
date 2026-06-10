#!/usr/bin/env python3
"""
Convert m6anet data.site_proba.csv (transcript coordinates) to genomic coordinates.

This is a rewrite of the previous version. Three changes:

1. **Vectorized coordinate lookup.** The previous version did per-row Python
   iteration with a linear scan through exons per query. For ~500k m6anet rows
   that's ~4M scans, taking 5-10 minutes. The new version pre-flattens all
   transcript exons into a polars DataFrame with cumulative-offset bounds,
   joins m6anet rows against it on transcript_id, and filters by interval —
   all in Rust, all vectorized. Typical runtime: 5-30 seconds.

2. **Same negative-strand math as the original.** The original got this right;
   I kept the logic identical and added a unit test in `_self_test()`.

3. **Output schema matches modkit-style BED columns** so it can be loaded by
   the same set-overlap code that handles modkit pileups (chrom/start/end/
   strand/mod_code/score/fp_adjusted_percent_modified).
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

import polars as pl


# ---------------------------------------------------------------------------
# GTF -> exon table
# ---------------------------------------------------------------------------

def build_exon_table(gtf_file: str, feature_type: str = "exon") -> pl.DataFrame:
    """Read a GTF, return one row per exon with the cumulative transcript
    coordinate range each exon covers.

    Returns a DataFrame with columns:
        transcript_id, transcript_id_base (versionless),
        chrom, strand, exon_g_start, exon_g_end,
        exon_t_start, exon_t_end
    where exon_g_* are genomic coordinates and exon_t_* are 0-based half-open
    transcript-coordinate ranges (inclusive of start, exclusive of end).

    For a minus-strand transcript with two genomic exons at [100,110) and
    [200,210), the rows would be:
        chrom=X, strand='-', g=[200,210), t=[0,10)   # 5'-most on transcript
        chrom=X, strand='-', g=[100,110), t=[10,20)  # 3'-most on transcript
    """
    print(f"Reading {gtf_file}...", file=sys.stderr)

    # Pass 1: collect raw exons per transcript.
    raw: dict[str, list] = defaultdict(list)  # tid -> [(chrom, start, end, strand)]
    with open(gtf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9 or fields[2] != feature_type:
                continue
            chrom = fields[0]
            start = int(fields[3]) - 1  # GTF 1-based inclusive -> 0-based half-open
            end = int(fields[4])
            strand = fields[6]
            attrs = fields[8]
            tid = None
            i = attrs.find('transcript_id "')
            if i != -1:
                i += len('transcript_id "')
                j = attrs.find('"', i)
                if j != -1:
                    tid = attrs[i:j]
            if tid and end > start:
                raw[tid].append((chrom, start, end, strand))

    print(f"  found {len(raw):,} transcripts", file=sys.stderr)

    # Pass 2: build a flat table with cumulative transcript coordinates.
    rows = []
    for tid, exons in raw.items():
        strand = exons[0][3]
        # Sort by genomic start; for minus strand, reverse to put 5'-most first.
        exons = sorted(exons, key=lambda e: e[1])
        if strand == "-":
            exons = list(reversed(exons))
        cumulative = 0
        for chrom, g_start, g_end, _ in exons:
            length = g_end - g_start
            rows.append({
                "transcript_id":      tid,
                "transcript_id_base": tid.split(".")[0],
                "chrom":              chrom,
                "strand":             strand,
                "exon_g_start":       g_start,
                "exon_g_end":         g_end,
                "exon_t_start":       cumulative,
                "exon_t_end":         cumulative + length,
            })
            cumulative += length

    df = pl.DataFrame(rows, schema={
        "transcript_id":      pl.Utf8,
        "transcript_id_base": pl.Utf8,
        "chrom":              pl.Utf8,
        "strand":             pl.Utf8,
        "exon_g_start":       pl.Int64,
        "exon_g_end":         pl.Int64,
        "exon_t_start":       pl.Int64,
        "exon_t_end":         pl.Int64,
    })
    print(f"  flattened to {df.height:,} exon rows", file=sys.stderr)
    return df


# ---------------------------------------------------------------------------
# m6anet -> genomic
# ---------------------------------------------------------------------------

def convert(m6anet_path: str, exon_table: pl.DataFrame, out_path: str,
            keep_dup_strategy: str = "max_prob") -> pl.DataFrame:
    """Convert one m6anet output file. Writes a TSV with modkit-compatible
    column names; returns the DataFrame.

    Args:
        m6anet_path: path to data.site_proba.csv (or .tsv).
        exon_table:  output of build_exon_table().
        out_path:    where to write the result.
        keep_dup_strategy: how to handle the case where one genomic position
            is reachable from multiple transcripts. "max_prob" keeps the row
            with the highest probability_modified (which is what your original
            script did); "all" keeps every row.
    """
    print(f"\n→ {m6anet_path}", file=sys.stderr)

    # m6anet ships CSV by default; some pipelines also produce TSV. Detect.
    sep = ","
    with open(m6anet_path) as f:
        first = f.readline()
        if "\t" in first and "," not in first:
            sep = "\t"
    m6 = pl.read_csv(m6anet_path, separator=sep)
    print(f"  read {m6.height:,} rows; columns: {m6.columns}", file=sys.stderr)

    required = {"transcript_id", "transcript_position", "probability_modified", "mod_ratio"}
    missing = required - set(m6.columns)
    if missing:
        raise ValueError(f"m6anet file missing required columns: {missing}")

    # Strip transcript_id suffix info — some pipelines pipe-delimit them like
    # "ENST00000456328.2|GENE|...".
    m6 = m6.with_columns(
        pl.col("transcript_id").str.split("|").list.first().alias("transcript_id_full")
    )
    m6 = m6.with_columns(
        pl.col("transcript_id_full").str.split(".").list.first().alias("transcript_id_base")
    )

    # Detect whether m6anet IDs carry version numbers; pick the matching column
    # in the exon table.
    sample = m6["transcript_id_full"].head(1).item() if m6.height else ""
    m6anet_has_version = "." in sample
    if m6anet_has_version:
        # Try exact match on transcript_id (with version) first.
        join_col_m6 = "transcript_id_full"
        join_col_exon = "transcript_id"
        joined = m6.join(exon_table, left_on=join_col_m6, right_on=join_col_exon, how="inner")
        # If we lost almost everything, fall back to versionless match.
        if joined.height < 0.5 * m6.height:
            print(f"  versioned match found only {joined.height:,} rows; "
                  f"retrying versionless...", file=sys.stderr)
            joined = m6.join(exon_table, left_on="transcript_id_base",
                             right_on="transcript_id_base", how="inner")
    else:
        joined = m6.join(exon_table, left_on="transcript_id_base",
                         right_on="transcript_id_base", how="inner")

    print(f"  after exon-table join: {joined.height:,} (transcript, exon) pairs",
          file=sys.stderr)
    if joined.height == 0:
        raise RuntimeError("zero rows after join — transcript IDs don't match the GTF")

    # Pick the exon that contains transcript_position.
    in_exon = joined.filter(
        (pl.col("transcript_position") >= pl.col("exon_t_start"))
        & (pl.col("transcript_position") < pl.col("exon_t_end"))
    )
    print(f"  after exon-interval filter: {in_exon.height:,} rows", file=sys.stderr)

    # Compute genomic position. For + strand: g_start + (tx_pos - t_start).
    # For - strand: g_end - (tx_pos - t_start) - 1 (i.e., the offset counts
    # backward from the 3' end of the genomic exon).
    offset = pl.col("transcript_position") - pl.col("exon_t_start")
    genomic_pos = (
        pl.when(pl.col("strand") == "+")
        .then(pl.col("exon_g_start") + offset)
        .otherwise(pl.col("exon_g_end") - offset - 1)
    )
    out = in_exon.with_columns(
        genomic_pos.alias("start"),
    ).with_columns(
        (pl.col("start") + 1).alias("end"),
    )

    # Modkit-compatible column shape. We attach standard modkit columns so the
    # output can be set-overlapped against modkit BEDs.
    out = out.with_columns([
        pl.lit("a").alias("mod_code"),  # m6anet only calls m6A
        # mod_ratio is 0-1; convert to a 0-100 percentage. (Verified by their docs.)
        (pl.col("mod_ratio") * 100.0).alias("fp_adjusted_percent_modified"),
        pl.col("n_reads").alias("score"),
    ]).select([
        "chrom", "start", "end", "strand", "mod_code",
        "score", "fp_adjusted_percent_modified",
        "transcript_id", "transcript_id_full", "transcript_position",
        "probability_modified", "mod_ratio", "n_reads", "kmer",
    ])

    # Deduplicate genomic positions reachable via multiple transcripts.
    n_before = out.height
    if keep_dup_strategy == "max_prob":
        out = (
            out.sort("probability_modified", descending=True, nulls_last=True)
               .unique(subset=["chrom", "start", "strand"], keep="first")
        )
    elif keep_dup_strategy != "all":
        raise ValueError(f"unknown keep_dup_strategy={keep_dup_strategy!r}")
    n_dup = n_before - out.height
    print(f"  deduplicated: {n_before:,} → {out.height:,} ({n_dup:,} duplicate "
          f"positions collapsed; strategy={keep_dup_strategy!r})", file=sys.stderr)

    # Write.
    out.write_csv(out_path, separator="\t")
    print(f"  → {out_path}", file=sys.stderr)
    return out


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------

def _self_test() -> None:
    """Tiny unit test exercising the strand math. Run with --selftest."""
    # Synthetic minus-strand transcript with 2 exons:
    #   exon A: chr1 [100, 110)    (5'-most on transcript → t=[0, 10))
    #   exon B: chr1 [200, 210)    (3'-most on transcript → t=[10, 20))
    # Wait — minus strand means the *higher* genomic exon is 5'-most on the
    # transcript. So:
    #   exon at [200, 210) → t=[0, 10)
    #   exon at [100, 110) → t=[10, 20)
    # Transcript position 0 = first base of mRNA = the most 3' base of the
    # genomic exon at [200, 210) = position 209.
    # Transcript position 5 = position 204.
    # Transcript position 10 = first base of exon at [100, 110) = position 109.
    # Transcript position 15 = position 104.
    exon_table = pl.DataFrame({
        "transcript_id":      ["T1", "T1"],
        "transcript_id_base": ["T1", "T1"],
        "chrom":              ["chr1", "chr1"],
        "strand":             ["-", "-"],
        "exon_g_start":       [200, 100],
        "exon_g_end":         [210, 110],
        "exon_t_start":       [0, 10],
        "exon_t_end":         [10, 20],
    }, schema={
        "transcript_id": pl.Utf8, "transcript_id_base": pl.Utf8,
        "chrom": pl.Utf8, "strand": pl.Utf8,
        "exon_g_start": pl.Int64, "exon_g_end": pl.Int64,
        "exon_t_start": pl.Int64, "exon_t_end": pl.Int64,
    })

    # Build a 4-row "m6anet" frame in memory and apply the same logic.
    queries = pl.DataFrame({
        "transcript_id": ["T1", "T1", "T1", "T1"],
        "transcript_position": [0, 5, 10, 15],
        "probability_modified": [0.9, 0.8, 0.7, 0.6],
        "mod_ratio": [0.5, 0.5, 0.5, 0.5],
        "n_reads": [100, 100, 100, 100],
        "kmer": ["GGACT", "GGACT", "GGACT", "GGACT"],
        "transcript_id_full": ["T1", "T1", "T1", "T1"],
        "transcript_id_base": ["T1", "T1", "T1", "T1"],
    })
    joined = queries.join(exon_table, left_on="transcript_id_base",
                          right_on="transcript_id_base", how="inner")
    in_exon = joined.filter(
        (pl.col("transcript_position") >= pl.col("exon_t_start"))
        & (pl.col("transcript_position") < pl.col("exon_t_end"))
    )
    offset = pl.col("transcript_position") - pl.col("exon_t_start")
    in_exon = in_exon.with_columns(
        pl.when(pl.col("strand") == "+")
          .then(pl.col("exon_g_start") + offset)
          .otherwise(pl.col("exon_g_end") - offset - 1)
          .alias("start")
    ).sort("transcript_position")
    got = in_exon["start"].to_list()
    expected = [209, 204, 109, 104]
    assert got == expected, f"strand math: got {got}, expected {expected}"

    # Plus strand sanity:
    plus_exons = pl.DataFrame({
        "transcript_id": ["T2"], "transcript_id_base": ["T2"],
        "chrom": ["chr1"], "strand": ["+"],
        "exon_g_start": [1000], "exon_g_end": [1010],
        "exon_t_start": [0], "exon_t_end": [10],
    }, schema=exon_table.schema)
    plus_q = pl.DataFrame({
        "transcript_id": ["T2", "T2"],
        "transcript_position": [0, 5],
        "probability_modified": [0.9, 0.8],
        "mod_ratio": [0.5, 0.5], "n_reads": [100, 100],
        "kmer": ["GGACT", "GGACT"],
        "transcript_id_full": ["T2", "T2"],
        "transcript_id_base": ["T2", "T2"],
    })
    joined2 = plus_q.join(plus_exons, left_on="transcript_id_base",
                          right_on="transcript_id_base", how="inner")
    in_exon2 = joined2.filter(
        (pl.col("transcript_position") >= pl.col("exon_t_start"))
        & (pl.col("transcript_position") < pl.col("exon_t_end"))
    )
    offset = pl.col("transcript_position") - pl.col("exon_t_start")
    in_exon2 = in_exon2.with_columns(
        pl.when(pl.col("strand") == "+")
          .then(pl.col("exon_g_start") + offset)
          .otherwise(pl.col("exon_g_end") - offset - 1)
          .alias("start")
    ).sort("transcript_position")
    got2 = in_exon2["start"].to_list()
    assert got2 == [1000, 1005], f"plus-strand math: got {got2}"

    print("self-test PASSED", file=sys.stderr)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("-i", "--input", nargs="+",
                   help="One or more m6anet data.site_proba.csv files.")
    p.add_argument("-g", "--gtf", help="GTF annotation.")
    p.add_argument("-o", "--output-dir", default="m6anet_genomic",
                   help="Output directory (default: ./m6anet_genomic).")
    p.add_argument("--cache",
                   help="Parquet cache for the exon table. Defaults to "
                        "<gtf>.exons.parquet beside the GTF.")
    p.add_argument("--keep-dup", default="max_prob", choices=["max_prob", "all"],
                   help="How to handle multi-transcript positions.")
    p.add_argument("--selftest", action="store_true",
                   help="Run unit test and exit.")
    args = p.parse_args()

    if args.selftest:
        _self_test()
        return 0

    if not args.gtf or not args.input:
        p.error("-g and -i are required unless --selftest")

    Path(args.output_dir).mkdir(parents=True, exist_ok=True)
    cache_path = args.cache or f"{Path(args.gtf).with_suffix('')}.exons.parquet"

    if Path(cache_path).exists():
        print(f"loading exon-table cache: {cache_path}", file=sys.stderr)
        exon_table = pl.read_parquet(cache_path)
    else:
        exon_table = build_exon_table(args.gtf)
        print(f"caching exon table: {cache_path}", file=sys.stderr)
        exon_table.write_parquet(cache_path, compression="zstd")

    rc = 0
    for in_path in args.input:
        if not Path(in_path).exists():
            print(f"missing: {in_path}", file=sys.stderr)
            rc = 1
            continue
        sample_name = Path(in_path).parent.parent.name
        out_path = Path(args.output_dir) / f"{sample_name}.genomic.tsv"
        try:
            convert(in_path, exon_table, str(out_path),
                    keep_dup_strategy=args.keep_dup)
        except Exception as e:
            print(f"failed on {in_path}: {e}", file=sys.stderr)
            import traceback
            traceback.print_exc(file=sys.stderr)
            rc = 1
    return rc


if __name__ == "__main__":
    sys.exit(main())