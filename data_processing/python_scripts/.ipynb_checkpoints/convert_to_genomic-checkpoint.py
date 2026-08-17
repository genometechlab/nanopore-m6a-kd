#!/usr/bin/env python3
"""Convert m6anet data.site_proba.csv from transcript to genomic coordinates.

The output is validated against the reference genome: for a sample of
converted rows, the 5-mer at the mapped genomic position must equal the kmer
m6anet reported (reverse-complemented on the minus strand). That check is the
only thing that catches a wrong premise about what transcript_position means
— whether it is 0- or 1-based, and whether it indexes the centre A of the
DRACH motif or the start of the 5-mer. A constant offset in either direction
would otherwise show up only as a suspiciously low overlap with Dorado, which
is indistinguishable from real caller disagreement.
"""

from __future__ import annotations

import argparse
import sys
import traceback
from collections import defaultdict
from pathlib import Path

import polars as pl
import pysam

# Fraction of unique transcript IDs that must match the GTF. Below this the
# m6anet reference transcriptome and the GTF are different annotations and the
# coordinates would be silently wrong.
MIN_TRANSCRIPT_MATCH = 0.50

# Fraction of sampled rows whose reference 5-mer must equal the reported kmer.
MIN_KMER_MATCH = 0.95
KMER_CHECK_N = 5000

RC = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq: str) -> str:
    return seq.translate(RC)[::-1]



# GTF -> exon table
def build_exon_table(gtf_file: str) -> pl.DataFrame:
    """
    One row per exon with its cumulative transcript-coordinate span.
    """
    print(f"reading {gtf_file}", file=sys.stderr)
    raw: dict[str, list] = defaultdict(list)
    with open(gtf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9 or fields[2] != "exon":
                continue
            start, end = int(fields[3]) - 1, int(fields[4])
            if end <= start:
                continue
            attrs = fields[8]
            i = attrs.find('transcript_id "')
            if i == -1:
                continue
            i += len('transcript_id "')
            j = attrs.find('"', i)
            if j == -1:
                continue
            raw[attrs[i:j]].append((fields[0], start, end, fields[6]))
    print(f"  {len(raw):,} transcripts", file=sys.stderr)

    rows = []
    for tid, exons in raw.items():
        strand = exons[0][3]
        exons = sorted(exons, key=lambda e: e[1])
        if strand == "-":
            exons.reverse()
        cumulative = 0
        for chrom, g_start, g_end, _ in exons:
            length = g_end - g_start
            rows.append({
                "transcript_id": tid,
                "transcript_id_base": tid.split(".")[0],
                "chrom": chrom,
                "strand": strand,
                "exon_g_start": g_start,
                "exon_g_end": g_end,
                "exon_t_start": cumulative,
                "exon_t_end": cumulative + length,
            })
            cumulative += length

    df = pl.DataFrame(rows, schema={
        "transcript_id": pl.String,
        "transcript_id_base": pl.String,
        "chrom": pl.String,
        "strand": pl.String,
        "exon_g_start": pl.Int64,
        "exon_g_end": pl.Int64,
        "exon_t_start": pl.Int64,
        "exon_t_end": pl.Int64,
    })
    print(f"  {df.height:,} exon rows", file=sys.stderr)
    return df



# Conversion
REQUIRED_COLS = {"transcript_id", "transcript_position", "probability_modified",
                 "mod_ratio", "n_reads", "kmer"}


def read_m6anet(path: str) -> pl.DataFrame:
    with open(path) as f:
        header = f.readline()
    sep = "\t" if header.count("\t") > header.count(",") else ","
    df = pl.read_csv(path, separator=sep)
    print(f"  {df.height:,} rows, columns: {df.columns}", file=sys.stderr)

    missing = REQUIRED_COLS - set(df.columns)
    if missing:
        raise ValueError(f"m6anet file missing required columns: {sorted(missing)}")

    # Some pipelines pipe-delimit the id as ENST00000456328.2|GENE|...
    return df.with_columns(
        pl.col("transcript_id").str.split("|").list.first().alias("transcript_id_full")
    ).with_columns(
        pl.col("transcript_id_full").str.split(".").list.first().alias("transcript_id_base")
    )


def join_exons(m6: pl.DataFrame, exon_table: pl.DataFrame) -> pl.DataFrame:
    """
    Join m6anet rows to exons, preferring versioned transcript IDs.
    Match rate is measured on unique transcript IDs, not row counts.
    """
    n_unique = m6["transcript_id_full"].n_unique()
    versioned = set(exon_table["transcript_id"])
    versionless = set(exon_table["transcript_id_base"])

    rate_v = len(set(m6["transcript_id_full"]) & versioned) / n_unique
    rate_b = len(set(m6["transcript_id_base"]) & versionless) / n_unique
    print(f"  transcript match rate: versioned {rate_v:.1%}, "
          f"versionless {rate_b:.1%}", file=sys.stderr)

    if max(rate_v, rate_b) < MIN_TRANSCRIPT_MATCH:
        raise RuntimeError(
            f"only {max(rate_v, rate_b):.1%} of {n_unique:,} m6anet transcript IDs "
            f"are present in the GTF (need {MIN_TRANSCRIPT_MATCH:.0%}). The GTF and "
            "the transcriptome m6anet was run against are different annotations; "
            "converted coordinates would be wrong. Supply the matching GENCODE "
            "release."
        )

    if rate_v >= rate_b:
        return m6.join(exon_table, left_on="transcript_id_full",
                       right_on="transcript_id", how="inner")
    print("  using versionless transcript IDs", file=sys.stderr)
    return m6.join(exon_table, on="transcript_id_base", how="inner")


def to_genomic(joined: pl.DataFrame) -> pl.DataFrame:
    """Map transcript_position to a genomic coordinate.

    Plus strand:  exon_g_start + offset
    Minus strand: exon_g_end - offset - 1
    """
    in_exon = joined.filter(
        (pl.col("transcript_position") >= pl.col("exon_t_start"))
        & (pl.col("transcript_position") < pl.col("exon_t_end"))
    )
    print(f"  {in_exon.height:,} rows land inside an exon", file=sys.stderr)
    if in_exon.height == 0:
        raise RuntimeError("no transcript positions fall inside any exon")

    offset = pl.col("transcript_position") - pl.col("exon_t_start")
    return in_exon.with_columns(
        pl.when(pl.col("strand") == "+")
          .then(pl.col("exon_g_start") + offset)
          .otherwise(pl.col("exon_g_end") - offset - 1)
          .alias("start")
    ).with_columns((pl.col("start") + 1).alias("end"))


def validate_against_reference(df: pl.DataFrame, reference: str, seed: int = 0) -> None:
    """Check that the reference 5-mer at each mapped position equals the kmer
    m6anet reported. Raises if the match rate is low, and reports the offset
    that would fix it."""
    n = min(KMER_CHECK_N, df.height)
    sample = df.sample(n=n, seed=seed)
    k_len = len(sample["kmer"][0])
    flank = k_len // 2

    matched = 0
    checked = 0
    offset_hits: dict[int, int] = defaultdict(int)
    with pysam.FastaFile(reference) as fa:
        refs = set(fa.references)
        for row in sample.iter_rows(named=True):
            chrom, pos, strand, kmer = row["chrom"], row["start"], row["strand"], row["kmer"]
            if chrom not in refs:
                continue
            checked += 1
            for shift in range(-flank * 2, flank * 2 + 1):
                lo, hi = pos - flank + shift, pos + flank + shift + 1
                if lo < 0 or hi > fa.get_reference_length(chrom):
                    continue
                seq = fa.fetch(chrom, lo, hi).upper()
                if strand == "-":
                    seq = revcomp(seq)
                if seq == kmer.upper():
                    offset_hits[shift] += 1
                    if shift == 0:
                        matched += 1
                    break

    if checked == 0:
        raise RuntimeError("no sampled rows had a contig present in the reference")

    rate = matched / checked
    print(f"  reference kmer check: {matched:,}/{checked:,} exact ({rate:.1%})",
          file=sys.stderr)
    if rate >= MIN_KMER_MATCH:
        return

    best = max(offset_hits, key=offset_hits.get) if offset_hits else None
    detail = ""
    if best not in (None, 0):
        detail = (f" A shift of {best:+d} matches {offset_hits[best]:,}/{checked:,} "
                  f"rows, so transcript_position is offset by {best:+d} relative to "
                  "what this script assumes.")
    raise RuntimeError(
        f"only {rate:.1%} of sampled positions match the reported kmer "
        f"(need {MIN_KMER_MATCH:.0%}).{detail}"
    )


OUTPUT_COLS = [
    "chrom", "start", "end", "strand", "mod_code",
    "score", "mod_percent",
    "transcript_id", "transcript_id_full", "transcript_position",
    "probability_modified", "mod_ratio", "n_reads", "kmer",
]


def convert(m6anet_path: str, exon_table: pl.DataFrame, reference: str,
            out_path: str, keep_dup: str = "max_prob") -> pl.DataFrame:
    print(f"\n-> {m6anet_path}", file=sys.stderr)
    m6 = read_m6anet(m6anet_path)
    out = to_genomic(join_exons(m6, exon_table))

    out = out.with_columns([
        pl.lit("a").alias("mod_code"),          # m6anet calls m6A only
        (pl.col("mod_ratio") * 100.0).alias("mod_percent"),
        pl.col("n_reads").alias("score"),
    ]).select(OUTPUT_COLS)

    validate_against_reference(out, reference)

    if keep_dup == "max_prob":
        n_before = out.height
        out = (
            out.sort("probability_modified", descending=True, nulls_last=True)
               .unique(subset=["chrom", "start", "strand"], keep="first",
                       maintain_order=True)
        )
        print(f"  deduplicated {n_before:,} -> {out.height:,} "
              f"({n_before - out.height:,} positions reachable via multiple "
              "transcripts)", file=sys.stderr)

    out.write_csv(out_path, separator="\t")
    print(f"  -> {out_path}", file=sys.stderr)
    return out



# Self-test
def _self_test() -> None:
    """
    Exercise the strand arithmetic on a synthetic minus-strand transcript.
    """
    exon_table = pl.DataFrame({
        "transcript_id": ["T1", "T1"],
        "transcript_id_base": ["T1", "T1"],
        "chrom": ["chr1", "chr1"],
        "strand": ["-", "-"],
        "exon_g_start": [200, 100],
        "exon_g_end": [210, 110],
        "exon_t_start": [0, 10],
        "exon_t_end": [10, 20],
    }, schema={
        "transcript_id": pl.String, "transcript_id_base": pl.String,
        "chrom": pl.String, "strand": pl.String,
        "exon_g_start": pl.Int64, "exon_g_end": pl.Int64,
        "exon_t_start": pl.Int64, "exon_t_end": pl.Int64,
    })
    queries = pl.DataFrame({
        "transcript_id_base": ["T1"] * 4,
        "transcript_position": [0, 5, 10, 15],
    })
    got = to_genomic(
        queries.join(exon_table, on="transcript_id_base", how="inner")
    ).sort("transcript_position")["start"].to_list()
    # t=0 is the 3'-most base of the genomically higher exon: 209.
    assert got == [209, 204, 109, 104], f"minus strand: {got}"

    plus_exons = pl.DataFrame({
        "transcript_id": ["T2"], "transcript_id_base": ["T2"],
        "chrom": ["chr1"], "strand": ["+"],
        "exon_g_start": [1000], "exon_g_end": [1010],
        "exon_t_start": [0], "exon_t_end": [10],
    }, schema=exon_table.schema)
    plus_q = pl.DataFrame({
        "transcript_id_base": ["T2", "T2"],
        "transcript_position": [0, 5],
    })
    got2 = to_genomic(
        plus_q.join(plus_exons, on="transcript_id_base", how="inner")
    ).sort("transcript_position")["start"].to_list()
    assert got2 == [1000, 1005], f"plus strand: {got2}"
    print("self-test passed", file=sys.stderr)



# CLI
def main() -> int:
    p = argparse.ArgumentParser(
        description="Convert m6anet site probabilities to genomic coordinates."
    )
    p.add_argument("-i", "--input", nargs="+", help="m6anet data.site_proba.csv file(s)")
    p.add_argument("-g", "--gtf", help="GTF matching the m6anet reference transcriptome")
    p.add_argument("-ref", "--reference", help="genome FASTA, for the kmer check")
    p.add_argument("-o", "--output-dir", default="m6anet_genomic")
    p.add_argument("--names", nargs="+",
                   help="output sample names, one per input. Defaults to the "
                        "grandparent directory name of each input file.")
    p.add_argument("--cache", help="parquet cache for the exon table")
    p.add_argument("--keep-dup", default="max_prob", choices=["max_prob", "all"])
    p.add_argument("--selftest", action="store_true")
    args = p.parse_args()

    if args.selftest:
        _self_test()
        return 0
    if not (args.gtf and args.input and args.reference):
        p.error("-g, -i and -ref are required unless --selftest")
    if args.names and len(args.names) != len(args.input):
        p.error("--names must have one entry per --input")

    Path(args.output_dir).mkdir(parents=True, exist_ok=True)
    cache_path = args.cache or f"{Path(args.gtf).with_suffix('')}.exons.parquet"
    if Path(cache_path).exists():
        print(f"exon cache: {cache_path}", file=sys.stderr)
        exon_table = pl.read_parquet(cache_path)
    else:
        exon_table = build_exon_table(args.gtf)
        exon_table.write_parquet(cache_path, compression="zstd")
        print(f"cached exon table: {cache_path}", file=sys.stderr)

    rc = 0
    for idx, in_path in enumerate(args.input):
        if not Path(in_path).exists():
            print(f"missing: {in_path}", file=sys.stderr)
            rc = 1
            continue
        name = args.names[idx] if args.names else Path(in_path).parent.parent.name
        out_path = Path(args.output_dir) / f"{name}.genomic.tsv"
        try:
            convert(in_path, exon_table, args.reference, str(out_path),
                    keep_dup=args.keep_dup)
        except Exception as e:
            print(f"failed on {in_path}: {e}", file=sys.stderr)
            traceback.print_exc(file=sys.stderr)
            rc = 1
    return rc


if __name__ == "__main__":
    sys.exit(main())