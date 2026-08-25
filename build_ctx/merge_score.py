#!/usr/bin/env python3

"""
merge_score.py — Merge Genrich enrichment sites with split + discordant reads
and call eccDNA candidates (replicates ecc_finder map-sr.py run_intersect).

Input:
  --enrichment   Genrich enrichment sites BED (chr, start, end)
  --splitreads   split reads BED (chr, start, end, read_id, length)
  --discordant   discordant reads BED (chr, start, end, read_id, length)
  --ref          Reference genome FASTA
  --prefix       Output prefix

Output:
  {prefix}.csv       header-less 6 cols: chr, start, end, num_s, num_d, len
  {prefix}.fasta     eccDNA candidate sequences extracted from reference

Candidate logic (== map-sr.py run_intersect):
  site ∩ split  → count_distinct reads  (num_s)
  site ∩ disc   → count_distinct reads  (num_d)
  inner merge on (chr,start,end)          (both evidences required)
  keep sites with num_s - min_reads >= 0
"""

import argparse
import os
import subprocess
import sys

import pandas as pd
from pybedtools import BedTool


def log(msg):
    sys.stderr.write(f"[merge_score] {msg}\n")
    sys.stderr.flush()


def parse_args():
    parser = argparse.ArgumentParser(
        description="Merge enrichment sites and split/discordant reads into eccDNA candidates"
    )
    parser.add_argument("--enrichment", required=True,
                        help="Genrich enrichment sites BED (chr, start, end)")
    parser.add_argument("--splitreads", required=True,
                        help="split reads BED (chr, start, end, read_id, ...)")
    parser.add_argument("--discordant", default=None,
                        help="discordant reads BED (chr, start, end, read_id, ...)")
    parser.add_argument("--ref", required=True, help="Reference genome FASTA")
    parser.add_argument("--prefix", default="candidates", help="Output prefix [candidates]")
    parser.add_argument("--min-reads", type=int, default=5,
                        help="Minimum split-read count to keep a candidate [5]")
    return parser.parse_args()


def intersect_count(enrich_path, evid_path):
    """site ∩ evidence → per-site distinct read count (chr, start, end, n)."""
    if not os.path.isfile(evid_path) or os.path.getsize(evid_path) == 0:
        log(f"Evidence file empty/missing: {evid_path}")
        return pd.DataFrame(columns=["chrom", "start", "end", "n"])
    a = BedTool(enrich_path)
    b = BedTool(evid_path)
    res = a.intersect(b, wb=True, wa=True, nonamecheck=True)
    if res.count() == 0:
        return pd.DataFrame(columns=["chrom", "start", "end", "n"])
    df = res.to_dataframe(disable_auto_names=True)
    # wa -> all original cols of a (3), wb -> all original cols of b (>=6)
    df.columns = ["a_chrom", "a_start", "a_end"] + [f"b_f{i}" for i in range(len(df.columns) - 3)]
    df = df.rename(columns={"b_f3": "b_name"})
    g = df.groupby(["a_chrom", "a_start", "a_end"])["b_name"].nunique().reset_index()
    g.columns = ["chrom", "start", "end", "n"]
    return g


def main():
    args = parse_args()

    for path in [args.enrichment, args.splitreads, args.ref]:
        if not os.path.isfile(path):
            raise FileNotFoundError(f"File not found: {path}")

    num_s = intersect_count(args.enrichment, args.splitreads)
    log(f"Split-evidence sites: {len(num_s)}")

    if args.discordant:
        num_d = intersect_count(args.enrichment, args.discordant)
    else:
        num_d = pd.DataFrame(columns=["chrom", "start", "end", "n"])
    log(f"Discordant-evidence sites: {len(num_d)}")

    # inner merge: both evidences required (map-sr.py read_files)
    if num_s.empty or num_d.empty:
        df = pd.DataFrame(columns=["chrom", "start", "end", "num_s", "num_d", "length"])
    else:
        df = num_s.merge(num_d, on=["chrom", "start", "end"], how="inner",
                         suffixes=("_s", "_d"))
        df = df.rename(columns={"n_s": "num_s", "n_d": "num_d"})
        for col in ["start", "end", "num_s", "num_d"]:
            df[col] = df[col].astype(int)
        df["length"] = df["end"] - df["start"]
        df = df[df["num_s"] - args.min_reads >= 0].reset_index(drop=True)
        df = df[["chrom", "start", "end", "num_s", "num_d", "length"]]
    log(f"Candidates after inner merge + min_reads={args.min_reads}: {len(df)}")

    # header-less 6-col CSV (map-sr.py run_intersect output contract)
    df.to_csv(f"{args.prefix}.csv", header=False, index=False, sep="\t")

    # extract sequences
    if not df.empty:
        tmp_bed = f"{args.prefix}.tmp.bed"
        df[["chrom", "start", "end"]].to_csv(tmp_bed, sep="\t", header=False, index=False)
        cmd = ["bedtools", "getfasta", "-fi", args.ref, "-bed", tmp_bed,
               "-fo", f"{args.prefix}.fasta"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"bedtools getfasta failed:\n{r.stderr}")
        os.remove(tmp_bed)
    else:
        open(f"{args.prefix}.fasta", "w").close()

    log(f"Done. {len(df)} candidates written to {args.prefix}.csv")


if __name__ == "__main__":
    main()
