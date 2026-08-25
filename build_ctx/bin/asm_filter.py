#!/usr/bin/env python3

"""
asm_filter.py — Filter assembly contigs for eccDNA candidates.

Input:
  --assembly     Assembly FASTA file (from unicycler or other assembler)
  --prefix       Output prefix

Output:
  {prefix}.fasta    Filtered eccDNA candidate contigs

Filtering criteria:
  1. Minimum length: contigs shorter than --min_length are discarded
  2. Circular status: if --require-circular, only contigs with "circular=true"
     in the unicycler header are kept
  3. Edge coverage: contigs with uneven k-mer coverage at boundaries
     may be flagged but are not filtered by default
"""

import argparse
import os
import re
import sys


def log(msg):
    sys.stderr.write(f"[asm_filter] {msg}\n")
    sys.stderr.flush()


def parse_args():
    parser = argparse.ArgumentParser(
        description="Filter assembled contigs for eccDNA candidates"
    )
    parser.add_argument(
        "--assembly", required=True,
        help="Assembly FASTA file"
    )
    parser.add_argument(
        "--prefix", default="eccDNA_asm",
        help="Output prefix [eccDNA_asm]"
    )
    parser.add_argument(
        "--min-length", type=int, default=500,
        help="Minimum contig length in bp [500]"
    )
    parser.add_argument(
        "--require-circular", action="store_true", default=False,
        help="Require contigs to be marked circular (unicycler header) [off]"
    )
    parser.add_argument(
        "--max-length", type=int, default=0,
        help="Maximum contig length in bp (0 = no limit) [0]"
    )
    return parser.parse_args()


def parse_fasta(path):
    """Read a FASTA file, yield (header, sequence) tuples."""
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Assembly file not found: {path}")

    header = None
    seq_parts = []
    with open(path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield (header, "".join(seq_parts))
                header = line
                seq_parts = []
            else:
                seq_parts.append(line)
        if header is not None:
            yield (header, "".join(seq_parts))


def is_circular(header):
    """Check if unicycler header marks this contig as circular."""
    return "circular=true" in header.lower()


def filter_contigs(assembly_path, min_length, max_length, require_circular):
    """Filter contigs and return kept + stats."""
    kept = []
    total = 0
    too_short = 0
    too_long = 0
    not_circular = 0

    log(f"Reading assembly: {assembly_path}")

    for header, seq in parse_fasta(assembly_path):
        total += 1
        seq_len = len(seq)

        if seq_len < min_length:
            too_short += 1
            continue

        if max_length > 0 and seq_len > max_length:
            too_long += 1
            continue

        if require_circular and not is_circular(header):
            not_circular += 1
            continue

        kept.append((header, seq))

    log(f"Total contigs:        {total}")
    log(f"Too short (<{min_length}):   {too_short}")
    if max_length > 0:
        log(f"Too long (>{max_length}):    {too_long}")
    if require_circular:
        log(f"Not circular:         {not_circular}")
    log(f"Kept:                 {len(kept)}")

    if kept:
        lengths = [len(s) for _, s in kept]
        log(f"Length range:         {min(lengths)} - {max(lengths)} bp")
        log(f"Median length:        {sorted(lengths)[len(lengths)//2]} bp")
        log(f"Total bases:          {sum(lengths)}")

    return kept


def write_fasta(contigs, prefix):
    """Write filtered contigs to FASTA."""
    fasta_path = f"{prefix}.fasta"
    with open(fasta_path, "w") as fh:
        for header, seq in contigs:
            fh.write(f"{header}\n")
            # Wrap sequence at 60 chars
            for i in range(0, len(seq), 60):
                fh.write(f"{seq[i:i+60]}\n")
    log(f"Wrote {len(contigs)} contigs to {fasta_path}")


def main():
    args = parse_args()

    log(f"Assembly file:   {args.assembly}")
    log(f"Min length:      {args.min_length}")
    log(f"Max length:      {args.max_length if args.max_length > 0 else 'unlimited'}")
    log(f"Require circular: {args.require_circular}")
    log(f"Prefix:          {args.prefix}")

    contigs = filter_contigs(
        args.assembly, args.min_length, args.max_length, args.require_circular
    )

    if not contigs:
        log("WARNING: No contigs passed filters. Writing empty output file.")
        open(f"{args.prefix}.fasta", "w").close()
        return

    write_fasta(contigs, args.prefix)


if __name__ == "__main__":
    main()
