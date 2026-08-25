#!/usr/bin/env python3
"""
paf_filter.py - Filter minimap2 PAF alignments by query length and alignment length.

Replicates ecc_finder map-ont.py read_genome_alignments:
  - min_aln:  reference-span (rend-rstart) >= min_aln (default 200)
  - min_qlen: query length >= min_qlen (default 200)

Output: 6-col BED: refID, rstart, rend, queryID, qlen, direction
"""
import argparse
import sys


def main():
    parser = argparse.ArgumentParser(description='Filter minimap2 PAF alignments')
    parser.add_argument('--paf', required=True, help='Input PAF file')
    parser.add_argument('--out', required=True, help='Output BED (refID,rstart,rend,queryID,qlen,direction)')
    parser.add_argument('--min-query', type=int, default=200, help='Minimum query length [200]')
    parser.add_argument('--min-align', type=int, default=200, help='Minimum alignment (ref-span) length [200]')
    args = parser.parse_args()

    n_total = 0
    n_kept = 0
    with open(args.paf) as f, open(args.out, 'w') as out:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 12:
                continue
            n_total += 1
            qlen = int(parts[1])
            rstart = int(parts[7])
            rend = int(parts[8])
            rdis = rend - rstart
            if rdis < args.min_align:
                continue
            if qlen < args.min_query:
                continue
            out.write('\t'.join([parts[5], str(rstart), str(rend), parts[0], str(qlen), parts[4]]) + '\n')
            n_kept += 1
    print(f'paf_filter: kept {n_kept}/{n_total} alignments', file=sys.stderr)


if __name__ == '__main__':
    main()
