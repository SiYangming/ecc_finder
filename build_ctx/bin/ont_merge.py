#!/usr/bin/env python3
"""
ont_merge.py - Merge Genrich enrichment sites with unit-read alignments (ONT map).

Replicates ecc_finder map-ont.py (bedtools intersect + groupby + coverage chain):
  1. site.bed ∩ paf.bed -wao -f min_bound  → per-site (count_distinct reads, sum)
  2. keep sites with read count > 2
  3. bedtools coverage -counts -f min_bound → final counts
Output: {prefix}.csv (refID,rstart,rend,read_count)  and {prefix}.fasta
"""
import argparse
import os
import subprocess
import sys

from pybedtools import BedTool


def log(msg):
    sys.stderr.write(f"[ont_merge] {msg}\n")
    sys.stderr.flush()


def main():
    parser = argparse.ArgumentParser(description='Merge Genrich sites with unit-read PAF alignments')
    parser.add_argument('--site', required=True, help='Genrich enrichment sites BED (chr,start,end)')
    parser.add_argument('--paf-bed', required=True, help='filtered PAF BED (refID,rstart,rend,queryID,qlen,direction)')
    parser.add_argument('--ref', required=True, help='Reference genome FASTA')
    parser.add_argument('--prefix', default='ecc.ont', help='Output prefix [ecc.ont]')
    parser.add_argument('--min-bound', type=float, default=0.8, help='Boundary coverage fraction [0.8]')
    args = parser.parse_args()

    # step 1+2: site ∩ paf.bed -wao -f min_bound, groupby count_distinct+sum, keep reads>2
    tmp1 = f"{args.prefix}.paf.bed.tmp1"
    tmp2 = f"{args.prefix}.paf.bed.tmp2"
    site = BedTool(args.site)
    paf = BedTool(args.paf_bed)
    inter = site.intersect(paf, wao=True, f=args.min_bound, nonamecheck=True)
    if inter.count() == 0:
        log('No site overlaps found; writing empty outputs.')
        open(f"{args.prefix}.csv", 'w').close()
        open(f"{args.prefix}.fasta", 'w').close()
        sys.exit(0)
    df = inter.to_dataframe(
        names=['chrom', 'start', 'end', 'p_chrom', 'p_start', 'p_end',
               'p_name', 'p_qlen', 'p_dir', 'overlap']
    )
    # count distinct read ids (p_name) + sum of overlap lengths per site
    g = df.groupby(['chrom', 'start', 'end']).agg(
        n_reads=('p_name', 'nunique'),
        sum_ovl=('overlap', 'sum'),
    ).reset_index()
    g = g[g['n_reads'] > 2].reset_index(drop=True)
    g.to_csv(tmp2, sep='\t', header=False, index=False)

    # step 3: bedtools coverage -counts
    if g.empty:
        open(f"{args.prefix}.csv", 'w').close()
        log('No sites passed read-count filter.')
    else:
        tmp = f"{args.prefix}.sites.bed"
        g[['chrom', 'start', 'end']].to_csv(tmp, sep='\t', header=False, index=False)
        cov = BedTool(tmp).coverage(paf, counts=True, nonamecheck=True)
        cov.saveas(f"{args.prefix}.csv")
        os.remove(tmp)
        log(f'Coverage table written: {args.prefix}.csv')

    # extract sequences from coverage table (first 3 cols)
    try:
        import pandas as pd
        df = pd.read_csv(f"{args.prefix}.csv", sep='\t', header=None)
        if df.empty:
            open(f"{args.prefix}.fasta", 'w').close()
        else:
            bed = f"{args.prefix}.tmp.bed"
            df[[0, 1, 2]].to_csv(bed, sep='\t', header=False, index=False)
            subprocess.run(['bedtools', 'getfasta', '-fi', args.ref, '-bed', bed,
                            '-fo', f"{args.prefix}.fasta", '-nameOnly'], check=True)
            os.remove(bed)
    except Exception as e:
        log(f'fasta extraction skipped: {e}')


if __name__ == '__main__':
    main()
