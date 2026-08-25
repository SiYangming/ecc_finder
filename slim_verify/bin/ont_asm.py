#!/usr/bin/env python3
"""
ont_asm.py - Remove singletons from cd-hit-est clustered consensus sequences.

Replicates ecc_finder asm-ont.py:
  cd-hit-est produces {prefix}.cluster (representative fasta) + {prefix}.cluster.clstr
  clusters with a single member (size 1) are dropped; output is the non-singleton fasta.
"""
import argparse
import sys


def parse_clstr(clstr_path):
    """Return set of representative sequence names that have >1 members."""
    non_singleton = set()
    cur_rep = None
    cur_n = 0
    with open(clstr_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>Cluster'):
                # finalize previous cluster
                if cur_rep is not None and cur_n > 1:
                    non_singleton.add(cur_rep)
                cur_rep = None
                cur_n = 0
            else:
                # entry like: 0	245aa, >read1... *
                if '>Consens' in line or '>' in line:
                    # member entry
                    cur_n += 1
                    if '*' in line:
                        rep = line.split('>', 1)[1].split('...')[0]
                        cur_rep = rep
        if cur_rep is not None and cur_n > 1:
            non_singleton.add(cur_rep)
    return non_singleton


def main():
    parser = argparse.ArgumentParser(description='Remove singletons from cd-hit output')
    parser.add_argument('--cluster', required=True, help='cd-hit-est output fasta (representatives)')
    parser.add_argument('--clstr', required=True, help='cd-hit-est .clstr file')
    parser.add_argument('--prefix', default='ecc.ont', help='Output prefix')
    args = parser.parse_args()

    keep = parse_clstr(args.clstr)
    out_path = f"{args.prefix}.fasta"
    n_kept = 0
    with open(args.cluster) as f_in, open(out_path, 'w') as f_out:
        write = False
        for line in f_in:
            if line.startswith('>'):
                name = line[1:].strip().split()[0]
                write = name in keep
                if write:
                    n_kept += 1
                    f_out.write(line)
            elif write:
                f_out.write(line)
    print(f'ont_asm: kept {n_kept} non-singleton clusters -> {out_path}', file=sys.stderr)


if __name__ == '__main__':
    main()
