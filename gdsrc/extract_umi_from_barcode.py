#!/usr/bin/env python3
# extract_umi_from_barcode.py (final correct version)
# Put UMI into header as "_UMIsequence" (NO "UMI:" tag)
# Remove primer + barcode + umi from R1 sequence; keep only TARGET
# R2 sequence unchanged; header synchronized

import gzip
from argparse import ArgumentParser

def open_maybe_gz(p, mode='rt'):
    return gzip.open(p, mode) if p.endswith('.gz') else open(p, mode)

def open_write_maybe_gz(p):
    return gzip.open(p, 'wt') if p.endswith('.gz') else open(p, 'w')

def process_pair(in_r1, in_r2, out_r1, out_r2, skip_primer=20, barcode_len=24, umi_len=8):
    need = barcode_len + umi_len

    with open_maybe_gz(in_r1, 'rt') as f1, \
         open_maybe_gz(in_r2, 'rt') as f2, \
         open_write_maybe_gz(out_r1) as o1, \
         open_write_maybe_gz(out_r2) as o2:

        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline().rstrip()
            f1.readline()  # plus
            q1 = f1.readline().rstrip()

            h2 = f2.readline()
            s2 = f2.readline().rstrip()
            f2.readline()  # plus
            q2 = f2.readline().rstrip()

            # remove newline from header
            h1 = h1.rstrip()
            h2 = h2.rstrip()

            # skip primer
            if len(s1) <= skip_primer:
                continue

            seq_after = s1[skip_primer:]
            qual_after = q1[skip_primer:]

            if len(seq_after) < need:
                continue

            # extract umi
            umi = seq_after[barcode_len:barcode_len + umi_len]

            # target sequence only
            target_seq = seq_after[barcode_len + umi_len:]
            target_qual = qual_after[barcode_len + umi_len:]

            # new headers: append "_UMI" without label
            new_h1 = f"{h1}_{umi}"
            new_h2 = f"{h2}_{umi}"

            # write R1
            o1.write(new_h1 + "\n")
            o1.write(target_seq + "\n+\n" + target_qual + "\n")

            # write R2 (seq unchanged)
            o2.write(new_h2 + "\n")
            o2.write(s2 + "\n+\n" + q2 + "\n")


if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('--r1', required=True)
    p.add_argument('--r2', required=True)
    p.add_argument('--out_r1', required=True)
    p.add_argument('--out_r2', required=True)
    p.add_argument('--skip_primer', type=int, default=20)
    p.add_argument('--barcode_len', type=int, default=24)
    p.add_argument('--umi_len', type=int, default=8)
    args = p.parse_args()

    process_pair(args.r1, args.r2, args.out_r1, args.out_r2,
                 skip_primer=args.skip_primer,
                 barcode_len=args.barcode_len,
                 umi_len=args.umi_len)
