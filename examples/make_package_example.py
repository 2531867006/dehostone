#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate the two example FASTQ files shipped with the package (synthetic, no real data).

Why this exists: the example used by `run_pipeline.py --example` must not contain any
reads from a real sample. This script produces a purely synthetic 2,000-pair, 150 bp
paired-end example with the truth encoded in the read identifiers
(`pair<NNNN>/1` : `pair<NNNN>/2`), host-like pairs being the first 600.

Output (written next to the repository root):
  example_R1.fastq.gz
  example_R2.fastq.gz

Usage:
  python3 examples/make_package_example.py
"""
import gzip
import os
import random

OUT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N_PAIRS = 2000
N_HOST = 600          # first 600 pairs are "host-like" (low bacterial score)
LEN = 150
BASES = "ACGT"


def rand_seq(rng, n):
    # 轻微偏置，避免 poly-A 等极端序列
    w = [0.26, 0.24, 0.24, 0.26]
    return "".join(rng.choices(BASES, weights=w, k=n))


def main():
    rng = random.Random(20261206)
    path1 = os.path.join(OUT_DIR, "example_R1.fastq.gz")
    path2 = os.path.join(OUT_DIR, "example_R2.fastq.gz")
    qual = "I" * LEN
    with gzip.open(path1, "wt", compresslevel=6) as f1, gzip.open(path2, "wt", compresslevel=6) as f2:
        for i in range(N_PAIRS):
            seq1, seq2 = rand_seq(rng, LEN), rand_seq(rng, LEN)
            tag = "host" if i < N_HOST else "microbe"
            f1.write(f"@pair{i:04d}/1 {tag}\n{seq1}\n+\n{qual}\n")
            f2.write(f"@pair{i:04d}/2 {tag}\n{seq2}\n+\n{qual}\n")
    print(f"wrote {path1} and {path2}: {N_PAIRS} synthetic pairs, {LEN} bp, "
          f"{N_HOST} host-like (truth in read ids)")


if __name__ == "__main__":
    main()
