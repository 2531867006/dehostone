#!/usr/bin/env python3
"""Write a tiny synthetic example (score table + paired FASTQ) so the tool can be tried
immediately without any real data.

Creates example_out/{scores.tsv,reads_R1.fq,reads_R2.fq} with 200 pairs, 30% of them
host-like (low score). Truth is in the ids: pair<NNN> hosts are pair0000-pair0059.
"""
import os
import random

OUT = "example_out"
N = 200
N_HOST = 60


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = random.Random(7)
    with open(f"{OUT}/scores.tsv", "w") as fs, \
         open(f"{OUT}/reads_R1.fq", "w") as f1, \
         open(f"{OUT}/reads_R2.fq", "w") as f2:
        fs.write("pair_id\tmean_score\n")
        for i in range(N):
            rid = f"pair{i:04d}"
            score = rng.uniform(0.0, 0.25) if i < N_HOST else rng.uniform(0.55, 1.0)
            fs.write(f"{rid}\t{score:.4f}\n")
            s1 = "".join(rng.choice("ACGT") for _ in range(150))
            s2 = "".join(rng.choice("ACGT") for _ in range(150))
            f1.write(f"@{rid}/1\n{s1}\n+\n{'I' * 150}\n")
            f2.write(f"@{rid}/2\n{s2}\n+\n{'I' * 150}\n")
    print(f"wrote {OUT}/scores.tsv, {OUT}/reads_R1.fq, {OUT}/reads_R2.fq")


if __name__ == "__main__":
    main()
