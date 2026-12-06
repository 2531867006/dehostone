#!/usr/bin/env bash
# End-to-end demo on synthetic data: generate -> filter -> inspect the report.
set -euo pipefail
cd "$(dirname "$0")/.."

python3 examples/make_example.py

python3 deplete_host.py \
    --scores   example_out/scores.tsv \
    --fastq-r1 example_out/reads_R1.fq \
    --fastq-r2 example_out/reads_R2.fq \
    --out-r1   example_out/kept_R1.fq \
    --out-r2   example_out/kept_R2.fq \
    --report   example_out/report.json \
    --threshold 0.30

echo "--- kept pair count ---"
echo $(( $(wc -l < example_out/kept_R1.fq) / 4 ))
echo "--- report ---"
cat example_out/report.json
