# DehostOne

**Reference-free host-read depletion for short-read animal metagenomes.**

Given per-pair bacterial probabilities from the [BBERT](https://github.com/AmirErez/BBERT)
short-read DNA language model, DehostOne removes the read pairs that do not look bacterial —
which, in a host-contaminated metagenome, is where the host reads end up. **No host reference
genome is required at any step.** The filter itself is pure Python (standard library only).

This repository accompanies a manuscript that characterises *when* such a filter is usable
(see "Operating envelope" below). It contains the code, the self-test and a small example;
it does **not** redistribute the BBERT model weights (see "Getting the model").

## What it is for — and what it is not

Use it when:

* the host species has **no conspecific or same-order reference genome** — if one exists, plain
  alignment with Bowtie2 is better on both recall and microbial retention;
* reads have **≥ 100 bp of usable sequence** (the model reads only the first 100 bp; shorter
  reads degrade sharply);
* host content is **above roughly 10%** — below that the filter costs about as much time as it
  saves.

It **will** delete non-bacterial microbial taxa at higher rates than bacteria, because the
underlying model only asks "bacterial or not". Fungi and viruses are therefore not preserved;
do not use it where non-bacterial retention is the point of the study.

## Repository layout

```
deplete_host.py          # the filter (pure Python, standard library only)
run_pipeline.py          # one-command pipeline: BBERT inference -> mate average -> filter
dehostone.sh / .bat      # thin launchers
tests/test_smoke.py      # self-test with known ground truth (no model needed)
examples/                # how the example data was generated
example_R1/R2.fastq.gz   # 2,000 SYNTHETIC read pairs for --example (no real sample data)
requirements.txt         # dependencies for the full pipeline (not for the filter)
LICENSE                  # MIT (this work)
LICENSE_BBERT            # BBERT's MIT licence (Amir Erez)
CITATION.cff             # how to cite
README_package.md        # README of the self-contained release bundle
```

## Quick start (no model required)

```bash
python3 tests/test_smoke.py        # 20 deleted / 80 kept, ids verified, report consistent
```

Score-only mode (if you already have a score table):

```bash
python3 deplete_host.py --scores scores.tsv.gz --threshold 0.30
```

Filtering with a score table and FASTQ:

```bash
python3 deplete_host.py \
    --scores   scores.tsv.gz \
    --fastq-r1 sample_R1.fastq.gz \
    --fastq-r2 sample_R2.fastq.gz \
    --out-r1   kept_R1.fastq.gz \
    --out-r2   kept_R2.fastq.gz \
    --report   sample.deplete_report.json \
    --threshold 0.30
```

Output naming controls compression: end the output name with `.gz` to gzip (level 1), otherwise
plain FASTQ is written. A JSON report is always written and carries `tool`, `tool_version`,
`threshold`, `pairs_scored`, `pairs_missing_score`, `deleted_fraction` and an
`applicability_check` field that warns when the deleted fraction falls outside the validated
range.

## Getting the model (for the full pipeline)

`run_pipeline.py` runs BBERT inference for you, but the weights are not in this repository.

1. **Release bundle** (easiest): download the `DehostOne v1.1` bundle from this repository's
   Releases page. It is self-contained (code + weights + example) and needs no separate BBERT
   installation; `bash dehostone.sh --example` runs end to end.
2. **Upstream BBERT**: install [BBERT](https://github.com/AmirErez/BBERT) yourself and follow
   its instructions, then call `deplete_host.py` with the score table it produces.

BBERT is MIT-licensed (Copyright 2025 Amir Erez). Its code and weights are redistributed only
in the release bundle, with its licence and citation included; nothing here claims authorship
of the model.

## Input formats

**Scores** — TSV (optionally `.gz`), **first row a header** with a `pair_id` column and a score
column (`mean_score` or `bact_prob`). Extra columns are ignored. A header row is mandatory.

**FASTQ** — paired R1/R2, plain or `.gz`, in the same pair order as the score table. The tool
probes the first 1,000 pairs and streams both files in lockstep when the order matches
(constant memory), otherwise it falls back to loading the scores into a dict.

## Choosing the threshold

A single fixed threshold is enough; operating characteristics are nearly independent of host
content. Two settings are validated:

| threshold | host recall | microbial loss | when |
|---|---|---|---|
| **0.30** | 0.9156–0.9286 | 2.34–3.82% | rodent cohort; maximum microbial retention |
| **0.35** | 0.9130–0.9463 (all 35 simulated conditions ≥ 0.90) | 2.00–5.40% | cross-species; safety margin |

0.35 was not tuned on the species it is evaluated on: leave-one-species-out selection picked it
in all five folds.

## Operating envelope (what the manuscript shows)

| setting | result |
|---|---|
| 9 real rodent gut samples (3 species), τ = 0.30 | recall 0.9156–0.9286; microbial loss 2.34–3.82% |
| 9 samples × **2,000,000 pairs**, window-averaged scores | recall **+2.76 pp**, loss **−0.67 pp**, 9/9 samples improve |
| 35 simulated conditions (5 mammalian orders × 7 host fractions), τ = 0.35 | recall 0.9130–0.9463 in **35/35** |
| host content 1% → 95% | recall varies by 0.0114 — essentially flat |
| vs Bowtie2 with a same-species reference | Bowtie2 wins (recall 1.0000, loss ≈ 0) |
| vs Bowtie2 with a same-order reference | Bowtie2 wins (recall 0.9547–0.9577) |
| vs Bowtie2 with a different-order reference | Bowtie2 collapses to 0.2733–0.3037; this tool holds ≈ 0.90 |
| vs a human-centric reference-free model at matched recall | 2.914% vs 50.56% median microbial loss |
| abstaining on the most uncertain 10% of pairs | catches **59.7%** of all decision errors |
| speed (downstream + filtering, excluding score generation) | 5.36× at 89% host; 2.92× at 75%; 1.12× at 7.9% |

Speed was measured against Bowtie2 on a 300-genome microbial index, 2,000,000 pairs, three
replicates, median reported. Score generation itself costs about as much as that downstream
run, so the speed-up is realised only when the downstream step is slower than inference.

## Limitations

1. **The model reads only the first 100 bp of each read.** 150 bp and 250 bp inputs are scored
   on the same evidence as 100 bp. Scoring each read in overlapping windows and averaging
   recovers the discarded tail (see the manuscript); this repository's `deplete_host.py` takes
   one score per pair, so window averaging is done upstream.
2. Reads shorter than 100 bp degrade sharply (mean recall 0.6313 at 50 bp, 0.8390 at 75 bp,
   0.9034 at 100 bp).
3. Non-bacterial microbial taxa are deleted at much higher rates than bacteria — a structural
   consequence of a one-versus-rest model, not a tuning problem.
4. Cross-species validation used simulated reads from public assemblies, not real non-rodent
   samples.
5. Below ~10% host content the filter is not worth running.

## License

MIT — see `LICENSE` (Copyright (c) 2026 郑修扬). BBERT's own MIT licence is in
`LICENSE_BBERT`; the model is used unmodified and is not our work.

## Citation

The complete release bundle is archived at **doi:10.6084/m9.figshare.35234149**; the code lives at https://github.com/2531867006/dehostone. Cite this repository (see `CITATION.cff`), the archived bundle if you used it, **and** BBERT:

```
Alekhin D, Alon M, Sidi T, Mazeh SP, Carmi G, Finkel OM, Erez A. Fast and accurate taxonomic
domain assignment of short metagenomic reads using BBERT. Nucleic Acids Res. 2026;54(19).
doi:10.1093/nar/gkag1002
```
