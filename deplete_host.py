#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""bbert-deplete: reference-free host read depletion from BBERT scores.

Design
------
BBERT outputs `bact_prob` per read (probability of being bacterial). The pair
score is the mean of R1/R2. A pair is called host when the score falls below a
threshold; its reads are then dropped.

The threshold is a single fixed value (default 0.30), because on 9 rodent
samples spanning 4.82%-96.03% host prevalence the operating characteristics were
nearly prevalence-independent:

    threshold 0.30 -> host recall 0.9156-0.9286, microbe loss 2.34%-3.82%

Performance
-----------
Scores and FASTQ are streamed in lockstep when their pair order matches (probed
on the first 1000 pairs), so nothing is held in memory. FASTQ is handled in
binary mode. A mismatch falls back to a dictionary lookup.

Inputs
------
  --scores   TSV(.gz) with columns: pair_id, mean_score   (extra columns ignored)
             or BBERT decisions TSV: pair_id, ..., mean_score (mean_score last)
  --fastq-r1 / --fastq-r2   paired FASTQ(.gz) to filter (optional)

Outputs
-------
  retained R1/R2 FASTQ (if fastq given)
  a report (text or json) with the counts and the expected operating point
"""
TOOL_NAME = "DehostOne"
TOOL_VERSION = "1.1"

import argparse
import gzip
import json
import sys

DEFAULT_THRESHOLD = 0.30
PROBE_N = 1000
COMPRESS_LEVEL = 1   # gzip level 1: ~24x faster than level 9, ~30% larger output


def open_bytes(path):
    return gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


class ScoreReader:
    """Streams (pair_id, score) from a score TSV without materialising it."""

    def __init__(self, path):
        self.path = path
        self._fh = None

    def __enter__(self):
        self._fh = open_text(self.path)
        header = self._fh.readline().rstrip("\n").split("\t")
        i_id = header.index("pair_id") if "pair_id" in header else 0
        if "mean_score" in header:
            i_score = header.index("mean_score")
        elif "bact_prob" in header:
            i_score = header.index("bact_prob")
        else:
            i_score = len(header) - 1
        self.i_id, self.i_score = i_id, i_score
        return self

    def __iter__(self):
        need = max(self.i_id, self.i_score)
        for line in self._fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= need:
                continue
            yield parts[self.i_id], float(parts[self.i_score])

    def __exit__(self, *exc):
        if self._fh:
            self._fh.close()


def iter_fastq_pairs(r1_path, r2_path, limit=None):
    """Yield (pair_id_bytes, rec1_bytes, rec2_bytes) from paired FASTQ."""
    f1, f2 = open_bytes(r1_path), open_bytes(r2_path)
    try:
        n = 0
        while True:
            h1 = f1.readline()
            if not h1:
                return
            rec1 = h1 + f1.readline() + f1.readline() + f1.readline()
            h2 = f2.readline()
            if not h2:
                return
            rec2 = h2 + f2.readline() + f2.readline() + f2.readline()
            # 与 run_pipeline 的 mate 归一化保持一致：
            # @x/1  @x/2  @x_R1  @x_R2  @x.R1  @x.R2  @x#0/1  都要归到 @x
            pid = h1[1:].split(None, 1)[0]
            if b"#" in pid and b"/" in pid.rsplit(b"#", 1)[1]:
                pid = pid.rsplit(b"#", 1)[0]
            else:
                for _suf in (b"/1", b"/2", b"_R1", b"_R2", b"_r1", b"_r2",
                             b".R1", b".R2", b"_1", b"_2"):
                    if pid.endswith(_suf):
                        pid = pid[:-len(_suf)]
                        break
            yield pid, rec1, rec2
            n += 1
            if limit is not None and n >= limit:
                return
    finally:
        f1.close()
        f2.close()


def order_matches(scores_path, r1_path, r2_path, n=PROBE_N):
    """Probe whether the score file and FASTQ pairs share the same pair order."""
    with ScoreReader(scores_path) as sr:
        sit = iter(sr)
        seen = 0
        for pid, _r1, _r2 in iter_fastq_pairs(r1_path, r2_path, limit=n):
            try:
                spid, _ = next(sit)
            except StopIteration:
                return False
            if spid.encode() != pid:
                return False
            seen += 1
        return seen > 0


def count_scores(scores_path, threshold):
    n = below = 0
    with ScoreReader(scores_path) as sr:
        for _pid, s in sr:
            n += 1
            if s < threshold:
                below += 1
    return n, below


def filter_lockstep(scores_path, r1, r2, out1, out2, threshold):
    """Single pass: count every score AND write retained pairs. Returns counters."""
    n_scored = below = 0
    kept = seen = missing = 0
    lvl = COMPRESS_LEVEL
    o1 = gzip.open(out1, "wb", compresslevel=lvl) if out1.endswith(".gz") else open(out1, "wb")
    o2 = gzip.open(out2, "wb", compresslevel=lvl) if out2.endswith(".gz") else open(out2, "wb")
    try:
        with ScoreReader(scores_path) as sr:
            sit = iter(sr)
            for pid, rec1, rec2 in iter_fastq_pairs(r1, r2):
                seen += 1
                spid, s = None, None
                while True:
                    try:
                        spid, s = next(sit)
                    except StopIteration:
                        break
                    if spid.encode() == pid:
                        break
                    missing += 1
                if s is None:
                    missing += 1
                    continue
                n_scored += 1
                if s < threshold:
                    below += 1
                    continue
                o1.write(rec1)
                o2.write(rec2)
                kept += 1
    finally:
        o1.close()
        o2.close()
    return seen, kept, missing, n_scored, below


def filter_dict(scores_path, r1, r2, out1, out2, threshold):
    scores = {}
    with ScoreReader(scores_path) as sr:
        for pid, s in sr:
            scores[pid] = s
    kept = seen = missing = 0
    n_scored = len(scores)
    below = sum(1 for v in scores.values() if v < threshold)
    lvl = COMPRESS_LEVEL
    o1 = gzip.open(out1, "wb", compresslevel=lvl) if out1.endswith(".gz") else open(out1, "wb")
    o2 = gzip.open(out2, "wb", compresslevel=lvl) if out2.endswith(".gz") else open(out2, "wb")
    try:
        for pid, rec1, rec2 in iter_fastq_pairs(r1, r2):
            seen += 1
            s = scores.get(pid.decode())
            if s is None:
                missing += 1
                continue
            if s < threshold:
                continue
            o1.write(rec1)
            o2.write(rec2)
            kept += 1
    finally:
        o1.close()
        o2.close()
    return seen, kept, missing, n_scored, below


def main():
    global COMPRESS_LEVEL
    ap = argparse.ArgumentParser(description="Reference-free host depletion from BBERT scores")
    ap.add_argument("--scores", required=True, help="TSV(.gz) with pair_id + mean_score/bact_prob")
    ap.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD,
                    help=f"delete when mean_score < threshold (default {DEFAULT_THRESHOLD})")
    ap.add_argument("--fastq-r1")
    ap.add_argument("--fastq-r2")
    ap.add_argument("--out-r1")
    ap.add_argument("--out-r2")
    ap.add_argument("--report")
    ap.add_argument("--compresslevel", type=int, default=COMPRESS_LEVEL,
                    help="gzip level for output FASTQ (default 1: fast, ~30%% larger than level 9)")
    args = ap.parse_args()
    COMPRESS_LEVEL = args.compresslevel

    # validated on 9 rodent gut samples at threshold 0.30
    VALID_LO, VALID_HI = 0.0858, 0.8938

    extra = {}
    if args.fastq_r1:
        if not args.fastq_r2:
            sys.exit("--fastq-r1 requires --fastq-r2")
        lockstep = order_matches(args.scores, args.fastq_r1, args.fastq_r2)
        if lockstep:
            seen, kept, missing, n_scored, below = filter_lockstep(
                args.scores, args.fastq_r1, args.fastq_r2,
                args.out_r1, args.out_r2, args.threshold)
        else:
            seen, kept, missing, n_scored, below = filter_dict(
                args.scores, args.fastq_r1, args.fastq_r2,
                args.out_r1, args.out_r2, args.threshold)
        extra = {"stream_mode": "lockstep" if lockstep else "dict",
                 "pairs_read": seen, "pairs_kept": kept,
                 "pairs_missing_score": missing,
                 "kept_fraction": round(kept / seen, 6) if seen else None}
    else:
        n_scored, below = count_scores(args.scores, args.threshold)
        extra = {"stream_mode": "score_only"}

    frac_del = below / n_scored if n_scored else 0
    speedup = 1 / (1 - frac_del) if frac_del < 1 else float("inf")

    if frac_del < VALID_LO:
        check = ("WARNING: deleted fraction below the validated range "
                 f"({VALID_LO:.2%}-{VALID_HI:.2%}); host content may be lower than any "
                 "sample we validated on. Treat the operating point as uncalibrated.")
    elif frac_del > VALID_HI:
        check = ("WARNING: deleted fraction above the validated range "
                 f"({VALID_LO:.2%}-{VALID_HI:.2%}); microbial content may be very low. "
                 "Check microbial retention before downstream analysis.")
    else:
        check = "OK (within the validated range)"

    # 已验证工作点：阈值 -> (真实样本召回区间, 微生物损失区间)
    # 0.30 = 已验证工作点（9 个啮齿样本）
    # 真实样本损失口径：Kraken2 判为细菌/古菌/真菌/病毒 且 Bowtie2 判非宿主的配对中被删除的比例
    #   （按"全部 Bowtie2 非宿主配对"计会更高：0.30 时 4.01%-29.18%）。
    # 模拟条件损失口径：真值来自 read 标识，无需比对，故为精确值。
    # 未列出的阈值一律标为未校准，避免报告里出现错误的区间。
    KNOWN_POINTS = {
        0.30: ("0.9156-0.9286 (9 rodent samples, threshold 0.30)",
               "2.34%-3.82% (9 rodent samples; Kraken2-confirmed microbes "
               "among Bowtie2 non-host pairs)"),
        0.35: ("0.9364-0.9465 on 9 rodent samples; 0.9130-0.9463 on 35 simulated conditions "
               "(5 species x 7 host fractions, 1%-95%)",
               "3.03%-4.50% on 9 rodent samples (Kraken2-confirmed microbes among Bowtie2 "
               "non-host pairs); 2.00%-5.40% on 35 simulated conditions "
               "(truth from read identifiers)"),
    }
    rec_txt, loss_txt = KNOWN_POINTS.get(
        round(args.threshold, 2),
        ("not calibrated at this threshold",
         "not calibrated at this threshold"),
    )

    report = {
        "scores_file": args.scores,
        "tool": TOOL_NAME,
        "tool_version": TOOL_VERSION,
        "threshold": args.threshold,
        "pairs_scored": n_scored,
        "pairs_deleted": below,
        "deleted_fraction": round(frac_del, 6),
        "estimated_speedup": (round(speedup, 3) if frac_del < 1 else None),
        "estimated_speedup_note": ("全部配对都被删除，加速比无界" if frac_del >= 1 else None),
        "expected_host_recall": rec_txt,
        "expected_microbe_loss": loss_txt,
        "validated_deleted_fraction_range": f"{VALID_LO:.2%}-{VALID_HI:.2%}",
        "applicability_check": check,
        "note": "expected_* are validation ranges on rodent gut, 150 bp PE; not per-sample guarantees",
    }
    report.update(extra)

    text = json.dumps(report, ensure_ascii=False, indent=2)
    print(text)
    if args.report:
        with open(args.report, "w", encoding="utf-8") as f:
            f.write(text + "\n")


if __name__ == "__main__":
    main()
