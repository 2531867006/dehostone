#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Self-test for deplete_host.py -- no dependencies beyond the standard library.

Builds a tiny synthetic case with known truth, runs the filter as a subprocess, and checks
that (a) exactly the expected pairs are removed, (b) the surviving reads are the right ones,
(c) the report numbers agree with the output files.

Run:  python3 tests/test_smoke.py
"""
import gzip
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "deplete_host.py")

TOL = 0.30
N_HOST = 20          # score 0.10 -> deleted
N_MICROBE = 80       # score 0.80 -> kept


def write_case(tmp):
    scores = os.path.join(tmp, "scores.tsv")
    r1 = os.path.join(tmp, "r1.fq")
    r2 = os.path.join(tmp, "r2.fq")
    fails = []
    with open(scores, "w") as fs, open(r1, "w") as f1, open(r2, "w") as f2:
        fs.write("pair_id\tmean_score\n")     # the tool reads the first row as a header
        for i in range(N_HOST + N_MICROBE):
            rid = f"pair{i:04d}"
            s = 0.10 if i < N_HOST else 0.80
            fs.write(f"{rid}\t{s:.2f}\n")
            f1.write(f"@{rid}/1\nACGT{'A' * 146}\n+\n{'I' * 150}\n")
            f2.write(f"@{rid}/2\nTTTT{'C' * 146}\n+\n{'I' * 150}\n")
    return scores, r1, r2, fails


def run(tmp):
    scores, r1, r2, _ = write_case(tmp)
    o1 = os.path.join(tmp, "kept_R1.fq.gz")
    o2 = os.path.join(tmp, "kept_R2.fq.gz")
    rep = os.path.join(tmp, "report.json")
    cmd = [sys.executable, TOOL, "--scores", scores, "--threshold", str(TOL),
           "--fastq-r1", r1, "--fastq-r2", r2, "--out-r1", o1, "--out-r2", o2,
           "--report", rep]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        print("STDOUT:", p.stdout[-2000:])
        print("STDERR:", p.stderr[-2000:])
        raise SystemExit(f"tool exited {p.returncode}")
    return o1, o2, rep


def _open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def count_records(path):
    n = 0
    with _open_maybe_gz(path) as f:
        for _ in f:
            n += 1
    return n // 4


def kept_ids(path):
    ids = []
    with _open_maybe_gz(path) as f:
        while True:
            h = f.readline()
            if not h:
                break
            f.readline(); f.readline(); f.readline()
            ids.append(h[1:].split("/")[0].strip())
    return ids


def main():
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        o1, o2, rep = run(tmp)
        report = json.load(open(rep))

        n1 = count_records(o1)
        n2 = count_records(o2)
        if n1 != N_MICROBE:
            failures.append(f"kept R1 records = {n1}, expected {N_MICROBE}")
        if n2 != N_MICROBE:
            failures.append(f"kept R2 records = {n2}, expected {N_MICROBE}")

        ids = kept_ids(o1)
        expected = {f"pair{i:04d}" for i in range(N_HOST, N_HOST + N_MICROBE)}
        if set(ids) != expected:
            missing = expected - set(ids)
            extra = set(ids) - expected
            failures.append(f"wrong pairs kept; missing={sorted(missing)[:5]} extra={sorted(extra)[:5]}")

        if report.get("threshold") != TOL:
            failures.append(f"report threshold = {report.get('threshold')}, expected {TOL}")
        if report.get("pairs_deleted") != N_HOST:
            failures.append(f"report pairs_deleted = {report.get('pairs_deleted')}, expected {N_HOST}")
        deleted_frac = report.get("deleted_fraction")
        if deleted_frac is not None and abs(deleted_frac - N_HOST / (N_HOST + N_MICROBE)) > 1e-6:
            failures.append(f"report deleted_fraction = {deleted_frac}")

        # boundary: a score exactly at the threshold must be KEPT (rule is score < threshold)
        b_scores = os.path.join(tmp, "b.tsv")
        b1 = os.path.join(tmp, "b1.fq")
        b2 = os.path.join(tmp, "b2.fq")
        with open(b_scores, "w") as fs, open(b1, "w") as f1, open(b2, "w") as f2:
            fs.write("pair_id\tmean_score\n")
            fs.write(f"edge\t{TOL:.2f}\n")
            f1.write("@edge/1\nACGT\n+\nIIII\n")
            f2.write("@edge/2\nACGT\n+\nIIII\n")
        bo1 = os.path.join(tmp, "b_kept1.fq")
        bo2 = os.path.join(tmp, "b_kept2.fq")
        subprocess.run([sys.executable, TOOL, "--scores", b_scores, "--threshold", str(TOL),
                        "--fastq-r1", b1, "--fastq-r2", b2,
                        "--out-r1", bo1, "--out-r2", bo2],
                       capture_output=True, text=True, check=True)
        if count_records(bo1) != 1:
            failures.append("pair with score exactly == threshold was not kept (rule must be score < threshold)")

    if failures:
        print("FAILED:")
        for f in failures:
            print("  -", f)
        return 1
    print(f"OK: {N_HOST} deleted, {N_MICROBE} kept, ids verified, report consistent, "
          f"threshold boundary correct")
    return 0


if __name__ == "__main__":
    sys.exit(main())
