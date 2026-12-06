#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DehostOne v1 —— 一站式无参考去宿主（内置 BBERT）。

给两个 FASTQ，直接得到过滤后的 FASTQ + 报告。

它把三件事串起来，用户不需要知道中间产物：
  1. 调用内置的 BBERT 给每条 read 打细菌概率（模型权重随包分发，无需联网下载）
  2. 把双端分数合并成每对的均值
  3. 按阈值过滤 FASTQ，输出报告

用法
----
  python3 run_pipeline.py --r1 sample_R1.fq.gz --r2 sample_R2.fq.gz --out-dir result

常用选项
--------
  --threshold 0.30     分数低于此值判为宿主删除
  --max-reads N        只用前 N 条 read 试跑（强烈建议首次先试）
  --threads N          传给 torch 的线程数（默认 4）
  --keep-scores        保留中间分数文件，便于复查

设计原则：不假定用户环境里已经有 BBERT，也不假定有 GPU。
GPU 存在则自动用 GPU；只有 CPU 时会打印预计耗时并继续。
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PIPELINE_VERSION = "1.1"
# 必需依赖：缺任何一项，BBERT 的导入链就会断（biopython/psutil 是硬导入）。
DEPS_REQUIRED = [("torch", "torch"), ("transformers", "transformers"),
                 ("pyarrow", "pyarrow"), ("pandas", "pandas"),
                 ("numpy", "numpy"), ("Bio", "biopython"), ("psutil", "psutil")]
# 可选依赖：pynvml 只用于显存监控（BBERT 内已 try/except），huggingface_hub 只在
# `bbert download` 命令里用；本包模型已内置，两者缺失都只警告、不拦。
DEPS_OPTIONAL = [("pynvml", "nvidia-ml-py"), ("huggingface_hub", "huggingface_hub")]
# 4 线程 CPU 实测吞吐（2026-11-30：20,000 reads / 576 s ≈ 34.7 reads/s）
CPU_READS_PER_SEC_PER_PROC = 34.7


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def check_deps():
    missing, optional = [], []
    for mod, pkg in DEPS_REQUIRED:
        try:
            __import__(mod)
        except ImportError:
            missing.append(pkg)
    for mod, pkg in DEPS_OPTIONAL:
        try:
            __import__(mod)
        except ImportError:
            optional.append(pkg)

    if optional:
        print(f"[提示] 可选依赖缺失：{', '.join(optional)}")
        print("       不影响去宿主功能（模型已内置）。需要时可 pip install "
              + " ".join(optional) + "\n")

    if missing:
        print("缺少必需的 Python 依赖：" + ", ".join(sorted(set(missing))))
        print("\n请先安装（只需一次）：")
        print(f"  {sys.executable} -m pip install -r requirements.txt")
        print("  或单独安装： pip install " + " ".join(sorted(set(missing))))
        return False
    return True


def check_transformers_torch():
    """transformers 5.x 要求 torch>=2.6；在更老的 torch 上它会静默禁用 PyTorch，
    随后模型加载失败并误报为"模型文件损坏"。这里提前拦下，给出可执行的两种解法。
    2026-12-02 在 torch 2.1.2 + CUDA 12.1 的机器上复现并验证过。"""
    try:
        import torch
        import transformers
        from transformers.utils import is_torch_available
    except Exception:
        return
    if is_torch_available():
        return
    tv = getattr(torch, "__version__", "?")
    fv = getattr(transformers, "__version__", "?")
    print("=" * 62)
    print("环境不匹配，无法继续：")
    print(f"  torch {tv} · transformers {fv}")
    print(f"  transformers {str(fv).split('.')[0]} 需要 torch>=2.6，"
          f"因此它在你的环境里禁用了 PyTorch。")
    print("  后果是模型加载失败，并会误报为『模型文件损坏』——不是文件的问题。")
    print("")
    print("二选一，然后重跑本命令：")
    print("  A) 升级 torch（推荐，需下载约 2 GB）：")
    print(f"     {sys.executable} -m pip install -U torch")
    print("  B) 降级 transformers（适合 torch<2.6 的老机器，无需换 torch）：")
    print(f'     {sys.executable} -m pip install "transformers==4.44.2"')
    print("=" * 62)
    raise SystemExit(2)


def env_snapshot():
    """收集排障所需的环境指纹（不依赖数据，随时可跑）。"""
    import platform
    info = {"python": platform.python_version(), "platform": platform.platform()}
    for mod in ("torch", "transformers", "numpy", "pandas", "pyarrow", "Bio", "psutil"):
        try:
            m = __import__(mod)
            info[mod] = getattr(m, "__version__", "?")
        except Exception:
            info[mod] = None
    info["cpu_logical"] = os.cpu_count()
    try:
        import torch
        info["cuda_available"] = bool(torch.cuda.is_available())
        info["cuda_version"] = torch.version.cuda
        if info["cuda_available"]:
            pr = torch.cuda.get_device_properties(0)
            info["gpu"] = pr.name
            info["gpu_mem_gb"] = round(pr.total_memory / 1024**3, 1)
            info["gpu_count"] = torch.cuda.device_count()
    except Exception as e:
        info["cuda_available"] = False
        info["cuda_error"] = f"{type(e).__name__}: {e}"
    try:
        import shutil as _sh
        info["disk_free_gb"] = round(_sh.disk_usage(HERE).free / 1024**3, 1)
    except Exception:
        pass
    return info


def print_env_report():
    """--check-env：只报环境与判定，不碰数据。对方排障时只需要发这一段。"""
    info = env_snapshot()
    print("=" * 62)
    print(f"DehostOne v{PIPELINE_VERSION} · 环境自检")
    print("=" * 62)
    for k, v in info.items():
        print(f"  {k:16}: {v}")
    print("-" * 62)
    missing = [k for k in ("torch", "transformers", "numpy", "pandas", "pyarrow", "Bio", "psutil")
               if info.get(k) is None]
    if missing:
        print(f"  ✗ 缺少依赖：{', '.join(missing)}")
        print(f"    安装：{sys.executable} -m pip install -r requirements.txt")
        print("=" * 62); return 2
    try:
        from transformers.utils import is_torch_available
        if not is_torch_available():
            print("  ✗ transformers 已禁用 PyTorch（版本不匹配）")
            print("    A) 升级 torch:  pip install -U torch")
            print('    B) 降级 transformers:  pip install "transformers==4.44.2"')
            print("=" * 62); return 2
    except Exception:
        pass
    if info.get("cuda_available"):
        print(f"  ✓ 可用：GPU {info.get('gpu')}（{info.get('gpu_mem_gb')} GB）")
    else:
        print("  ⚠ 没有 GPU：只能跑小样（--max-reads）。实测 CPU 约 35 reads/s，")
        print("    20 万对约 3 小时，全量样本十天以上。")
    print("=" * 62)
    return 0


def device_report(threads):
    import torch
    if torch.cuda.is_available():
        name = torch.cuda.get_device_name(0)
        log(f"检测到 GPU：{name} — 将使用 GPU 加速")
        return "cuda"
    torch.set_num_threads(threads)
    log(f"未检测到 GPU，使用 CPU（{threads} 线程）。")
    log("  ⚠ 纯 CPU 非常慢，不推荐用于正式数据：4 线程实测约 35 reads/秒，")
    log("    20 万对约需 3 小时以上，一个 1,505 万对的全量样本约需 10 天。")
    log("  → 请只用 --max-reads 小样验证流程；正式运行请换到有 GPU 的机器。")
    # 按目标时长反推小样规模（吞吐按线程数近似线性放大，保守估计）
    rps = CPU_READS_PER_SEC_PER_PROC * max(1, threads) / 4.0
    log(f"  按 {threads} 线程约 {rps:.0f} reads/s 估算，想在这些时长内跑完可选：")
    for minutes in (5, 15, 60):
        pairs = int(rps * minutes * 60 / 2)
        log(f"    ~{minutes:>2} 分钟 → --max-reads {pairs:,}")
    log("  （以上为估算值，实际受磁盘与 CPU 型号影响）")
    return "cpu"


SUPPORTED = (".fasta", ".fna", ".fastq", ".fasta.gz", ".fna.gz", ".fastq.gz")


def ensure_supported(path, work_dir, tag):
    """BBERT only accepts .fasta/.fna/.fastq (optionally .gz). Many users have .fq / .fq.gz,
    so link the file under a supported name instead of failing with a cryptic error."""
    low = path.lower()
    if any(low.endswith(suf) for suf in SUPPORTED):
        return path
    is_gz = low.endswith(".gz")
    target = os.path.join(work_dir, f"{tag}.fastq.gz" if is_gz else f"{tag}.fastq")
    if os.path.exists(target):
        os.remove(target)
    try:
        os.link(path, target)            # hard link: no copy, no extra disk
    except OSError:
        import shutil as _sh
        _sh.copyfile(path, target)       # fallback when linking across filesystems
    _root, _ext = os.path.splitext(path)
    _ext2 = os.path.splitext(_root)[1]
    _suffix = (_ext2 + _ext) if _ext == ".gz" else _ext
    log(f"输入扩展名 {_suffix} 不被 BBERT 接受，已链为 {os.path.basename(target)}（内容不变）")
    return target


def subset_fastq(src, dst, n_pairs):
    """Write the first n_pairs records of a FASTQ (plain or gz) to dst.

    --max-reads must bound the whole pipeline, not only the scoring step: if BBERT sees fewer
    reads than the filter, the filter silently drops every pair without a score.
    """
    import gzip
    opener = gzip.open if src.endswith(".gz") else open
    n = 0
    with opener(src, "rt") as fin, open(dst, "wt") as fout:
        for i, line in enumerate(fin):
            if i >= n_pairs * 4:
                break
            fout.write(line)
            n += 1
    return dst, n // 4


def run_infer(fastq, out_dir, max_reads, env):
    """Run BBERT inference on one FASTQ; return the produced parquet path."""
    os.makedirs(out_dir, exist_ok=True)
    cmd = [sys.executable, "-m", "bbert", "infer", fastq, "--output-dir", out_dir]
    if max_reads:
        cmd += ["--max-reads", str(max_reads)]
    log(f"BBERT 打分：{os.path.basename(fastq)} …")
    t0 = time.time()
    # BBERT resolves its models relative to the package root, so run from HERE
    p = subprocess.run(cmd, cwd=HERE, env=env, capture_output=True, text=True)
    if p.returncode != 0:
        print(p.stdout[-3000:])
        print(p.stderr[-3000:])
        raise SystemExit(f"BBERT 推理失败（退出码 {p.returncode}）")
    files = sorted(glob.glob(os.path.join(out_dir, "*.parquet")))
    if not files:
        raise SystemExit(f"推理完成但没找到 parquet：{out_dir}")
    log(f"  完成，用时 {time.time()-t0:.0f} 秒 → {os.path.basename(files[-1])}")
    return files[-1]


def run_infer_pair(r1, r2, work, env):
    """Run both mates' inference concurrently; return the two parquet paths."""
    outs, procs = [], []
    for tag, fastq in (("r1", r1), ("r2", r2)):
        out_dir = os.path.join(work, tag)
        os.makedirs(out_dir, exist_ok=True)
        cmd = [sys.executable, "-m", "bbert", "infer", fastq, "--output-dir", out_dir]
        log(f"BBERT 打分：{os.path.basename(fastq)} …")
        procs.append((out_dir, subprocess.Popen(cmd, cwd=HERE, env=env,
                                                stdout=subprocess.PIPE,
                                                stderr=subprocess.STDOUT, text=True)))
    t0 = time.time()
    for out_dir, proc in procs:
        out, _ = proc.communicate()
        if proc.returncode != 0:
            print((out or "")[-3000:])
            raise SystemExit(f"BBERT 推理失败（退出码 {proc.returncode}）")
        files = sorted(glob.glob(os.path.join(out_dir, "*.parquet")))
        if not files:
            raise SystemExit(f"推理完成但没找到 parquet：{out_dir}")
        outs.append(files[-1])
    log(f"  双端并行完成，用时 {time.time()-t0:.0f} 秒")
    return outs[0], outs[1]


def merge_scores(pq_r1, pq_r2, out_tsv):
    """Mean of the two mates' bacterial probability, one row per pair."""
    import pyarrow.parquet as pq
    log("合并双端分数 …")
    a = pq.read_table(pq_r1, columns=["id", "bact_prob"]).to_pydict()
    b = pq.read_table(pq_r2, columns=["id", "bact_prob"]).to_pydict()
    if len(a["id"]) != len(b["id"]):
        raise SystemExit(
            f"R1 与 R2 的读段数不一致：R1 {len(a['id']):,} 条 / R2 {len(b['id']):,} 条。\n"
            "双端必须成对且数量相同。若两个文件确实来自同一次测序，通常是其中一个文件不完整\n"
            "（下载中断、复制不全）。继续运行会静默丢读段，因此已中止。")
    # 双端 read 头的命名差异很大，必须把 mate 标记统一剥掉才能配对：
    #   @read/1  @read/2        Illumina 经典
    #   @read 1:N:0:ACGT        Illumina 新版（空格分隔）
    #   @read_R1 @read_R2       很多流程的命名
    #   @read.R1 @read.R2 / @read#0/1
    _MATE_PATTERNS = [
        re.compile(r"#\d+/\d+$"),          # #0/1
        re.compile(r"[/_.-][rR]?[12]$"),    # /1 /2 _R1 _R2 .R1 .R2 _1 _2
    ]

    def norm(x):
        s = x.strip().split()[0] if x.strip() else x
        for pat in _MATE_PATTERNS:
            s2 = pat.sub("", s)
            if s2 != s:
                s = s2
                break
        return s
    s2 = {norm(i): v for i, v in zip(b["id"], b["bact_prob"])}
    n = 0
    with open(out_tsv, "w") as f:
        f.write("pair_id\tmean_score\n")
        for i, v in zip(a["id"], a["bact_prob"]):
            key = norm(i)
            other = s2.get(key)
            if other is None:
                continue
            f.write(f"{key}\t{(v + other) / 2.0:.6f}\n")
            n += 1
    log(f"  共 {n:,} 对")

    # 保护：如果大量 read 配不上对，说明双端 ID 命名约定不同 —— 直接报错，
    # 绝不产出空/残缺的输出（曾经出现：R1 头 _R1、R2 头 _R2 时静默产出 0 条）
    if len(a["id"]) and n < 0.5 * len(a["id"]):
        raise SystemExit(
            f"双端 read 无法配对：R1 有 {len(a['id']):,} 条，只成功配对 {n:,} 对。\n"
            "这通常说明 R1 与 R2 的 read 名不相同（例如 @x_R1 与 @x_R2 之外的特殊约定）。\n"
            "请检查输入是否为真正的双端文件；若命名特殊，可先把两头改成一致的 ID 再运行。")
    return n


def main():
    ap = argparse.ArgumentParser(description=f"DehostOne v{PIPELINE_VERSION} — 一站式无参考去宿主（内置 BBERT）")
    ap.add_argument("--r1", help="双端 R1（fastq 或 fastq.gz）")
    ap.add_argument("--r2", help="双端 R2")
    ap.add_argument("--out-dir", help="输出目录")
    ap.add_argument("--check-env", action="store_true",
                    help="只检查运行环境（依赖/GPU/版本），不需要输入数据")
    ap.add_argument("--example", action="store_true",
                    help="用包内自带的 2,000 对示例数据跑一遍（不需要准备数据；默认输出到 ./dehostone_example）")
    ap.add_argument("--threshold", type=float, default=0.30, help="分数低于此值判为宿主（默认 0.30）")
    ap.add_argument("--max-reads", type=int, default=None, help="仅处理前 N 条 read（试跑用）")
    ap.add_argument("--threads", type=int, default=4, help="CPU 线程数（默认 4）")
    ap.add_argument("--keep-scores", action="store_true", help="保留中间分数文件")
    args = ap.parse_args()

    if not check_deps():
        raise SystemExit(2)
    check_transformers_torch()

    if getattr(args, "check_env", False):
        raise SystemExit(print_env_report())
    # 参数校验：宁可早报错，也不要跑一半才崩，或静默跑错范围
    if args.threads is not None and args.threads < 1:
        raise SystemExit(f"--threads 必须 ≥ 1（收到 {args.threads}）")
    if args.max_reads is not None and args.max_reads < 1:
        raise SystemExit(f"--max-reads 必须 ≥ 1（收到 {args.max_reads}）。试跑请给正整数，例如 --max-reads 20000")
    if not (0.0 <= args.threshold <= 1.0):
        raise SystemExit(
            f"--threshold 必须在 0–1 之间（收到 {args.threshold}）。\n"
            "它是每对的平均细菌概率阈值：低于此值判为宿主删除。默认 0.30，跨物种安全档 0.35。\n"
            "超出 0–1 只会得到全留或全删，不是有效用法。")
    if args.example:
        ex_r1 = os.path.join(HERE, "example_R1.fastq.gz")
        ex_r2 = os.path.join(HERE, "example_R2.fastq.gz")
        for _p in (ex_r1, ex_r2):
            if not os.path.exists(_p):
                raise SystemExit(f"示例数据缺失：{_p}\n这个包可能不完整，请重新解压；或改用 --r1/--r2 指定自己的数据。")
        if args.r1 or args.r2:
            log("已指定 --example：忽略 --r1/--r2，使用包内示例数据")
        args.r1, args.r2 = ex_r1, ex_r2
        if not args.out_dir:
            args.out_dir = os.path.abspath("dehostone_example")
        log("示例模式：2,000 对双端 reads（预期删除约 76%，适用性自检应为 OK）")

    missing_args = [n for n, v in (("--r1", args.r1), ("--r2", args.r2), ("--out-dir", args.out_dir)) if not v]
    if missing_args:
        raise SystemExit("缺少参数：" + ", ".join(missing_args) + "（或加 --check-env 只检查环境）")

    # 全部转绝对路径：BBERT 子进程的 cwd 是包目录，相对路径会在那里解析出错
    args.r1 = os.path.abspath(args.r1)
    args.r2 = os.path.abspath(args.r2)
    args.out_dir = os.path.abspath(args.out_dir)

    for p in (args.r1, args.r2):
        if not os.path.exists(p):
            raise SystemExit(f"找不到输入文件：{p}")

    if os.path.exists(args.out_dir) and not os.path.isdir(args.out_dir):
        raise SystemExit(
            f"--out-dir 指向的是已有文件，不是目录：{args.out_dir}\n"
            "请换一个目录名，或先删掉这个文件。")
    for _label, _path in (("--r1", args.r1), ("--r2", args.r2)):
        if os.path.isdir(_path):
            raise SystemExit(f"{_label} 指向的是目录，不是 FASTQ 文件：{_path}")
    os.makedirs(args.out_dir, exist_ok=True)
    work = os.path.join(args.out_dir, "_work")
    os.makedirs(work, exist_ok=True)

    log("=" * 60)
    log(f"DehostOne v{PIPELINE_VERSION} — BBERT 打分 → 双端合并 → 阈值过滤")
    log("=" * 60)
    device = device_report(args.threads)
    t_start = time.time()

    env = dict(os.environ)
    env["PYTHONPATH"] = HERE + os.pathsep + env.get("PYTHONPATH", "")
    env["OMP_NUM_THREADS"] = str(args.threads)

    r1_used, r2_used = args.r1, args.r2
    if args.max_reads:
        r1_used, n1 = subset_fastq(args.r1, os.path.join(work, "subset_R1.fastq"), args.max_reads)
        r2_used, n2 = subset_fastq(args.r2, os.path.join(work, "subset_R2.fastq"), args.max_reads)
        if n1 != n2:
            raise SystemExit(
                f"R1 与 R2 的读段数不一致：R1 {n1:,} 对 / R2 {n2:,} 对（前 {args.max_reads:,} 对范围内）。\n"
                "双端必须一一对应；请检查两个文件是否来自同一次测序、是否完整。")
        actual = min(n1, n2)
        note = f"（文件只有 {actual:,} 对，已全部处理）" if actual < args.max_reads else ""
        log(f"已截取前 {actual:,} 对用于试跑{note}（打分与过滤使用同一子集）")
    r1_used = ensure_supported(r1_used, work, "linked_R1")
    r2_used = ensure_supported(r2_used, work, "linked_R2")

    def _has_reads(path):
        """只读首行，避免整份扫描；空文件/非 FASTQ 立刻发现。"""
        import gzip as _gz
        _open = _gz.open if path.endswith(".gz") else open
        with _open(path, "rt") as _f:
            return bool(_f.readline().strip())

    for _p in (r1_used, r2_used):
        if not _has_reads(_p):
            raise SystemExit(
                f"输入文件没有读段（0 条）：{_p}\n"
                "常见原因：文件为空、下载/复制不完整、或不是 FASTQ 格式。请确认后重试。")
    # R1 与 R2 互不依赖，并行跑可省一半墙钟时间（实测 24 s → 13 s / 20 万 reads）
    t_score = time.time()
    pq1, pq2 = run_infer_pair(r1_used, r2_used, work, env)
    scores = os.path.join(work, "scores.tsv")
    merge_scores(pq1, pq2, scores)
    score_s = time.time() - t_score

    base = os.path.basename(args.r1).split("_R1")[0].split(".")[0]
    out1 = os.path.join(args.out_dir, f"{base}.nonhost_R1.fq.gz")
    out2 = os.path.join(args.out_dir, f"{base}.nonhost_R2.fq.gz")
    report = os.path.join(args.out_dir, f"{base}.deplete_report.json")

    log("过滤 FASTQ …")
    cmd = [sys.executable, os.path.join(HERE, "deplete_host.py"),
           "--scores", scores, "--threshold", str(args.threshold),
           "--fastq-r1", r1_used, "--fastq-r2", r2_used,
           "--out-r1", out1, "--out-r2", out2, "--report", report]
    t_filter = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    filter_s = time.time() - t_filter
    if p.returncode != 0:
        print(p.stdout[-2000:]); print(p.stderr[-2000:])
        raise SystemExit("过滤失败")
    print(p.stdout.strip())

    if not args.keep_scores:
        shutil.rmtree(os.path.join(work, "r1"), ignore_errors=True)
        shutil.rmtree(os.path.join(work, "r2"), ignore_errors=True)
        # 文档写的是"默认不保留分数文件"，这里与文档保持一致：过滤成功后就删掉
        # （200 万对约 93 MB，全量样本可达数 GB；需要重跑阈值时请加 --keep-scores）
        try:
            os.remove(os.path.join(work, "scores.tsv"))
        except FileNotFoundError:
            pass

    import json
    rep = json.load(open(report))
    total_s = time.time() - t_start
    rep["environment"] = env_snapshot()
    rep["timing"] = {
        "score_s": round(score_s, 2),
        "filter_s": round(filter_s, 2),
        "total_s": round(total_s, 2),
        "reads_per_s": round(rep.get("pairs_scored", 0) * 2 / total_s, 1) if total_s > 0 else None,
    }
    with open(report, "w", encoding="utf-8") as _f:
        json.dump(rep, _f, ensure_ascii=False, indent=2)

    # 最后一道保险：正常情况 pairs_missing_score 必须为 0。
    # 大于 0 说明分数与 FASTQ 的 ID 对不上，此时输出是残缺的，必须报错而不是交出去。
    if rep.get("pairs_missing_score", 0) > 0:
        raise SystemExit(
            f"过滤阶段有 {rep['pairs_missing_score']:,} 对找不到对应分数（共 {rep['pairs_scored']:,} 对有分数）。\n"
            "输出文件是残缺的，已中止。通常是双端 read 命名特殊导致 ID 无法对齐。")
    log("=" * 60)
    log("完成")
    log(f"  输入          : {args.r1}")
    log(f"  判为宿主删除  : {rep['pairs_deleted']:,} 对（{rep['deleted_fraction']*100:.2f}%）")
    log(f"  保留          : {rep.get('pairs_kept', 0):,} 对")
    log(f"  阈值          : {rep['threshold']}")
    _sp = rep.get("estimated_speedup")
    if _sp is None:
        log("  加速预估      : 无界（全部配对都被删除）")
    else:
        log(f"  加速预估      : {_sp}×（仅下游计算量减少，不含本工具耗时）")
    log(f"  适用性自检    : {rep['applicability_check']}")
    log(f"  输出          : {out1}")
    log(f"                  {out2}")
    log(f"  报告          : {report}")
    log("=" * 60)


if __name__ == "__main__":
    main()
