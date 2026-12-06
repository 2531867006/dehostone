#!/usr/bin/env bash
# DehostOne v1.0 · Linux / macOS 启动脚本
#
# 用法:
#   bash dehostone.sh <R1> <R2> [输出目录] [其它参数...]
# 示例:
#   bash dehostone.sh data/S1_R1.fq.gz data/S1_R2.fq.gz result --max-reads 200000
#
# 说明：
#   1) 第 3 个参数若不以 "-" 开头，视为输出目录；其余参数原样传给 run_pipeline.py
#   2) 脚本**不改变当前工作目录**，所以相对路径（输入与输出）都相对于你执行命令的位置
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ $# -lt 2 ]; then
  echo "用法: bash dehostone.sh <R1> <R2> [输出目录] [其它参数...]"
  echo "示例: bash dehostone.sh data/S1_R1.fq.gz data/S1_R2.fq.gz result --max-reads 200000"
  exit 1
fi

R1="$1"; R2="$2"; shift 2
OUT="result"
if [ $# -gt 0 ] && [ "${1#-}" = "$1" ]; then   # 第 3 个参数不以 '-' 开头 → 当输出目录
  OUT="$1"; shift
fi

exec python3 "$SCRIPT_DIR/run_pipeline.py" --r1 "$R1" --r2 "$R2" --out-dir "$OUT" "$@"
