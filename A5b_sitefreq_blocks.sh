#!/usr/bin/env bash
# 路线 C step 8: 5 块串行跑 PMSF stage A (LG+C60+F+G site frequencies)
# 每块 200 taxa x ~19K sites, 内存峰值预估 ~70-95 GB (--mem 100G --safe)
# 子哨兵 .routeC.32_block{i}.done 支持中断续跑
set -euo pipefail

ROOT=/home/zhangdl/结果2/route_C_merged_108_tik320
GUIDE="$ROOT/07_iqtree_LGFG/route_C_LGFG.treefile"
FAS_DIR="$ROOT/08_iqtree_C60PMSF/blocks/fasta"
SF_OUT="$ROOT/08_iqtree_C60PMSF/blocks/sitefreq"
SENTINEL=/home/zhangdl/记录
N_BLOCKS=5

source /home/zhangdl/miniconda3/etc/profile.d/conda.sh
conda activate phylo

[[ -s "$GUIDE" ]] || { echo "ERROR: guide tree missing $GUIDE"; exit 1; }
mkdir -p "$SF_OUT"

for i in $(seq 1 $N_BLOCKS); do
  if [[ -f "$SENTINEL/.routeC.32_block${i}.done" ]]; then
    echo "[block $i] already done, skip"
    continue
  fi

  FAS="$FAS_DIR/route_C_block${i}.fas"
  PREFIX="$SF_OUT/sf_block${i}"
  SF_FILE="${PREFIX}.sitefreq"

  [[ -s "$FAS" ]] || { echo "ERROR: block $i fasta missing $FAS"; exit 1; }

  echo "[block $i] $(date '+%F %T') start (--mem 100G --safe -T 8)"
  iqtree2 --seqtype AA -T 8 -ntmax 8 --seed 42 \
    -s "$FAS" \
    -m LG+C60+F+G \
    --tree-freq "$GUIDE" \
    --mem 100G \
    --safe \
    -n 1 \
    --prefix "$PREFIX" \
    > "${PREFIX}.run.log" 2>&1 || true

  if [[ ! -s "$SF_FILE" ]]; then
    echo "ERROR: block $i 没产出 sitefreq, 尾部 log:"
    tail -30 "${PREFIX}.run.log"
    exit 1
  fi

  N_SITES=$(grep -c -E "^[0-9]+" "$SF_FILE" || true)
  echo "[block $i] $(date '+%F %T') OK -> $SF_FILE (~${N_SITES} site rows)"
  touch "$SENTINEL/.routeC.32_block${i}.done"
done

echo "[OK] $(date '+%F %T') step 32: all $N_BLOCKS blocks done"
