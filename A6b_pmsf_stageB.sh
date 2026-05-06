#!/usr/bin/env bash
# 路线 C step 10: PMSF stage B v4 (与 BUSCO-30 跑法对齐)
# - -fs <file>: 读分块算好的 sitefreq (替代 -ft 内部重算,内存降到 ~30GB)
# - -t guide:  初始树 hint(允许 NNI 搜索,跟 BUSCO-30 的 -ft guide+B1000 行为一致)
# - 不用 -te:  -te 固定拓扑,跟 -bb 矛盾;改 -t 让 IQ-TREE 在 PMSF 模型下重新搜索
set -euo pipefail
ROOT=/home/zhangdl/结果2/route_C_merged_108_tik320
SUPERMATRIX="$ROOT/06_supermatrix/route_C_supermatrix.fas"
GUIDE="$ROOT/07_iqtree_LGFG/route_C_LGFG.treefile"
SITEFREQ="$ROOT/08_iqtree_C60PMSF/blocks/merged/route_C_full.sitefreq"
OUT="$ROOT/08_iqtree_C60PMSF"

source /home/zhangdl/miniconda3/etc/profile.d/conda.sh
conda activate phylo

[[ -s "$SITEFREQ" ]]    || { echo "ERROR: sitefreq missing $SITEFREQ"; exit 1; }
[[ -s "$GUIDE" ]]       || { echo "ERROR: guide tree missing $GUIDE"; exit 1; }
[[ -s "$SUPERMATRIX" ]] || { echo "ERROR: supermatrix missing $SUPERMATRIX"; exit 1; }

cd "$OUT"

echo "[stage B] $(date "+%F %T") PMSF + UFBoot1000 + aLRT1000 (-T 64, -m LG+C60+F+G + -fs sitefreq + -t guide)"
iqtree2 --seqtype AA -T 64 -ntmax 64 --seed 42 \
  -s "$SUPERMATRIX" \
  -m LG+C60+F+G \
  -fs "$SITEFREQ" \
  -t "$GUIDE" \
  -B 1000 -alrt 1000 \
  --safe \
  --prefix route_C_C60PMSF \
  -cptime 7200 \
  > route_C_C60PMSF.run.log 2>&1

if [[ ! -s route_C_C60PMSF.treefile ]]; then
  echo "ERROR: stage B 没产出 treefile, 尾部 log:"
  tail -30 route_C_C60PMSF.run.log
  exit 1
fi

echo "[OK] $(date "+%F %T") C60+PMSF done -> $OUT/route_C_C60PMSF.treefile"
