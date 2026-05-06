#!/usr/bin/env bash
# 路线 C Step 2: mafft --add --keeplength,把 108 best_hits 贴入 tik 原 aln
set -euo pipefail
TIK=/home/zhangdl/数据集/Tikhonenkov_2022_320genes_align
HITS=/home/zhangdl/结果2/route_C_merged_108_tik320/03_best_hits_dedup
OUT=/home/zhangdl/结果2/route_C_merged_108_tik320/04_merged
SKIP=/home/zhangdl/结果2/route_C_merged_108_tik320/_skipped_genes.txt

source /home/zhangdl/miniconda3/etc/profile.d/conda.sh
conda activate phylo

mkdir -p "$OUT"
: > "$SKIP"

echo "[mafft] driving from $HITS, parallel x 32"
ls "$HITS"/*.faa | \
  xargs -n1 -P 32 -I{} bash -c '
    f="{}"; bn=$(basename "$f" .faa)
    tik="'"$TIK"'/${bn}.fasta"
    out="'"$OUT"'/${bn}.fasta"
    skip="'"$SKIP"'"
    [[ -s "$out" ]] && exit 0
    if [[ ! -s "$tik" ]]; then
      echo "$bn  no_tik_aln" >> "$skip"
      exit 0
    fi
    if [[ ! -s "$f" ]]; then
      echo "$bn  no_108_hits" >> "$skip"
      cp "$tik" "$out"  # 没 108 hits 时,合并就是 tik 原 aln
      exit 0
    fi
    mafft --thread 1 --keeplength --add "$f" "$tik" > "$out" 2>/dev/null
  '

n_in=$(ls "$HITS"/*.faa | wc -l)
n_out=$(ls "$OUT"/*.fasta 2>/dev/null | wc -l)
n_skip=$(wc -l < "$SKIP")
echo "[mafft] input=$n_in  output=$n_out  skipped=$n_skip"
[[ -s "$SKIP" ]] && { echo "[mafft] skipped genes:"; cat "$SKIP"; }
echo "[OK] step 25 complete"
