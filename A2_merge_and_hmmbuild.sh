#!/usr/bin/env bash
# 路线 B Step 0+1: 建目录 + 拼 108 tagged db + hmmbuild 320 HMMs
# 输出根: /home/zhangdl/结果/route_B/
set -euo pipefail

ROOT=/home/zhangdl/结果/route_B
TIK=/home/zhangdl/数据集/Tikhonenkov_2022_320genes_align
P108=/home/zhangdl/数据集/proteins_108genomes

mkdir -p "$ROOT"/{00_db,01_hmmbuild,02_hmmsearch,03_best_hits,04_hmmalign,05_trimal,06_concat}

source /home/zhangdl/miniconda3/etc/profile.d/conda.sh
conda activate phylo

# --- Step 0: 拼接 108 蛋白集，每条 header 加物种前缀 ---
DB="$ROOT/00_db/all_108_tagged.faa"
if [[ ! -s "$DB" ]]; then
  echo "[setup] building tagged 108 db -> $DB"
  : > "$DB"
  for f in "$P108"/*.fasta; do
    sp=$(basename "$f" .fasta)
    awk -v sp="$sp" '
      /^>/ {sub(/^>/,""); split($0,a,/[ \t]/); print ">"sp"|"a[1]; next}
      {print}
    ' "$f" >> "$DB"
  done
  echo "[setup] db built: $(grep -c '^>' "$DB") sequences"
else
  echo "[setup] db exists: $(grep -c '^>' "$DB") sequences (skip)"
fi

# --- Step 1: hmmbuild 320 HMMs (并行，每核一个) ---
echo "[hmmbuild] building 320 HMMs in parallel"
ls "$TIK"/*.fasta | \
  xargs -n1 -P 32 -I{} bash -c '
    f="{}"; bn=$(basename "$f" .fasta)
    out="'"$ROOT"'/01_hmmbuild/${bn}.hmm"
    [[ -s "$out" ]] && exit 0
    hmmbuild --cpu 1 "$out" "$f" >/dev/null
  '

n=$(ls "$ROOT/01_hmmbuild"/*.hmm 2>/dev/null | wc -l)
echo "[hmmbuild] done: $n .hmm files"
[[ "$n" -ne 320 ]] && { echo "ERROR: expected 320 HMMs, got $n"; exit 1; }

echo "[OK] step 17 complete"
