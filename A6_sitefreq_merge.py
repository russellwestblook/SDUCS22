#!/usr/bin/env python3
"""路线 C step 9: 合并 5 个 block 的 .sitefreq -> 全矩阵 full.sitefreq
每行: site_index<TAB>20个氨基酸频率(空白分隔)。重新连续编号 1..L。"""
from pathlib import Path
import sys

ROOT = Path("/home/zhangdl/结果2/route_C_merged_108_tik320")
SF_DIR = ROOT / "08_iqtree_C60PMSF" / "blocks" / "sitefreq"
OUT = ROOT / "08_iqtree_C60PMSF" / "blocks" / "merged" / "route_C_full.sitefreq"
OUT.parent.mkdir(parents=True, exist_ok=True)
N_BLOCKS = 5
EXPECTED_L = 95203  # supermatrix 总位点

site_idx = 0
with open(OUT, "w") as out_fh:
    for i in range(1, N_BLOCKS + 1):
        sf = SF_DIR / f"sf_block{i}.sitefreq"
        if not sf.exists():
            sys.exit(f"ERROR: missing {sf}")
        block_count = 0
        with open(sf) as in_fh:
            for line in in_fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split()
                if len(parts) < 21:  # 1 idx + 20 freqs
                    continue  # 跳过非数据行
                site_idx += 1
                out_fh.write(f"{site_idx}\t" + "\t".join(parts[1:]) + "\n")
                block_count += 1
        print(f"[merge] block {i}: {block_count} sites")

print(f"[merge] total sites: {site_idx}")
if site_idx != EXPECTED_L:
    sys.exit(f"ERROR: merged {site_idx} sites != expected {EXPECTED_L}")
print(f"[OK] step 33 merge done -> {OUT}")
