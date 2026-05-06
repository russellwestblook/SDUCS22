#!/usr/bin/env python3
"""路线 C step 7: 按位点把 supermatrix 切 5 块,准备 site-block PMSF。
位点之间在 PMSF stage A 中独立(fixed guide tree 上),分块再 cat 数学等价。"""
from pathlib import Path
import math, sys

ROOT = Path("/home/zhangdl/结果2/route_C_merged_108_tik320")
SRC = ROOT / "06_supermatrix" / "route_C_supermatrix.fas"
OUT = ROOT / "08_iqtree_C60PMSF" / "blocks" / "fasta"
OUT.mkdir(parents=True, exist_ok=True)
N_BLOCKS = 5

records = []
name, seq = None, []
with open(SRC) as fh:
    for line in fh:
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq)))
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line)
    if name is not None:
        records.append((name, "".join(seq)))

L = len(records[0][1])
for n, s in records:
    if len(s) != L:
        sys.exit(f"ERROR: seq {n} length {len(s)} != {L}")
print(f"[split] taxa={len(records)}  sites={L}")

chunk = math.ceil(L / N_BLOCKS)
boundaries = []
start = 0
for i in range(N_BLOCKS):
    end = min(start + chunk, L)
    boundaries.append((start, end))
    start = end
assert boundaries[-1][1] == L, "boundary miscalc"
print("[split] block boundaries (1-based):",
      ", ".join(f"{a+1}-{b}({b-a}sites)" for a,b in boundaries))

for i, (a, b) in enumerate(boundaries, 1):
    out_path = OUT / f"route_C_block{i}.fas"
    with open(out_path, "w") as fh:
        for n, s in records:
            fh.write(f">{n}\n{s[a:b]}\n")
    print(f"[split] block{i}: {len(records)} taxa x {b-a} sites -> {out_path}")

print("[OK] step 31 split done")
