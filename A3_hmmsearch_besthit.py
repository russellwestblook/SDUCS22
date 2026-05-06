#!/usr/bin/env python3
"""
路线 B Step 3:从 hmmsearch tblout 挑 best-hit per species per gene
- 读 02_hmmsearch/{gene}/hits.tbl
- 用 target name 的 'species|gene_id' 解析物种
- 每物种保留 E-value 最小的一个 hit
- 从 tagged db 提取序列，header 改成纯 {species_id}
- 落 03_best_hits/{gene}.faa
"""
import os, sys, glob

ROOT = "/home/zhangdl/结果/route_B"
DB = os.path.join(ROOT, "00_db/all_108_tagged.faa")
SEARCH = os.path.join(ROOT, "02_hmmsearch")
OUT = os.path.join(ROOT, "03_best_hits")
os.makedirs(OUT, exist_ok=True)

# 预读 db 成 dict: {species|gene_id: seq}
print(f"[loader] reading {DB}", flush=True)
seqs = {}
cur = None
with open(DB) as fh:
    for ln in fh:
        if ln.startswith(">"):
            cur = ln[1:].strip().split()[0]   # tag = "species|gene_id"
            seqs[cur] = []
        else:
            seqs[cur].append(ln.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
print(f"[loader] {len(seqs)} db sequences", flush=True)

# 处理每个基因
gene_dirs = sorted(glob.glob(os.path.join(SEARCH, "*/")))
print(f"[pick] {len(gene_dirs)} genes", flush=True)

stats = []
for d in gene_dirs:
    gene = os.path.basename(d.rstrip("/"))
    tbl = os.path.join(d, "hits.tbl")
    best = {}      # species -> (evalue, target_tag)
    with open(tbl) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            parts = ln.split()
            target = parts[0]                    # "species|gene_id"
            evalue = float(parts[4])             # full-seq E-value
            sp = target.split("|", 1)[0]
            if sp not in best or evalue < best[sp][0]:
                best[sp] = (evalue, target)
    # 写 fasta
    out_path = os.path.join(OUT, f"{gene}.faa")
    with open(out_path, "w") as oh:
        for sp, (ev, tag) in sorted(best.items()):
            seq = seqs.get(tag)
            if not seq:
                print(f"  WARN {gene}: tag {tag} not in db", flush=True)
                continue
            oh.write(f">{sp}\n{seq}\n")
    stats.append((gene, len(best)))

# 汇总
import statistics as st
covs = [n for _, n in stats]
print(f"[pick] median taxa/gene = {st.median(covs):.0f}, "
      f"min={min(covs)}, max={max(covs)}", flush=True)

# 写覆盖率表（给 80% 阈值参考）
with open(os.path.join(ROOT, "03_best_hits_coverage.tsv"), "w") as oh:
    oh.write("gene\tn_taxa\n")
    for g, n in stats:
        oh.write(f"{g}\t{n}\n")

print("[OK] step 19 complete", flush=True)
