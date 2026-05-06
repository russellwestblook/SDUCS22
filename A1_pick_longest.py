#!/usr/bin/env python3
# SC80 pick-longest filter for OrthoFinder output (v2 — uses Orthogroups.tsv)
#
# Fixes issue where UP*_* species had non-prefixed headers and couldn't be matched
# via header parsing. Orthogroups.tsv has per-species gene lists explicitly.
#
# Output headers use species ID only (BUSCO-style, FASconCAT-compatible):
#     >EP00659_Diplonema_papillatum
#     (seq)
#
# Produces three copy-constraint variants in parallel:
#   OF80_mean2  : mean_copy <= 2.0  (strict,  ~10 OGs)
#   OF80_mean3  : mean_copy <= 3.0  (medium,  ~84 OGs, BUSCO-30 scale)
#   OF80_maxc10 : max_copy  <= 10   (caps per-species explosions, ~20 OGs)
#
# Shared outputs:
#   02_sc_candidates/          : raw OGs with >= 86 taxa (all copies, species|gene headers)
#   filter_removed_summary.tsv : <86 taxa OG list (no fasta files — 188k would be wasteful)

import csv, sys, time
from pathlib import Path
from collections import defaultdict

OF_ROOT  = Path('/home/zhangdl/结果/of结果')
ORTHO_TSV = OF_ROOT / '01_of_out/Orthogroups/Orthogroups.tsv'
SRC_DIR   = Path('/home/zhangdl/数据集/proteins_108genomes')

OUT_CAND    = OF_ROOT / '02_sc_candidates'
OUT_MEAN2   = OF_ROOT / 'OF80_mean2/03_pick_longest'
OUT_MEAN3   = OF_ROOT / 'OF80_mean3/03_pick_longest'
OUT_MAXC10  = OF_ROOT / 'OF80_maxc10/03_pick_longest'
REMOVED_TSV = OF_ROOT / 'filter_removed_summary.tsv'

TAXA_THRESHOLD = 86

# --- parse species list from Orthogroups.tsv header ---
with open(ORTHO_TSV) as f:
    header = f.readline().rstrip('\n').split('\t')
SPECIES = header[1:]
assert len(SPECIES) == 107, f'expected 107 species, got {len(SPECIES)}'

# --- preload 107 source fastas into memory (~1-2 GB) ---
t0 = time.time()
print(f'[{time.strftime("%H:%M:%S")}] Loading 107 source fastas...')
seqs = {}
for i, sp in enumerate(SPECIES, 1):
    fa = SRC_DIR / f'{sp}.fasta'
    by_gene = {}
    cur, buf = None, []
    with open(fa) as f:
        for line in f:
            if line.startswith('>'):
                if cur is not None:
                    by_gene[cur] = ''.join(buf)
                cur = line[1:].split()[0].rstrip()
                buf = []
            else:
                buf.append(line.rstrip('\n'))
        if cur is not None:
            by_gene[cur] = ''.join(buf)
    seqs[sp] = by_gene
    if i % 20 == 0:
        print(f'  [{i}/107] loaded (elapsed {time.time()-t0:.0f}s)')
total_seqs = sum(len(v) for v in seqs.values())
print(f'  DONE: {total_seqs} seqs across {len(seqs)} species (elapsed {time.time()-t0:.0f}s)')

# --- walk Orthogroups.tsv ---
n_total = 0; n_ge86 = 0; n_lt86 = 0
n_mean2 = 0; n_mean3 = 0; n_maxc10 = 0
removed_rows = []

with open(ORTHO_TSV) as f, open(REMOVED_TSV, 'w') as frem:
    r = csv.reader(f, delimiter='\t')
    next(r)  # skip header
    frem.write('OG\ttaxa_present\tmax_copy\tmean_copy\n')

    for row in r:
        n_total += 1
        og = row[0]
        per_sp = {}
        for idx, sp in enumerate(SPECIES, start=1):
            cell = row[idx].strip()
            if cell:
                per_sp[sp] = [g.strip() for g in cell.split(',') if g.strip()]

        present = len(per_sp)
        if present == 0:
            continue

        counts = [len(per_sp[sp]) for sp in per_sp]
        max_c  = max(counts)
        sum_c  = sum(counts)
        mean_c = sum_c / present

        if present < TAXA_THRESHOLD:
            n_lt86 += 1
            frem.write(f'{og}\t{present}\t{max_c}\t{mean_c:.2f}\n')
            continue

        n_ge86 += 1

        # raw all-copies -> 02_sc_candidates
        with open(OUT_CAND / f'{og}.fa', 'w') as fout:
            for sp in sorted(per_sp):
                for g in per_sp[sp]:
                    s = seqs[sp].get(g)
                    if s:
                        fout.write(f'>{sp}|{g}\n{s}\n')

        # pick longest per species
        longest = {}
        for sp, genes in per_sp.items():
            best_len, best_seq = -1, None
            for g in genes:
                s = seqs[sp].get(g)
                if s and len(s) > best_len:
                    best_len, best_seq = len(s), s
            if best_seq is not None:
                longest[sp] = best_seq

        # write variants
        def write_picked(outdir):
            with open(outdir / f'{og}.fa', 'w') as fout:
                for sp in sorted(longest):
                    fout.write(f'>{sp}\n{longest[sp]}\n')

        if mean_c <= 2.0:
            write_picked(OUT_MEAN2); n_mean2 += 1
        if mean_c <= 3.0:
            write_picked(OUT_MEAN3); n_mean3 += 1
        if max_c <= 10:
            write_picked(OUT_MAXC10); n_maxc10 += 1

print()
print('=== SC80 pick-longest filter (v2) ===')
print(f'Total OGs scanned        : {n_total}')
print(f'>=86 taxa (candidates)   : {n_ge86}')
print(f'<86  taxa (removed)      : {n_lt86}')
print()
print(f'Variants (pick-longest, 1 seq/species):')
print(f'  OF80_mean2  (mean<=2)  : {n_mean2}')
print(f'  OF80_mean3  (mean<=3)  : {n_mean3}')
print(f'  OF80_maxc10 (max <=10) : {n_maxc10}')
print(f'Elapsed: {time.time()-t0:.0f}s')
