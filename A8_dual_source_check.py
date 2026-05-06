import re
from pathlib import Path

base = Path(r'C:\Users\user\project\Desktop\bishe-trees')

def load(f):
    return [line.strip() for line in (base / f).read_text(encoding='utf-8').splitlines() if line.strip()]

def strip_prefix(name):
    return re.sub(r'^(EP|UP)\d+_', '', name)

busco30 = load('.taxa_busco30.txt')
of80    = load('.taxa_of80.txt')
tik321  = load('.taxa_tik321.txt')

busco30_sp = {strip_prefix(t): t for t in busco30}
of80_sp    = {strip_prefix(t): t for t in of80}
tik321_sp  = {t: t for t in tik321}

print(f"\n=== 去前缀后物种名集合大小 ===")
print(f"busco30: {len(busco30_sp)} 物种 (原 {len(busco30)})")
print(f"of80   : {len(of80_sp)} 物种 (原 {len(of80)})")
print(f"tik321 : {len(tik321_sp)} 物种 (原 {len(tik321)})")

print(f"\n=== 三方共有物种 ===")
common3 = set(busco30_sp) & set(of80_sp) & set(tik321_sp)
print(f"共 {len(common3)} 个 — 这些才能在三棵树间作严格拓扑对比")
for sp in sorted(common3):
    print(f"  {sp}")

print(f"\n=== tik321 ∩ busco30 ===")
c = set(tik321_sp) & set(busco30_sp)
print(f"共 {len(c)} 个共有物种")

print(f"\n=== tik321 ∩ of80 ===")
c = set(tik321_sp) & set(of80_sp)
print(f"共 {len(c)} 个共有物种")

print(f"\n=== busco30 ∩ of80 ===")
c = set(busco30_sp) & set(of80_sp)
print(f"共 {len(c)} 个共有物种 (busco30 是 of80 子集 → 应该 = busco30 大小)")

print(f"\n=== tik321 独有(只在 tik321,不在你的 108)===")
only_tik = set(tik321_sp) - set(busco30_sp) - set(of80_sp)
print(f"共 {len(only_tik)} 个 — Tikhonenkov 用的、你的 108 里没有的")
for sp in sorted(only_tik)[:30]:
    print(f"  {sp}")
if len(only_tik) > 30:
    print(f"  ... 还有 {len(only_tik)-30} 个")
