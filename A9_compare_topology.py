"""
路线 A 拓扑对比(v2):
1. busco30 vs of80_mean3 — RF 距离 + 共有/独有 bipartition
2. tik321 — Excavata / Discoba / Metamonada 单系性(用 bipartition 测,root-independent)
"""
import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import dendropy
from pathlib import Path

base = Path(r'C:\Users\user\project\Desktop\bishe-trees')

def is_monophyletic(tree, taxon_labels):
    """无根树上判定 taxa 是否单系:看是否存在一个二分恰好把它们分到一侧"""
    target = frozenset(taxon_labels)
    for bp in tree.bipartition_encoding:
        side_a = frozenset(t.label for t in bp.leafset_taxa(tree.taxon_namespace))
        side_b = frozenset(t.label for t in tree.taxon_namespace) - side_a
        if side_a == target or side_b == target:
            return True
    return False

print("=" * 72)
print(" 1.  busco30  vs  of80_mean3  拓扑对比 (路线 A 核心)")
print("=" * 72)

tns = dendropy.TaxonNamespace()
t_busco = dendropy.Tree.get(path=str(base / 'busco30_C60PMSF.treefile'),
                             schema='newick', taxon_namespace=tns,
                             preserve_underscores=True)
t_of80 = dendropy.Tree.get(path=str(base / 'of80_mean3_C60PMSF.treefile'),
                            schema='newick', taxon_namespace=tns,
                            preserve_underscores=True)

busco_taxa = {l.taxon.label for l in t_busco.leaf_node_iter()}
of80_taxa = {l.taxon.label for l in t_of80.leaf_node_iter()}
common = busco_taxa & of80_taxa
print(f"\nbusco30: {len(busco_taxa)} taxa | of80: {len(of80_taxa)} taxa | 共有: {len(common)}")

t_of80.retain_taxa_with_labels(list(common))
t_busco.retain_taxa_with_labels(list(common))
t_of80.encode_bipartitions()
t_busco.encode_bipartitions()

rf = dendropy.calculate.treecompare.symmetric_difference(t_busco, t_of80)
n_internal = len(common) - 3
max_rf = 2 * n_internal
norm_rf = rf / max_rf
print(f"\n>>> 对称 RF 距离: {rf} / 最大 {max_rf} = 归一化 {norm_rf:.4f}")
print(f"    (0=完全一致,1=完全不同;<0.1 极一致 / 0.1-0.25 高一致 / 0.25-0.4 中等 / >0.4 偏差大)")

b_set = {b.split_bitmask for b in t_busco.bipartition_encoding}
o_set = {b.split_bitmask for b in t_of80.bipartition_encoding}
shared = b_set & o_set
print(f"\n二分集合大小:busco30 {len(b_set)} 个 | of80 {len(o_set)} 个")
print(f"两棵树都同意的 bipartition: {len(shared)}  ({len(shared)/len(b_set)*100:.0f}% 一致)")
print(f"只 busco30 有: {len(b_set - o_set)}  | 只 of80 有: {len(o_set - b_set)}")

print("\n>>> 解读:")
agree_pct = len(shared) / len(b_set) * 100
if agree_pct > 90:
    print(f"    {agree_pct:.0f}% 节点一致 — 主要类群关系收敛,毕设可放心用")
elif agree_pct > 75:
    print(f"    {agree_pct:.0f}% 节点一致 — 骨架共识强,差异多在末端细枝(论文 Discussion 主战场)")
elif agree_pct > 60:
    print(f"    {agree_pct:.0f}% 节点一致 — 骨架同意,中等支系冲突,需要单点比较")
else:
    print(f"    {agree_pct:.0f}% 节点一致 — 偏差大,可能存在系统性方法学问题")

# === 2. tik321 单系性 sanity check ===
print("\n" + "=" * 72)
print(" 2.  tik321 — 古虫类支系单系性 sanity check (文献基准)")
print("=" * 72)

t_tik = dendropy.Tree.get(path=str(base / 'tik321_C60PMSF.treefile'),
                          schema='newick', preserve_underscores=True)
t_tik.encode_bipartitions()
tik_leaves = {l.taxon.label for l in t_tik.leaf_node_iter()}
print(f"\ntik321 树共 {len(tik_leaves)} 个叶节点")

# Tikhonenkov 数据集里的古虫类成员(按已知分类)
DISCOBA = {
    'Bodo_saltans': 'Euglenozoa/Kinetoplastea',
    'Naegleria_gruberi': 'Heterolobosea',
    'Andalucia_godoyi': 'Jakobida',
    'Tsukubamonas_globosa': 'Tsukubamonadida',
    'Percolomonas_cosmopolitus': 'Heterolobosea',
}
METAMONADA = {
    'Trimastix_marina': 'Preaxostyla',
    'Paratrimastix_pyriformis': 'Preaxostyla',
    'Carpediemonas_membranifera': 'Carpediemonas-like',
}
MALAWIMONADIDA = {
    'Malawimonas_jakobiformis': 'Malawimonadida',
}

EXCAVATA = {**DISCOBA, **METAMONADA, **MALAWIMONADIDA}

for groupname, group in [("Discoba", DISCOBA),
                         ("Metamonada", METAMONADA),
                         ("Malawimonadida", MALAWIMONADIDA),
                         ("Excavata (Discoba+Metamonada+Malawi 合)", EXCAVATA)]:
    found = [sp for sp in group if sp in tik_leaves]
    missing = [sp for sp in group if sp not in tik_leaves]
    print(f"\n[{groupname}] 期望 {len(group)} 个 / 找到 {len(found)} 个")
    for sp in found:
        print(f"   + {sp}  [{group[sp]}]")
    for sp in missing:
        print(f"   - {sp} (Tikhonenkov 数据集中没有)")
    if len(found) >= 2:
        mono = is_monophyletic(t_tik, found)
        if mono:
            print(f"   >>> 单系性: 通过 (在 tik321 树上聚为一支)")
        else:
            print(f"   >>> 单系性: 不成立 (在 tik321 树上散落)")
            print(f"       (注:这本身可能与文献一致 — 现代真核大尺度分类里 Excavata 整体单系性")
            print(f"        本就有争议,但 Discoba 一般稳;具体看上面分组结果)")
