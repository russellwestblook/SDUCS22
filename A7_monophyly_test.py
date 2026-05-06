"""
单系性测试:用户 108 树(busco30 / of80_mean3)上各主要类群是否聚为单系。
基于属名手工映射(参考 Adl 2019 / Burki 2020 / EukProt 元数据约定)。
"""
import sys, io, re
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import dendropy
from pathlib import Path
from collections import defaultdict

base = Path(r'C:\Users\user\project\Desktop\bishe-trees')

# ============================================================================
# 类群 → 属名前缀映射(去 EP/UP 前缀后的物种名)
# 顺序很重要:更具体的子类群先匹配
# ============================================================================
GENUS_TO_CLADE = {
    # === Discoba/Euglenozoa/Kinetoplastea ===
    'Trypanosoma': 'Kinetoplastea',
    'Leishmania': 'Kinetoplastea',
    'Leptomonas': 'Kinetoplastea',
    'Phytomonas': 'Kinetoplastea',
    'Angomonas': 'Kinetoplastea',
    'Strigomonas': 'Kinetoplastea',
    'Neobodo': 'Kinetoplastea',
    'Vickermania': 'Kinetoplastea',
    'Perkinsela': 'Kinetoplastea',
    'Cryptobia': 'Kinetoplastea',
    # === Discoba/Euglenozoa/Diplonemea ===
    'Diplonema': 'Diplonemea',
    'Rhynchopus': 'Diplonemea',
    'Hemistasia': 'Diplonemea',
    'Sulcionema': 'Diplonemea',
    'Apiculatamorpha': 'Diplonemea',
    'Papus': 'Diplonemea',
    'Eupelagonema': 'Diplonemea',
    'Eupelagonemidae': 'Diplonemea',
    'Flectonema': 'Diplonemea',
    'Namystynia': 'Diplonemea',
    'Lacrimia': 'Diplonemea',
    'Artemidia': 'Diplonemea',
    # === Discoba/Euglenozoa/Euglenida ===
    'Euglena': 'Euglenida',
    'Rhabdomonas': 'Euglenida',
    'Anisonema': 'Euglenida',
    'Chasmostoma': 'Euglenida',
    'Dinema': 'Euglenida',
    'Heteronema': 'Euglenida',
    'Jenningsia': 'Euglenida',
    'Keelungia': 'Euglenida',
    'Lentomonas': 'Euglenida',
    'Liburna': 'Euglenida',
    'Neometanema': 'Euglenida',
    'Notosolenus': 'Euglenida',
    'Olkasia': 'Euglenida',
    'Peranema': 'Euglenida',
    'Ploeotia': 'Euglenida',
    'Sphenomonas': 'Euglenida',
    'Urceolus': 'Euglenida',
    'Entosiphon': 'Euglenida',
    'Petalomonas': 'Euglenida',
    'Euglenida': 'Euglenida',
    # === Discoba/Euglenozoa/Symbiontida ===
    'Symbiontida': 'Symbiontida',
    # === Discoba/Euglenozoa unclassified ===
    'Euglenozoa': 'Euglenozoa_other',
    # === Discoba/Heterolobosea ===
    'Naegleria': 'Heterolobosea',
    'Tetramitus': 'Heterolobosea',
    'Willaertia': 'Heterolobosea',
    'Neovahlkampfia': 'Heterolobosea',
    'Acrasis': 'Heterolobosea',
    'Pharyngomonas': 'Heterolobosea',
    'Stachyamoeba': 'Heterolobosea',
    'Sawyeria': 'Heterolobosea',
    'Stygiella': 'Heterolobosea',
    'Heterolobosea': 'Heterolobosea',
    # === Discoba/Jakobida ===
    'Jakoba': 'Jakobida',
    'Reclinomonas': 'Jakobida',
    'Seculamonas': 'Jakobida',
    'Histiona': 'Jakobida',
    # === Metamonada/Parabasalia ===
    'Trichomonas': 'Parabasalia',
    'Tritrichomonas': 'Parabasalia',
    'Histomonas': 'Parabasalia',
    # === Metamonada/Fornicata ===
    'Giardia': 'Fornicata',
    'Spironucleus': 'Fornicata',
    'Trepomonas': 'Fornicata',
    'Aduncisulcus': 'Fornicata',
    'Chilomastix': 'Fornicata',
    'Dysnectes': 'Fornicata',
    'Ergobibamus': 'Fornicata',
    'Kipferlia': 'Fornicata',
    'Hexamita': 'Fornicata',
    'Blattamonas': 'Fornicata',
    'Barthelona': 'Fornicata',
    # === Metamonada/Preaxostyla (含 Oxymonadida) ===
    'Paratrimastix': 'Preaxostyla',
    'Monocercomonoides': 'Preaxostyla',
    'Streblomastix': 'Preaxostyla',
    # === Metamonada/Anaeramoebida ===
    'Anaeramoeba': 'Anaeramoebida',
    # === Malawimonadida ===
    'Malawimonas': 'Malawimonadida',
}

# 高级类群组合
HIGHER = {
    'Euglenozoa': ['Kinetoplastea', 'Diplonemea', 'Euglenida', 'Symbiontida', 'Euglenozoa_other'],
    'Discoba': ['Kinetoplastea', 'Diplonemea', 'Euglenida', 'Symbiontida', 'Euglenozoa_other',
                'Heterolobosea', 'Jakobida'],
    'Metamonada': ['Parabasalia', 'Fornicata', 'Preaxostyla', 'Anaeramoebida'],
    'Excavata': ['Kinetoplastea', 'Diplonemea', 'Euglenida', 'Symbiontida', 'Euglenozoa_other',
                 'Heterolobosea', 'Jakobida',
                 'Parabasalia', 'Fornicata', 'Preaxostyla', 'Anaeramoebida',
                 'Malawimonadida'],
}


def label_to_clade(label):
    """从 EP00708_Paratrimastix_pyriformis 这种 label 提取属名,返回末级类群"""
    bare = re.sub(r'^(EP|UP)\d+_', '', label)
    genus = bare.split('_')[0]
    return GENUS_TO_CLADE.get(genus, None)


def is_monophyletic(tree, taxon_labels):
    target = frozenset(taxon_labels)
    all_taxa = frozenset(t.label for t in tree.taxon_namespace)
    if not target.issubset(all_taxa):
        return None  # 不在树上
    for bp in tree.bipartition_encoding:
        side_a = frozenset(t.label for t in bp.leafset_taxa(tree.taxon_namespace))
        if side_a == target or (all_taxa - side_a) == target:
            return True
    return False


def find_intruders(tree, taxon_labels):
    """非单系时,找最小包含 clade 里有哪些非成员"""
    target = frozenset(taxon_labels)
    tree.is_rooted = True
    target_taxa = [t for t in tree.taxon_namespace if t.label in target]
    if len(target_taxa) < 2:
        return []
    mrca = tree.mrca(taxa=target_taxa)
    intruders = [l.taxon.label for l in mrca.leaf_iter() if l.taxon.label not in target]
    return intruders


def test_tree(tree_path, name):
    print("\n" + "=" * 72)
    print(f"  {name}")
    print("=" * 72)

    t = dendropy.Tree.get(path=str(tree_path), schema='newick',
                           preserve_underscores=True)
    t.encode_bipartitions()
    leaves = [l.taxon.label for l in t.leaf_node_iter()]

    # 把每个叶节点分到末级类群
    by_clade = defaultdict(list)
    unmapped = []
    for lbl in leaves:
        c = label_to_clade(lbl)
        if c:
            by_clade[c].append(lbl)
        else:
            unmapped.append(lbl)

    if unmapped:
        print(f"\n[未映射] {len(unmapped)} 个 label 没有归类(可能属名不在表里):")
        for u in unmapped:
            print(f"   - {u}")

    print(f"\n树共 {len(leaves)} 叶节点 / 已映射到 {len(by_clade)} 个末级类群\n")
    print(f"{'类群':<24}{'成员数':>8}  {'单系?':<10}  说明")
    print("-" * 72)

    # 末级类群
    results = {}
    for clade in sorted(by_clade):
        members = by_clade[clade]
        if len(members) == 1:
            verdict = "n/a"
            note = "单成员,单系性概念不适用"
        else:
            mono = is_monophyletic(t, members)
            results[clade] = (mono, members)
            if mono:
                verdict = "✓ 单系"
                note = ""
            else:
                intruders = find_intruders(t, members)
                verdict = "✗ 非单系"
                note = f"MRCA 内混入 {len(intruders)} 个非成员"
        print(f"{clade:<24}{len(members):>8}  {verdict:<10}  {note}")

    # 高级类群组合
    print("\n[高级类群组合]")
    print(f"{'类群':<24}{'成员数':>8}  {'单系?':<10}  说明")
    print("-" * 72)
    for higher_name, sub_clades in HIGHER.items():
        members = []
        for sc in sub_clades:
            members.extend(by_clade.get(sc, []))
        if len(members) < 2:
            continue
        mono = is_monophyletic(t, members)
        if mono:
            verdict = "✓ 单系"
            note = f"{len(sub_clades)} 个子类群成员都聚在一支 ⭐"
        else:
            intruders = find_intruders(t, members)
            verdict = "✗ 非单系"
            note = f"MRCA 内混入 {len(intruders)} 个非成员"
        print(f"{higher_name:<24}{len(members):>8}  {verdict:<10}  {note}")

    return results


r1 = test_tree(base / 'busco30_C60PMSF.treefile', 'busco30 (94 taxa)')
r2 = test_tree(base / 'of80_mean3_C60PMSF.treefile', 'of80_mean3 (107 taxa)')

# 横向对比
print("\n" + "=" * 72)
print("  busco30 vs of80_mean3 单系性一致性总览")
print("=" * 72)
all_clades = sorted(set(r1.keys()) | set(r2.keys()))
print(f"\n{'类群':<24}{'busco30':<12}{'of80':<12}  共识")
print("-" * 60)
for c in all_clades:
    b = r1.get(c, (None, []))
    o = r2.get(c, (None, []))
    bv = "—" if b[0] is None else ("✓ 单系" if b[0] else "✗ 非单系")
    ov = "—" if o[0] is None else ("✓ 单系" if o[0] else "✗ 非单系")
    if b[0] is None or o[0] is None:
        verdict = ""
    elif b[0] == o[0]:
        verdict = "两树同意" + (" ⭐" if b[0] else " ⚠️")
    else:
        verdict = "❗ 两树分歧"
    print(f"{c:<24}{bv:<12}{ov:<12}  {verdict}")
