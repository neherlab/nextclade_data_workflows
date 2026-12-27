# Usage: python crosstree.py --data DATA_DIR --repo SC2_REPO --out OUT_DIR
"""Cross-tree consistency.

BA.2.86 vs wuhan: full tip genotypes (both relative to Wuhan-Hu-1), parent-node Pango label, clade topology
restricted to shared tips. wuhan vs proteins: same input but SEPARATE tree runs, so expect polytomy/homoplasy
resolution differences. Tip genotypes should match; internal labels that differ are the suspicious part.
Writes OUT/ba286_vs_wuhan_genotype_diffs.tsv, OUT/ba286_vs_wuhan_topology.tsv, OUT/wuhan_vs_proteins.tsv.
"""
from collections import Counter

from load import Ctx, common_args, descendant_tips, tips

args = common_args(__doc__).parse_args()
cx = Ctx(args.data, args.repo, args.out)
T = {b: cx.load_tree(b)[2] for b in ["BA.2.86", "wuhan", "proteins"]}
TIPS = {b: tips(n) for b, n in T.items()}


def gdiff(a, b):
    return sorted(p for p in set(a) | set(b) if cx.base(a, p) != cx.base(b, p))


def splits(nodes, keep):
    desc = descendant_tips(nodes)
    s = {}
    for n in nodes:
        k = frozenset(t.name for t in desc[id(n)]) & keep
        if 1 < len(k) < len(keep):
            s.setdefault(k, n)
    return s


# ---- wuhan vs proteins
W, P = TIPS["wuhan"], TIPS["proteins"]
sw, sp = splits(T["wuhan"], frozenset(W)), splits(T["proteins"], frozenset(P))
with open(args.out / "wuhan_vs_proteins.tsv", "w") as f:
    f.write("kind\tnode\tpango\tdetail\n")
    for tag, S, other in [("clade_only_wuhan", sw, sp), ("clade_only_proteins", sp, sw)]:
        for k in sorted(set(S) - set(other), key=len):
            f.write(f"{tag}\t{S[k].name}\t{S[k].lineage()}\t{len(k)} tips: {','.join(sorted(k)[:15])}\n")
    for k in set(sw) & set(sp):
        a, b = sw[k], sp[k]
        for at in ["Nextclade_pango", "clade_nextstrain", "clade_display"]:
            if a.a(at) != b.a(at):
                f.write(f"attr_{at}\t{a.name}|{b.name}\t{a.lineage()}\twuhan={a.a(at)} proteins={b.a(at)}\n")
    for n in W:
        d = gdiff(W[n].geno, P[n].geno)
        if d:
            f.write(f"tip_genotype\t{n}\t{n}\t{d}\n")
print("wuhan vs proteins: clades only-wuhan", len(set(sw) - set(sp)), "only-proteins", len(set(sp) - set(sw)),
      "| tips with genotype diff", sum(bool(gdiff(W[n].geno, P[n].geno)) for n in W))

# ---- BA.2.86 vs wuhan
B = TIPS["BA.2.86"]
common = sorted(set(B) & set(W))
rows, pos = [], Counter()
for n in common:
    d = gdiff(B[n].geno, W[n].geno)
    if d:
        pos.update(d)
        rows.append((n, len(d), ",".join(f"{p}:{cx.base(W[n].geno, p)}/{cx.base(B[n].geno, p)}" for p in d)))
with open(args.out / "ba286_vs_wuhan_genotype_diffs.tsv", "w") as f:
    f.write("lineage\tn_diff\tpos:wuhan/ba286\n")
    for r in sorted(rows, key=lambda r: -r[1]):
        f.write("\t".join(map(str, r)) + "\n")
print(f"BA.2.86 vs wuhan: {len(common)} shared tips, {len(rows)} with genotype diffs; top positions {pos.most_common(10)}")
print("  (gap vs base at nearby positions = same indel aligned differently; real diffs are base vs base)")

pl = [(n, W[n].parent.lineage(), B[n].parent.lineage()) for n in common
      if W[n].parent.lineage() != B[n].parent.lineage() and "rec_parent" not in (W[n].parent.name, B[n].parent.name)]
print(f"parent-node label differs (excl. recombinant top-levels under rec_parent): {len(pl)}")
for r in pl:
    print("  ", r)

keep = frozenset(common)
sb, sw2 = splits(T["BA.2.86"], keep), splits(T["wuhan"], keep)
with open(args.out / "ba286_vs_wuhan_topology.tsv", "w") as f:
    f.write("tree_with_clade\tnode\tnode_pango\tn_tips\ttips\n")
    for tag, S, other in [("BA.2.86", sb, sw2), ("wuhan", sw2, sb)]:
        for k in sorted(set(S) - set(other), key=len):
            f.write(f"{tag}\t{S[k].name}\t{S[k].lineage()}\t{len(k)}\t{','.join(sorted(k)[:30])}\n")
print("clades (shared tips) only in BA.2.86:", len(set(sb) - set(sw2)), "only in wuhan:", len(set(sw2) - set(sb)))
