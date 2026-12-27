# Usage: python nodeattrs.py --data DATA_DIR --repo SC2_REPO --out OUT_DIR --clades ncov_clades.tsv [--min-subs 15]
"""Node-attribute checks per tree. Writes OUT/nodeattrs.json and prints counts plus the first rows of each check.

- ref_nodes: Nextstrain clades present in the tree but absent from a ref_node's `qry` clade list
- internal_label_not_ancestor: internal Nextclade_pango that isn't a Pango ancestor of every tip below it
- tip_outside_pango_parent_clade: the tip's Pango parent is a tip in the tree, but the tip hangs off a more basal node
- tip_lacks_clade_defining: tip genotype lacks an allele defining its clade (child-clade defs override parents)
- clade_not_monophyletic, display_mismatch (clade_display must start with clade_nextstrain)
- long_tip_branch: > --min-subs substitutions or > 30 gap sites (recombinant top-levels X?? are long by design)
- placement_prior: missing, NaN, or > 0
--clades: curl -sS https://raw.githubusercontent.com/nextstrain/ncov/master/defaults/clades.tsv -o clades.tsv
"""
import json
import re
from collections import defaultdict

from load import TREES, Ctx, common_args, descendant_tips, tips

p = common_args(__doc__)
p.add_argument("--clades", required=True, help="ncov defaults/clades.tsv (fresh)")
p.add_argument("--min-subs", type=int, default=15)
args = p.parse_args()
cx = Ctx(args.data, args.repo, args.out)

clades = defaultdict(lambda: [None, []])  # name -> [parent clade, [(pos, base)]]
for l in open(args.clades):
    f = l.rstrip("\n").split("\t")
    if len(f) < 3 or f[0] == "clade":  # parent rows have 3 fields, mutation rows 4
        continue
    if f[1] == "clade":
        clades[f[0]][0] = f[2]
    elif f[1] == "nuc":
        clades[f[0]][1].append((int(f[2]), f[3]))


def clade_chain(c):
    out = []
    while c and c in clades:
        out.append(c)
        c = clades[c][0]
    return out


SKIP_CLADE = (None, "outgroup", "recombinant")
report = {}
for b in TREES:
    d, root, nodes = cx.load_tree(b)
    T = tips(nodes)
    desc = descendant_tips(nodes)
    out = defaultdict(list)

    present = {t.a("clade_nextstrain") for t in T.values()} - set(SKIP_CLADE)
    for s in d["meta"].get("extensions", {}).get("nextclade", {}).get("ref_nodes", {}).get("search", []):
        for crit in s.get("criteria", []):
            for q in crit.get("qry", []):
                allowed = {c for c in q.get("clade", []) if re.fullmatch(r"\d\d[A-Z]", c)}
                if allowed:
                    newest = [c for c in sorted(present) if re.fullmatch(r"\d\d[A-Z]", c) and c > max(allowed)]
                    if newest:
                        out["ref_node_missing_clades"].append((s["name"], newest))

    for n in nodes:
        if n.is_tip or n.parent is None or n.name == "rec_parent":
            continue
        bad = [t.name for t in desc[id(n)] if not cx.is_desc_or_eq(t.name, n.lineage())]
        if bad:
            out["internal_label_not_ancestor"].append((n.name, n.lineage(), len(desc[id(n)]), bad[:8]))

    for t in T.values():
        par = t.parent.lineage()
        pp = cx.aliasor.parent(t.name)
        if t.parent.name == "rec_parent" or not pp or par in (pp, t.name):
            continue
        if cx.is_desc_or_eq(t.name, par) and pp in T and cx.is_desc_or_eq(pp, par):
            out["tip_outside_pango_parent_clade"].append((t.name, pp, par))

    for t in T.values():
        c = t.a("clade_nextstrain")
        if c in SKIP_CLADE:
            continue
        if c not in clades:
            out["unknown_clade"].append((t.name, c))
            continue
        req = {}
        for cc in reversed(clade_chain(c)):
            for pos, base in clades[cc][1]:
                req[pos] = (cc, base)
        miss = [f"{cc}:{pos}{base}(has {cx.base(t.geno, pos)})" for pos, (cc, base) in sorted(req.items())
                if cx.base(t.geno, pos) != base]
        if miss:
            out["tip_lacks_clade_defining"].append((t.name, c, miss))

    by_clade = defaultdict(list)
    for t in T.values():
        by_clade[t.a("clade_nextstrain")].append(t)
    for c, ts in by_clade.items():
        if c in SKIP_CLADE:
            continue
        mrca = ts[0]
        for t in ts[1:]:
            anc = set()
            x = t
            while x:
                anc.add(id(x)); x = x.parent
            while id(mrca) not in anc:
                mrca = mrca.parent
        intr = [u for u in desc[id(mrca)]
                if c not in clade_chain(u.a("clade_nextstrain") or "") and u.a("clade_nextstrain") not in SKIP_CLADE]
        if intr:
            out["clade_not_monophyletic"].append((c, mrca.name, [(u.name, u.a("clade_nextstrain")) for u in intr][:10]))

    for n in nodes:
        cn, cd = n.a("clade_nextstrain"), n.a("clade_display")
        if cn and cd and cn != "recombinant" and not str(cd).startswith(str(cn)):
            out["display_mismatch"].append((n.name, cn, cd))

    for t in T.values():
        if re.fullmatch(r"X[A-Z]+", t.name):
            continue
        s, g = t.subs(), [m for m in t.muts.get("nuc", []) if m[-1] == "-"]
        if len(s) > args.min_subs or len(g) > 30:
            aa = {k: v for k, v in t.muts.items() if k != "nuc" and v}
            out["long_tip_branch"].append((t.name, len(s), len(g), " ".join(s), json.dumps(aa)))

    for n in nodes:
        v = n.a("placement_prior")
        if v is None or v != v or v > 0:
            out["placement_prior_bad"].append((n.name, v))

    report[b] = out
    print(f"===== {b}")
    for k, v in out.items():
        print(f"-- {k}: {len(v)}")
        for x in v[:15]:
            print("   ", str(x)[:300])

json.dump({b: {k: [list(map(str, x)) for x in v] for k, v in o.items()} for b, o in report.items()},
          open(args.out / "nodeattrs.json", "w"), indent=1)
