# Usage: python coverage.py --data DATA_DIR --repo SC2_REPO --out OUT_DIR [--recent recent_lineages.txt]
"""Which designated lineages are not represented in each tree, and why.

A lineage is represented if it is a tip OR has descendant tips (its node is then labelled with it).
Expected scope, from scripts/synthetic_pick.py:
  wuhan/proteins: all Omicron (B.1.1.529*) + all X* recombinants + pre-Omicron lineages listed in defaults/nr.tsv
  BA.2.86 (21L strain set): Omicron minus BA.1 (B.1.1.529.1*), X* minus profiles/clades/BA.2.86/excluded_recombinants.txt,
           plus outgroup tips. Only BA.2 descendants (incl. BA.2-derived recombinants) count as omissions there.
  all: minus profiles/clades/excludes.txt
Writes OUT/missing_tips.tsv; prints UNEXPLAINED rows (in scope, no tip, no descendant tips).
"""
from load import TREES, Ctx, common_args, designation_dates, tips

p = common_args(__doc__)
p.add_argument("--recent", help="optional file of recent lineages: report presence per tree")
args = p.parse_args()
cx = Ctx(args.data, args.repo, args.out)
al = cx.aliasor

designated, _ = cx.lineage_notes()
dates = designation_dates()
excludes = set((args.repo / "profiles/clades/excludes.txt").read_text().split())
excl_rec = set((args.repo / "profiles/clades/BA.2.86/excluded_recombinants.txt").read_text().split())
nr = {l.split("\t")[0] for l in (args.repo / "defaults/nr.tsv").read_text().splitlines()[1:] if l}


def top_parent(l):
    while al.parent(l) != "":
        l = al.parent(l)
    return l


def out_of_scope(lin, tree):
    u, tp = cx.unc(lin), top_parent(lin)
    if lin in excludes:
        return "excludes.txt"
    if tree == "BA.2.86":
        if tp.startswith("X"):
            return f"excluded recombinant family {tp}" if tp in excl_rec else None
        if not u.startswith("B.1.1.529.2"):
            return "not a BA.2 descendant (out of BA.2.86 scope)"
        return None
    if u.startswith("B.1.1.529") or tp.startswith("X") or lin in nr:
        return None
    return "pre-Omicron not in defaults/nr.tsv"


rows = []
for b in TREES:
    _, _, nodes = cx.load_tree(b)
    T = tips(nodes)
    unc_tips = [cx.unc(t) for t in T]
    for lin in designated:
        if lin in T:
            continue
        u = cx.unc(lin)
        if any(t.startswith(u + ".") for t in unc_tips):
            continue  # represented by descendants
        why = out_of_scope(lin, b) or "UNEXPLAINED"
        rows.append((b, lin, u, dates.get(lin, "?"), why))
    if args.recent:
        rec = [l.strip() for l in open(args.recent) if l.strip()]
        miss = [l for l in rec if l not in T]
        print(f"[{b}] recent lineages: {len(rec) - len(miss)}/{len(rec)} tips; missing: {miss}")

with open(args.out / "missing_tips.tsv", "w") as f:
    f.write("tree\tlineage\tunaliased\tdesignation_date\treason\n")
    for r in rows:
        f.write("\t".join(r) + "\n")
for b in TREES:
    un = [r for r in rows if r[0] == b and r[4] == "UNEXPLAINED"]
    print(f"[{b}] not represented: {sum(r[0] == b for r in rows)}; UNEXPLAINED: {[(r[1], r[3]) for r in un]}")
