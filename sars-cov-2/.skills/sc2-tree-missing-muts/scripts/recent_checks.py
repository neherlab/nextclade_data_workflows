# Usage: python recent_checks.py --data DIR --recent recent_lineages.txt --ref references/MN908947/reference.fasta --out OUTDIR
#   Writes OUTDIR/recent_checks.tsv; prints flagged rows and per-lineage tip-vs-parent diffs.
"""Deeper checks for a list of (recently designated) lineages: per note mutation, the tip status, whether the
nearest pango-ancestor tip already carries it (mutation placed above the lineage), the node it is acquired on,
and which pango-descendant tips lack it. Also prints each flagged lineage's tip-vs-parent diff and tip-branch
mutations (anchors for LAPIS queries / overwrite design)."""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_notes import Ctx, TREE_GENES  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--recent", required=True, help="one lineage per line")
    ap.add_argument("--ref", default="references/MN908947/reference.fasta")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cx = Ctx(a.data, a.ref)
    rec = [l.strip() for l in open(a.recent) if l.strip()]

    out, flagged = [], []
    for lin in rec:
        tk = cx.choose_tree(lin)
        if tk is None:
            out.append(dict(lineage=lin, tree="none", status="lineage_not_in_trees"))
            continue
        t = cx.trees[tk]
        p = cx.nearest_tip_ancestor(t, lin)
        u = cx.unc(lin)
        descs = [x for x in t.tips if x != lin and cx.unc(x).startswith(u + ".")]
        if not cx.parsed.get(lin):
            out.append(dict(lineage=lin, tree=tk, status="no_parsable_mutations", pango_parent_tip=p))
        for m in cx.parsed.get(lin, []):
            st, s = cx.check(t, lin, m)
            gene, pos = cx.tree_coord(m)
            par_st = cx.check(t, p, m)[0] if p else ""
            acq = ""
            if st == "present" and gene in TREE_GENES | {"nuc"}:
                acq = next((f"{nm}({t.pango.get(nm)})" for nm in t.path(lin) if (gene, pos, s) in t.branch_muts[nm]),
                           "root")
            lacking = [d for d in descs if cx.check(t, d, m)[0] == "missing"] if st == "present" else []
            row = dict(lineage=lin, tree=tk, raw=m["raw"], neg=m["neg"], rev=m["rev"], status=st, tip_state=s,
                       pango_parent_tip=p, parent_status=par_st, acquired_on=acq, n_desc=len(descs),
                       desc_lacking=",".join(lacking))
            out.append(row)
            if (st not in ("present", "neg_ok") and not m["neg"]) or par_st == "present" or lacking:
                flagged.append(row)

    keys = ["lineage", "tree", "raw", "neg", "rev", "status", "tip_state", "pango_parent_tip", "parent_status",
            "acquired_on", "n_desc", "desc_lacking"]
    with open(f"{a.out}/recent_checks.tsv", "w") as f:
        w = csv.DictWriter(f, keys, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(out)

    print("\t".join(keys))
    for r in flagged:
        print("\t".join(str(r.get(k, "")) for k in keys))
    print("\n# tip vs nearest pango-ancestor tip, and tip-branch mutations (ref-letter prefixed)")
    for lin in dict.fromkeys(r["lineage"] for r in flagged):
        t = cx.trees[cx.choose_tree(lin)]
        p = cx.nearest_tip_ancestor(t, lin)
        ga, gb = t.geno[lin], t.geno.get(p, {})
        diff = sorted((k for k in set(ga) | set(gb) if ga.get(k) != gb.get(k)), key=lambda k: (k[0] != "nuc", k))
        print(f"{lin} vs {p}: " + " ".join(f"{g}:{gb.get((g, q), t.refstate(g, q))}{q}{ga.get((g, q), t.refstate(g, q))}"
                                           for g, q in diff))
        print(f"   tip branch: " + " ".join(f"{g}:{t.refstate(g, q)}{q}{to}" for g, q, to in sorted(t.branch_muts[lin])))


if __name__ == "__main__":
    main()
