"""Merge monophyly + sibling-grouping findings of several trees, keep those involving a recent lineage
(as displaced tip, partner/intruder, grouped child or split child), dedupe across trees.

Usage: python recent_items.py ALIAS_KEY.json RECENT_LINEAGES.txt OUT.tsv NAME=TREE.json:MONO.tsv:GROUPINGS.tsv [...]
RECENT_LINEAGES.txt: one lineage name per line. Prints counts of non-recent (old) rows for the tail section.
"""
import csv
import json
import sys



_, recent_path, out_path = sys.argv[1:4]  # alias key accepted for CLI symmetry
recent = {l.strip() for l in open(recent_path) if l.strip()}


def touches(names):
    return {n.strip().rstrip(".") for n in names if n.strip().rstrip(".") in recent}


def tree_tips(path):
    out = set()

    def coll(n):
        if "children" in n:
            for c in n["children"]:
                coll(c)
        else:
            out.add(n["name"])
    coll(json.load(open(path))["tree"])
    return out


items, old = {}, {"monophyly": 0, "grouping": 0}
for spec in sys.argv[4:]:
    name, rest = spec.split("=", 1)
    tree_path, mono_path, grp_path = rest.split(":")
    tips = tree_tips(tree_path)
    print(name, "recent lineages in tree:", len(recent & tips), "absent:", sorted(recent - tips))
    for r in csv.DictReader(open(mono_path), delimiter="\t"):
        if r["kind"] == "basal" and r["host_pango"] == r["lineage"]:
            continue  # tie inside L's own polytomy, not a violation
        h = touches(r["displaced"].split(",") + r["partners"].split(",") + r["intruders_in_main"].split(","))
        if not h:
            old["monophyly"] += 1
            continue
        key = ("mono", r["lineage"], r["displaced"])
        items.setdefault(key, dict(
            type="monophyly-" + r["kind"], trees=[], lineage=r["lineage"], displaced=r["displaced"],
            partners=r["partners"], shared_aa=r["shared_aa"], shared_nuc=r["shared_nuc"],
            recent_involved=",".join(sorted(h)),
            evidence=f"L:{r['L_in_constraint']} disp:{r['displaced_in_constraint']} partners:{r['partners_in_constraint']}"))
        items[key]["trees"].append(name)
    for r in csv.DictReader(open(grp_path), delimiter="\t"):
        gc = r["group_children"].split(",")
        h = touches(gc + r["split_children"].split(","))
        if not h:
            old["grouping"] += 1
            continue
        key = ("group", r["mrca"], r["group_children"])
        items.setdefault(key, dict(
            type="sibling-grouping", trees=[], lineage=r["mrca"], displaced=r["group_children"],
            partners=r["outside_children"], shared_aa=r["aa_muts"], shared_nuc=r["nuc_muts"],
            recent_involved=",".join(sorted(h)), evidence=f"notes:{r['notes_evidence']}"))
        items[key]["trees"].append(name)

cols = ["type", "trees", "lineage", "displaced", "partners", "shared_aa", "shared_nuc", "recent_involved", "evidence"]
with open(out_path, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in items.values():
        r["trees"] = "+".join(r["trees"])
        fh.write("\t".join(r[c] for c in cols) + "\n")
print(len(items), "recent items ->", out_path, "| non-recent rows (summed over trees):", old)
