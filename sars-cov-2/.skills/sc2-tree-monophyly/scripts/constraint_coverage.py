"""List tree tips absent from all constraint trees (unconstrained tips can follow homoplasies anywhere).

Usage: python constraint_coverage.py TREE.json CONSTRAINT_DIR OUT_MISSING.txt [RECENT_LINEAGES.txt]
"""
import glob
import json
import os
import sys

from Bio import Phylo

tree_path, cdir, out_path = sys.argv[1:4]
ct = set()
for p in glob.glob(os.path.join(cdir, "constraint*.nwk")):
    ct |= {t.name for t in Phylo.read(p, "newick").get_terminals()}
tips = []


def w(n):
    if "children" in n:
        for c in n["children"]:
            w(c)
    else:
        tips.append(n["name"])


w(json.load(open(tree_path))["tree"])
miss = sorted(t for t in tips if t not in ct)
print("tips", len(tips), "absent from all constraints", len(miss))
if len(sys.argv) > 4:
    recent = {l.strip() for l in open(sys.argv[4]) if l.strip()}
    print("recent absent", len([t for t in recent if t not in ct]), "of", len(recent),
          "| recent present:", sorted(t for t in recent if t in ct))
open(out_path, "w").write("\n".join(miss) + "\n")
