"""Print the subtree of selected nodes (with branch mutations), the context at the Pango parent's
level, and how the involved lineages appear in the constraint trees.

Usage: python inspect_nodes.py TREE.json CONSTRAINT_DIR NODE_OR_TIP [...]
"""
import json
import sys
from Bio import Phylo

import glob
import os

CDIR = sys.argv[2]
ctrees = {os.path.basename(p): Phylo.read(p, "newick")
          for p in sorted(glob.glob(os.path.join(CDIR, "constraint*.nwk")))}
ctips = {c: {t.name for t in tr.get_terminals()} for c, tr in ctrees.items()}

tree = json.load(open(sys.argv[1]))["tree"]
parent = {}
byname = {}


def idx(n, p=None):
    byname[n["name"]] = n
    parent[n["name"]] = p
    for c in n.get("children", []):
        idx(c, n["name"])


idx(tree)


def muts(n):
    m = n.get("branch_attrs", {}).get("mutations", {})
    aa = [f"{g}:{x}" for g, xs in m.items() if g != "nuc" for x in xs]
    nuc = m.get("nuc", [])
    s = ",".join(aa)
    if nuc:
        s += (" | " if s else "") + ",".join(nuc[:12]) + ("..." if len(nuc) > 12 else "")
    return s


def show(n, depth=0, maxdepth=4, out=None):
    lab = n["name"]
    if "children" in n:
        lab += f" [{n['node_attrs'].get('Nextclade_pango', {}).get('value', '')}]"
    print("  " * depth + f"- {lab}  {{{muts(n)}}}")
    if depth < maxdepth:
        for c in n.get("children", []):
            show(c, depth + 1, maxdepth)
    elif "children" in n:
        tips = []
        def coll(x):
            if "children" in x:
                for y in x["children"]:
                    coll(y)
            else:
                tips.append(x["name"])
        coll(n)
        print("  " * (depth + 1) + f"... {len(tips)} tips: {','.join(tips[:20])}")


def tips_of(n):
    if "children" not in n:
        return [n["name"]]
    return [t for c in n["children"] for t in tips_of(c)]


def constraint_context(names):
    for c, tr in ctrees.items():
        present = [x for x in names if x in ctips[c]]
        if not present:
            continue
        missing = [x for x in names if x not in ctips[c]]
        print(f"  constraint {c}: present {present}; missing {missing}")
        for x in present:
            cl = next(t for t in tr.get_terminals() if t.name == x)
            path = tr.get_path(cl)
            par = path[-2] if len(path) >= 2 else tr.root
            sibs = [t.name for t in par.clades if t.is_terminal()]
            subs = [(t.name, len(t.get_terminals())) for t in par.clades if not t.is_terminal()]
            print(f"    {x}: parent clade {par.name} tip-siblings {sibs[:15]}{'...' if len(sibs) > 15 else ''} "
                  f"clade-siblings {subs[:8]}")
        if len(present) >= 2:
            m = tr.common_ancestor(present)
            print(f"    MRCA of present in constraint: {m.name} ({len(m.get_terminals())} tips)")
        return


for name in sys.argv[3:]:
    n = byname[name]
    p = byname[parent[name]]
    print(f"\n######## {name}  (tree-parent {p['name']} [{p['node_attrs'].get('Nextclade_pango',{}).get('value','')}] {{{muts(p)}}})")
    show(n, maxdepth=3)
    print(" siblings of node:")
    for c in p["children"]:
        if c["name"] != name:
            print(f"   - {c['name']} {{{muts(c)}}} ({len(tips_of(c))} tips)")
    constraint_context(sorted(set(tips_of(n)) | {t for c in p['children'] for t in tips_of(c)})[:400])
