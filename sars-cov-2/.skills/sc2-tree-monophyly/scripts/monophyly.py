"""Pango monophyly test on a Nextclade reference tree.

For every Pango lineage L that is a tip or an (unaliased) ancestor of a tip, S(L) = tips that are L or
descend from L. L's main node B = node maximising |S∩tips| - |tips\\S|. Tips of S(L) outside B are
displaced; each displaced clade u (highest node whose tips are all in S(L)) is attributed to the most
specific L for which it is displaced (dedup). h = parent(u):
  - 'cross'   : h does not contain B -> u is grouped with foreign lineages on a shared branch
  - 'basal'   : h is an ancestor of B -> u merely attaches above L's clade (outside its parent's subtree)
Shared muts = mutations on branches from h up to (excluding) the MRCA of h and B.
Recombinant roots (X*) have their own hierarchy.

Usage: python monophyly.py TREE.json ALIAS_KEY.json CONSTRAINT_DIR OUT.tsv
"""
import json
import sys
from collections import defaultdict

from Bio import Phylo
from pango_aliasor.aliasor import Aliasor

import glob
import os

tree_path, alias_path, cdir, out_path = sys.argv[1:5]
aliasor = Aliasor(alias_path)
ctips = {}  # tip -> short constraint file tag (c = constraint.nwk, c_XFG = constraint_XFG.nwk, ...)
for p in sorted(glob.glob(os.path.join(cdir, "constraint*.nwk"))):
    c = os.path.basename(p)
    for t in Phylo.read(p, "newick").get_terminals():
        ctips.setdefault(t.name, c.replace("constraint", "c").replace(".nwk", ""))


def full(x):
    try:
        return aliasor.uncompress(x)
    except Exception:
        return x


def comp(x):
    try:
        return aliasor.compress(x)
    except Exception:
        return x


tree = json.load(open(tree_path))["tree"]
N = []  # dict(node, parent, children, tips)


def walk(n, p):
    i = len(N)
    N.append(dict(n=n, p=p, ch=[], tips=set()))
    if p is not None:
        N[p]["ch"].append(i)
    if "children" in n:
        for c in n["children"]:
            N[i]["tips"] |= N[walk(c, i)]["tips"]
    else:
        N[i]["tips"] = {n["name"]}
    return i


walk(tree, None)
tipidx = {next(iter(x["tips"])): i for i, x in enumerate(N) if not x["ch"]}
tfull = {t: full(t) for t in tipidx}
tdate = {t: N[i]["n"]["node_attrs"].get("designation_date", {}).get("value", "") for t, i in tipidx.items()}


def ancestors(i):
    out = []
    while i is not None:
        out.append(i)
        i = N[i]["p"]
    return out


def muts(i):
    m = N[i]["n"].get("branch_attrs", {}).get("mutations", {})
    return m.get("nuc", []), [f"{g}:{x}" for g, xs in m.items() if g != "nuc" for x in xs]


S = defaultdict(set)
for t, f in tfull.items():
    cs = f.split(".")
    for k in range(1, len(cs) + 1):
        S[".".join(cs[:k])].add(t)

reports = {}  # u -> report (keep most specific L)
for L, s in S.items():
    if len(s) < 2:
        continue
    best, bs = None, -10**9
    for i, x in enumerate(N):
        a = len(x["tips"] & s)
        if a == 0:
            continue
        sc = a - len(x["tips"] - s)
        if sc > bs or (sc == bs and len(x["tips"]) < len(N[best]["tips"])):
            best, bs = i, sc
    disp = s - N[best]["tips"]
    if not disp and not (N[best]["tips"] - s):
        continue
    intr_main = sorted(N[best]["tips"] - s)
    Banc = set(ancestors(best))
    seen_u = set()
    for t in sorted(disp):
        u = tipidx[t]
        while N[u]["p"] is not None and N[N[u]["p"]]["tips"] <= s:
            u = N[u]["p"]
        if u in seen_u:
            continue
        seen_u.add(u)
        h = N[u]["p"]
        kind = "basal" if h in Banc else "cross"
        # shared path: h and its ancestors until the first that is an ancestor of B
        shared_nuc, shared_aa, path = [], [], []
        j = h
        while j is not None and j not in Banc:
            nn, aa = muts(j)
            shared_nuc += nn
            shared_aa += aa
            path.append(N[j]["n"]["name"])
            j = N[j]["p"]
        join = j
        foreign = sorted(N[h]["tips"] - s) if kind == "cross" else []
        dtips = sorted(N[u]["tips"])
        # foreign lineages relation: is any foreign tip a non-ancestor of displaced tips?
        dfull = [tfull[x] for x in dtips]
        nonanc = [f for f in foreign if not any(df.startswith(tfull[f] + ".") for df in dfull)]
        if kind == "cross" and not nonanc:
            kind = "cross-ancestral"  # grouped only with its own Pango ancestors
        u_nuc, u_aa = muts(u)
        spike = [m for m in shared_aa if m.startswith("S:")]
        latest = max([tdate[x] for x in dtips + foreign] or [""])
        score = ({"cross": 100, "cross-ancestral": 50, "basal": 0}[kind] + 5 * len(spike) + 2 * len(shared_aa)
                 + len([m for m in shared_nuc if not m.endswith("-")]) + min(len(nonanc), 10)
                 + (5 if latest >= "2025-01-01" else 0))
        r = dict(score=score, kind=kind, lineage=comp(L), n_S=len(s), displaced=",".join(dtips),
                 displaced_node=N[u]["n"]["name"],
                 host_node=N[h]["n"]["name"],
                 host_pango=N[h]["n"]["node_attrs"].get("Nextclade_pango", {}).get("value", ""),
                 partners=",".join(foreign[:25]) + ("..." if len(foreign) > 25 else ""),
                 n_partners=len(foreign),
                 shared_aa=",".join(shared_aa), shared_nuc=",".join(shared_nuc),
                 n_shared_path=len(path),
                 displaced_own_aa=",".join(u_aa),
                 main_node=N[best]["n"]["name"], join_node=N[join]["n"]["name"] if join is not None else "",
                 intruders_in_main=",".join(intr_main[:15]),
                 L_in_constraint=ctips.get(comp(L), "-"),
                 displaced_in_constraint=",".join(f"{x}:{ctips.get(x, '-')}" for x in dtips[:6]),
                 partners_in_constraint=",".join(f"{x}:{ctips.get(x, '-')}" for x in foreign[:6]),
                 latest_designation=latest)
        prev = reports.get(u)
        if prev is None or prev["n_S"] > len(s):
            reports[u] = r

rows = sorted(reports.values(), key=lambda r: -r["score"])
cols = list(rows[0].keys())
with open(out_path, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
from collections import Counter
print(len(rows), Counter(r["kind"] for r in rows))
