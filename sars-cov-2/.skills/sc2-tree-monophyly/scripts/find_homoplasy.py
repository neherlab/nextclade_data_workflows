"""Find tree nodes that group Pango sibling lineages on a shared mutation-bearing branch
(candidate homoplasy-driven clades). Mutations listed independently in lineage_notes by >=2 grouped
children are reported in notes_evidence / indep_in_notes.

Usage: python find_homoplasy.py TREE.json ALIAS_KEY.json LINEAGE_NOTES.txt OUT_PREFIX
Writes OUT_PREFIX_groupings.tsv.
"""
import json
import re
import sys

from pango_aliasor.aliasor import Aliasor

KEY_SPIKE = {"R346T", "F456L", "T572I", "Q493E", "R346S", "K478R", "A475V", "S31-", "S31P", "F186L",
             "H445R", "K444R", "T22N", "F59S", "K478T", "V445A", "A435S", "K529N", "Q493K", "R190S"}

tree_path, alias_path, notes_path, out_prefix = sys.argv[1:5]
aliasor = Aliasor(alias_path)
tree = json.load(open(tree_path))["tree"]

# lineage notes -> mentioned mutations
notes = {}
mut_re = re.compile(r"\b((?:S|N|M|E|ORF\w+|nsp\d+):[A-Z*]?\d+[A-Z*\-]|[ACGT]\d+[ACGT\-])\b")
for line in open(notes_path):
    parts = line.rstrip("\n").split("\t")
    if len(parts) < 2 or parts[0].startswith("*") or parts[0] == "Lineage":
        continue
    notes[parts[0]] = set(mut_re.findall(parts[1]))


def full(name):
    try:
        return aliasor.uncompress(name)
    except Exception:
        return name


def comps(f):
    return f.split(".")


def mrca(fulls):
    cs = [comps(f) for f in fulls]
    pref = []
    for xs in zip(*cs):
        if all(x == xs[0] for x in xs):
            pref.append(xs[0])
        else:
            break
    # a recombinant root like XBB has no Pango parent; prefix of length 0 => no common Pango ancestor
    return ".".join(pref) if pref else None


def is_desc(f, anc):  # f == anc or f below anc
    return f == anc or f.startswith(anc + ".")


def compress(f):
    try:
        return aliasor.compress(f)
    except Exception:
        return f


def branch_muts(n):
    m = n.get("branch_attrs", {}).get("mutations", {})
    nuc = m.get("nuc", [])
    aa = [f"{g}:{x}" for g, xs in m.items() if g != "nuc" for x in xs]
    return nuc, aa


# index nodes
nodes = []  # (node, parent_idx, tipset)
tips_full = {}  # tip name -> full


def walk(n, parent):
    idx = len(nodes)
    nodes.append([n, parent, None, []])
    if parent is not None:
        nodes[parent][3].append(idx)
    if "children" in n:
        s = set()
        for c in n["children"]:
            ci = walk(c, idx)
            s |= nodes[ci][2]
        nodes[idx][2] = s
    else:
        tips_full[n["name"]] = full(n["name"])
        nodes[idx][2] = {n["name"]}
    return idx


walk(tree, None)
all_tips = set(tips_full)
tipdate = {}
def collect_dates(n):
    if "children" in n:
        for c in n["children"]:
            collect_dates(c)
    else:
        tipdate[n["name"]] = n["node_attrs"].get("designation_date", {}).get("value", "")
collect_dates(tree)


def child_of(f, m):
    rest = f[len(m) + 1:]
    return m + "." + rest.split(".")[0]


def path_lineages(f, m):
    """lineages strictly below m down to f (full names)"""
    out = []
    cs = comps(f)
    for i in range(len(comps(m)) + 1, len(cs) + 1):
        out.append(".".join(cs[:i]))
    return out


rows = []
for idx, (n, parent, tipset, kids) in enumerate(nodes):
    if "children" not in n or parent is None:
        continue
    nuc, aa = branch_muts(n)
    if not nuc and not aa:
        continue
    fulls = {tips_full[t] for t in tipset}
    m = mrca(fulls)
    if m is None:
        continue  # mixed hierarchies (recombinant grafts) – handled elsewhere
    if m in fulls:
        continue  # node contains the MRCA lineage itself => lineage node, not a sibling grouping
    group_children = sorted({child_of(f, m) for f in fulls})
    if len(group_children) < 2:
        continue
    # members of m's Pango clade elsewhere in tree
    m_clade_all = {t for t, f in tips_full.items() if is_desc(f, m)}
    outside = m_clade_all - tipset
    outside_children = sorted({child_of(tips_full[t], m) for t in outside if tips_full[t] != m})
    parent_tip_outside = any(tips_full[t] == m for t in outside)
    # incomplete child subtrees (child c in group but some c-descendants outside)
    split_children = sorted(c for c in group_children if any(is_desc(tips_full[t], c) for t in outside))
    if not outside_children and not split_children:
        category = "parent_tip_outside" if parent_tip_outside else "complete"
        if category == "complete":
            continue
    else:
        category = "siblings_split"
    # homoplasy evidence: how many group children independently list each branch mut in lineage notes
    evid = {}
    for mut in nuc + aa:
        key = mut
        hits = set()
        for f in fulls:
            for lin in path_lineages(f, m):
                if key in notes.get(compress(lin), set()):
                    hits.add(child_of(f, m))
        out_hits = set()
        for t in outside:
            f = tips_full[t]
            if f == m:
                continue
            for lin in path_lineages(f, m):
                if key in notes.get(compress(lin), set()):
                    out_hits.add(child_of(f, m))
        if hits or out_hits:
            evid[mut] = (len(hits), len(out_hits))
    spike = [x for x in aa if x.startswith("S:")]
    key_spike = [x for x in spike if x[2:] in KEY_SPIKE]
    indep = [k for k, (a, b) in evid.items() if a >= 2 or (a >= 1 and b >= 1)]
    latest = max((tipdate.get(t, "") for t in tipset), default="")
    score = (3 * len(key_spike) + 2 * len(spike) + len(aa) + 0.5 * len([x for x in nuc if not x.endswith("-")])
             + 3 * len(indep) + min(len(group_children), 10) + min(len(outside_children), 10)
             + (3 if latest >= "2025-01-01" else 0))
    rows.append(dict(
        node=n["name"], node_pango=n["node_attrs"].get("Nextclade_pango", {}).get("value", ""),
        mrca=compress(m), mrca_full=m, category=category, score=round(score, 1),
        n_tips=len(tipset), n_group_children=len(group_children),
        group_children=",".join(compress(c) for c in group_children),
        n_outside_children=len(outside_children),
        outside_children=",".join(compress(c) for c in outside_children[:40]) + ("..." if len(outside_children) > 40 else ""),
        split_children=",".join(compress(c) for c in split_children),
        parent_tip_outside=parent_tip_outside,
        aa_muts=",".join(aa), nuc_muts=",".join(nuc),
        notes_evidence=";".join(f"{k}(in{a}/out{b})" for k, (a, b) in evid.items()),
        indep_in_notes=",".join(indep), latest_designation=latest,
    ))

rows.sort(key=lambda r: -r["score"])
cols = list(rows[0].keys()) if rows else []
with open(f"{out_prefix}_groupings.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
print(f"{len(rows)} flagged grouping nodes -> {out_prefix}_groupings.tsv")

