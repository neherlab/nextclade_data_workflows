# Usage: micromamba run -n py12 python find_reversions.py --tree BA.2.86=data/BA.2.86.json --tree wuhan=data/wuhan.json [--tree proteins=data/proteins.json] --wuhan-json data/wuhan.json --notes data/lineage_notes.txt --alias-key data/alias_key.json --repo <sars-cov-2 dir> --outdir <dir> [--keep-rec-parent]
"""List every reversion (nuc + aa) in Nextclade/Auspice SC2 reference trees.

A reversion is a branch mutation X{pos}Y where Y equals a state the site had earlier
on the root-to-node path. Each site's history is seeded with [Wuhan-Hu-1 state,
root-node state], so a mutation back to Wuhan where the root (e.g. BA.2) differs
from Wuhan also counts.

The dummy `rec_parent` node (scripts/add_recombinants.py) carries reconstructed
pseudo-mutations (gap->T fills, S T->I, ORF1a H->Y, S:*1274C ...). Those are ignored,
and the children's mutations that only undo them are dropped. Without this, every
recombinant top branch shows hundreds of bogus reversions. The pseudo-mutations
are written to rec_parent_mutations.tsv.

Writes <outdir>/reversions.tsv and <outdir>/rec_parent_mutations.tsv.
"""

import argparse
import csv
import json
import re
from pathlib import Path

from pango_aliasor.aliasor import Aliasor

ap = argparse.ArgumentParser()
ap.add_argument("--tree", action="append", required=True, help="name=path/to/auspice.json (repeatable)")
ap.add_argument("--wuhan-json", required=True, help="Auspice JSON whose root_sequence is Wuhan-Hu-1 (the wuhan tree)")
ap.add_argument("--notes", required=True, help="pango lineage_notes.txt")
ap.add_argument("--alias-key", required=True, help="pango alias_key.json")
ap.add_argument("--repo", required=True, help="nextclade_data_workflows/sars-cov-2 dir (reference + lineage_overwrite.tsv)")
ap.add_argument("--outdir", required=True)
ap.add_argument("--keep-rec-parent", action="store_true", help="don't filter rec_parent pseudo-mutations (to count them)")
args = ap.parse_args()

REPO = Path(args.repo)
OUT = Path(args.outdir)
OUT.mkdir(parents=True, exist_ok=True)

ref = "".join(l.strip() for l in open(REPO / "references/MN908947/reference.fasta") if not l.startswith(">"))
WUHAN_AA = {g: s for g, s in json.load(open(args.wuhan_json))["root_sequence"].items() if g != "nuc"}

notes = {}
for line in open(args.notes):
    parts = line.rstrip("\n").split("\t", 1)
    if len(parts) == 2 and not parts[0].startswith("*"):
        notes[parts[0]] = parts[1]


def parse_positions(p):
    a, _, b = str(p).partition("-")
    return range(int(a), int(b) + 1) if b.isdigit() else [int(a)]


overwrites = {}  # lineage -> {pos: char}
for row in csv.DictReader(open(REPO / "profiles/clades/lineage_overwrite.tsv"), delimiter="\t"):
    if row["lineage"] and row["pos"]:
        for p in parse_positions(row["pos"]):
            overwrites.setdefault(row["lineage"], {})[p] = row["char"]

aliasor = Aliasor(args.alias_key)


def unalias(lin):
    try:
        return aliasor.uncompress(lin) if lin else ""
    except Exception:
        return lin


def region(pos):
    if pos <= 265:
        return "5UTR"
    if pos <= 1000:
        return "ORF1a_start"
    if 21563 <= pos <= 22600:
        return "S_NTD"
    if 27894 <= pos <= 28259:
        return "ORF8"
    if pos >= 29675:
        return "3UTR"
    return ""


def note_mentions(lineage, gene, pos, frm, to):
    n = notes.get(lineage, "")
    if not n:
        return False
    if gene == "nuc":
        pats = [rf"\b{frm}{pos}{to}\b"]
    else:
        pats = [rf"{gene}:{frm}{pos}{to}\b", rf"{gene}:{pos}{to}\b"]
        if gene == "S":
            pats.append(rf"\b{pos} reversion")
    return any(re.search(p, n) for p in pats)


def codon_nucs(ann, aapos):
    segs = ann.get("segments") or [{"start": ann["start"], "end": ann["end"]}]
    cds = [p for s in segs for p in range(s["start"], s["end"] + 1)]
    return cds[(aapos - 1) * 3 : (aapos - 1) * 3 + 3]


def count_tips(node):
    node["_ntips"] = sum(count_tips(c) for c in node["children"]) if "children" in node else 1
    return node["_ntips"]


def pango(node):
    return node.get("node_attrs", {}).get("Nextclade_pango", {}).get("value", "")


def parse(m):
    return m[0], int(m[1:-1]), m[-1]


def label(gene, m):
    return m if gene == "nuc" else f"{gene}:{m}"


rows, rec_parent_rows, REC_PSEUDO = [], [], {}


def walk(tree, node, hist, ann, parent_name, root_unc, in_rec=False):
    """hist: {(gene,pos): [(state, node_name, node_pango, ntips, mutation), ...]}"""
    muts = node.get("branch_attrs", {}).get("mutations", {})
    if node["name"] == "rec_parent":
        rec_parent_rows.append((tree, muts))
        REC_PSEUDO[tree] = {(g, parse(m)[1]): parse(m)[0] for g, ml in muts.items() for m in ml}
        in_rec = True
        if not args.keep_rec_parent:
            muts = {}
    if parent_name == "rec_parent" and not args.keep_rec_parent:
        pseudo, new = REC_PSEUDO[tree], {}
        for g, ml in muts.items():
            keep = []
            for m in ml:
                frm, pos, to = parse(m)
                if (g, pos) in pseudo:
                    if to == pseudo[(g, pos)]:
                        continue
                    m = f"{pseudo[(g, pos)]}{pos}{to}"
                keep.append(m)
            new[g] = keep
        muts = new
    added = []
    nuc_on_branch = muts.get("nuc", [])
    lin = pango(node)
    unc = unalias(lin)
    for gene, ml in muts.items():
        for m in ml:
            frm, pos, to = parse(m)
            key = (gene, pos)
            h = hist.get(key, [])
            idx = next((i for i in range(len(h) - 1, -1, -1) if h[i][0] == to), None)
            if idx is not None and idx + 1 < len(h):
                orig = h[idx + 1]
                nucpos = pos if gene == "nuc" else (codon_nucs(ann[gene], pos)[0] if gene in ann else None)
                codon = ""
                if gene != "nuc" and gene in ann:
                    cn = set(codon_nucs(ann[gene], pos))
                    codon = ",".join(x for x in nuc_on_branch if parse(x)[1] in cn)
                ow = overwrites.get(lin, {})
                rows.append(
                    {
                        "tree": tree,
                        "in_recombinant": in_rec or unc.startswith("X"),
                        # non-descendant of the root lineage (e.g. BA.1/BA.3/BA.4/5 in the BA.2-rooted tree)
                        "outgroup_vs_root": bool(root_unc) and not in_rec and not (unc + ".").startswith(root_unc + "."),
                        "gene": gene,
                        "pos": pos,
                        "nuc_pos": nucpos if nucpos else "",
                        "reversion": label(gene, m),
                        "reverts": orig[4],
                        "node": node["name"],
                        "node_pango": lin,
                        "is_tip": "children" not in node,
                        "n_tips": node["_ntips"],
                        "parent": parent_name,
                        "orig_node": orig[1],
                        "orig_pango": orig[2],
                        "orig_n_tips": orig[3],
                        "orig_is_root_state": orig[1] == "__root_vs_wuhan__",
                        "is_deletion": "-" in (frm + to),
                        "region": region(nucpos) if nucpos else "",
                        "codon_nuc_muts_on_branch": codon,
                        "note_mentions_reversion_mut": note_mentions(lin, gene, pos, frm, to),
                        "note_says_reversion": "revers" in notes.get(lin, "").lower() or "(rev)" in notes.get(lin, ""),
                        "orig_mut_in_orig_note": note_mentions(orig[2], gene, pos, to, frm),
                        "overwrite_for_lineage": f"{nucpos}{ow[nucpos]}" if nucpos in ow else "",
                    }
                )
            if key not in hist:
                hist[key] = [(frm, "__before__", "", "", "")]
            hist[key].append((to, node["name"], lin, node["_ntips"], label(gene, m)))
            added.append(key)
    for c in node.get("children", []):
        walk(tree, c, hist, ann, node["name"], root_unc, in_rec)
    for key in added:
        hist[key].pop()
        if len(hist[key]) == 1 and hist[key][0][1] == "__before__":
            del hist[key]


for spec in args.tree:
    tree_name, path = spec.split("=", 1)
    d = json.load(open(path))
    root = d["tree"]
    count_tips(root)
    ann = {g: a for g, a in d["meta"]["genome_annotations"].items() if g != "nuc"}
    # Root node state = root_sequence + root branch mutations (the BA.2.86 dataset's
    # root_sequence is its BA.2.86 reference; the root branch turns it into BA.2).
    rs = {g: list(s) for g, s in d["root_sequence"].items()}
    for g, ml in root.get("branch_attrs", {}).get("mutations", {}).items():
        for m in ml:
            _, pos, to = parse(m)
            rs[g][pos - 1] = to
    hist = {}
    root_lin = pango(root)
    for g, s in rs.items():
        # Genes absent from the wuhan tree (proteins tree: ORF10, nsp*) fall back to this
        # tree's own root_sequence, which is Wuhan-Hu-1 for wuhan-rooted trees.
        wref = ref if g == "nuc" else WUHAN_AA.get(g, d["root_sequence"][g])
        for i, (w, r) in enumerate(zip(wref, s)):
            if w != r:
                hist[(g, i + 1)] = [
                    (w, "__wuhan__", "", "", ""),
                    (r, "__root_vs_wuhan__", root_lin, root["_ntips"], label(g, f"{w}{i+1}{r}")),
                ]
    root_unc = "" if root_lin in ("B", "") else unalias(root_lin)
    for c in root.get("children", []):
        walk(tree_name, c, hist, ann, root["name"], root_unc)

with open(OUT / "reversions.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
with open(OUT / "rec_parent_mutations.tsv", "w") as f:
    f.write("tree\tgene\tn_muts\tmutations\n")
    for t, m in rec_parent_rows:
        for g, ml in m.items():
            f.write(f"{t}\t{g}\t{len(ml)}\t{','.join(ml)}\n")
print(f"{len(rows)} reversions -> {OUT / 'reversions.tsv'}")
