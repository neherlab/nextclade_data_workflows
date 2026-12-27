# Shared loader, imported by the other scripts (not run directly). Needs pango_aliasor (py12 env).
"""Load Nextclade auspice trees and Pango data.

Every node gets `.geno` = {pos: base}, its full nucleotide state relative to Wuhan-Hu-1.
Trees with different roots and references (BA.2.86 vs wuhan) can then be compared directly.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

from pango_aliasor.aliasor import Aliasor

TREES = ["BA.2.86", "wuhan", "proteins"]


def common_args(desc):
    p = argparse.ArgumentParser(description=desc)
    p.add_argument("--data", required=True, type=Path,
                   help="dir with {BA.2.86,wuhan,proteins}.json, lineage_notes.txt, alias_key.json")
    p.add_argument("--repo", default=Path("."), type=Path,
                   help="nextclade_data_workflows/sars-cov-2 checkout (default: cwd)")
    p.add_argument("--out", required=True, type=Path, help="output dir")
    return p


class Ctx:
    def __init__(self, data: Path, repo: Path, out: Path):
        self.data, self.repo, self.out = data, repo, out
        out.mkdir(parents=True, exist_ok=True)
        self.aliasor = Aliasor(str(data / "alias_key.json"))
        lines = (repo / "references/MN908947/reference.fasta").read_text().splitlines()
        self.ref = "".join(l for l in lines if not l.startswith(">"))

    def unc(self, lin):
        return self.aliasor.uncompress(lin)

    def is_desc_or_eq(self, child, anc):
        c, a = self.unc(child), self.unc(anc)
        return c == a or c.startswith(a + ".")

    def lineage_notes(self):
        """(designated list, withdrawn set). A '*' name may be re-used by a current lineage, so trust `designated`."""
        designated, withdrawn = [], set()
        for i, line in enumerate(open(self.data / "lineage_notes.txt")):
            if i == 0 or not line.strip():
                continue
            lin = line.split("\t")[0].strip()
            (withdrawn.add(lin[1:]) if lin.startswith("*") else designated.append(lin))
        return designated, withdrawn

    def load_tree(self, name):
        d = json.load(open(self.data / f"{name}.json"))
        rootseq = d["root_sequence"]["nuc"]  # = dataset reference (BA.2.86 for the BA.2.86 tree)
        base = {i + 1: c for i, c in enumerate(rootseq) if c != self.ref[i]}
        nodes = []
        sys.setrecursionlimit(100000)

        def walk(js, parent, geno):
            muts = js.get("branch_attrs", {}).get("mutations", {})
            n = Node(js["name"], js.get("node_attrs", {}), muts, parent)
            g = dict(geno)
            for m in muts.get("nuc", []):
                pos, to = int(m[1:-1]), m[-1]
                if self.ref[pos - 1] == to:
                    g.pop(pos, None)
                else:
                    g[pos] = to
            n.geno = g
            nodes.append(n)
            if parent:
                parent.children.append(n)
            for c in js.get("children", []):
                walk(c, n, g)
            return n

        root = walk(d["tree"], None, base)
        return d, root, nodes  # nodes in preorder

    def base(self, geno, pos):
        return geno.get(pos, self.ref[pos - 1])


def designation_dates(path="/Users/cr/code/pango-designation-dates/data/lineage_designation_date.csv"):
    try:
        return {r["lineage"]: r["designation_date"] for r in csv.DictReader(open(path))}
    except FileNotFoundError:
        return {}


class Node:
    __slots__ = ("name", "attrs", "muts", "parent", "children", "geno")

    def __init__(self, name, attrs, muts, parent):
        self.name, self.attrs, self.muts, self.parent = name, attrs, muts, parent
        self.children = []
        self.geno = None

    def a(self, k):
        v = self.attrs.get(k)
        return v.get("value") if isinstance(v, dict) else v

    @property
    def is_tip(self):
        return not self.children

    def lineage(self):
        return self.a("Nextclade_pango")

    def subs(self):
        return [m for m in self.muts.get("nuc", []) if m[0] in "ACGT" and m[-1] in "ACGT"]


def tips(nodes):
    return {n.name: n for n in nodes if n.is_tip}


def descendant_tips(nodes):
    """id(node) -> list of tip nodes below it (nodes must be preorder)."""
    desc = {}
    for n in reversed(nodes):
        desc[id(n)] = [n] if n.is_tip else [t for c in n.children for t in desc[id(c)]]
    return desc
