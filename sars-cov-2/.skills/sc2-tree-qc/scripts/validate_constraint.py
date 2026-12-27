# Usage: python validate_constraint.py --alias alias_key.json --notes lineage_notes.txt [--recent recent_lineages.txt] defaults/constraint*.nwk
# Checks constraint trees for: duplicate tip/internal names, unknown or withdrawn lineages, tips placed outside
# their Pango parent's clade, and designated lineages missing from the constraint whose Pango parent is in it.
import argparse
import re
from collections import Counter, defaultdict

from Bio import Phylo
from pango_aliasor.aliasor import Aliasor


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alias", required=True)
    ap.add_argument("--notes", required=True)
    ap.add_argument("--recent", help="only list missing children that are in this file")
    ap.add_argument("constraints", nargs="+")
    a = ap.parse_args()

    aliasor = Aliasor(a.alias)
    designated, withdrawn = set(), set()
    for line in open(a.notes):
        name = line.split("\t")[0].strip()
        if not name or name == "Lineage":
            continue
        (withdrawn if name.startswith("*") else designated).add(name.lstrip("*"))
    # withdrawn names are often reused for a new lineage; the live (non-*) entry wins
    withdrawn -= designated
    recent = set(open(a.recent).read().split()) if a.recent else None

    def parent(name):
        try:
            p = aliasor.parent(name)
        except Exception:
            return None
        return p or None

    all_in_constraints = set()
    per_file = {}
    for path in a.constraints:
        raw = open(path).read()
        # missing comma between ")name" and "(" or a tip: Bio.Phylo silently accepts it
        for m in re.finditer(r"\)(\w*)\s*\n\s*[(\w]", raw):
            lineno = raw[: m.start()].count("\n") + 1
            print(f"{path}:{lineno}: missing comma after ')' {m.group(1)}")
        tree = Phylo.read(path, "newick")
        tips = [t.name for t in tree.get_terminals()]
        internals = [c.name for c in tree.get_nonterminals() if c.name]
        for n, c in Counter(tips).items():
            if c > 1:
                print(f"{path}: duplicate tip {n} x{c}")
        for n, c in Counter(internals).items():
            if c > 1:
                print(f"{path}: duplicate internal {n} x{c}")
        for n in tips:
            if n in withdrawn:
                print(f"{path}: withdrawn lineage {n}")
            elif n not in designated:
                print(f"{path}: not a designated lineage {n}")
        per_file[path] = (tree, set(tips))
        all_in_constraints |= set(tips)

    for path, (tree, tipset) in per_file.items():
        parents_of = {}
        for clade in tree.find_clades(order="level"):
            for ch in clade.clades:
                parents_of[ch] = clade
        node_of = {t.name: t for t in tree.get_terminals()}
        for name, node in node_of.items():
            # nearest Pango ancestor present in this file
            p = parent(name)
            while p and p not in tipset:
                p = parent(p)
            if not p:
                continue
            # P must hang directly off one of L's ancestor clades
            anc, ok = parents_of.get(node), False
            while anc is not None:
                if any(ch.is_terminal() and ch.name == p for ch in anc.clades):
                    ok = True
                    break
                anc = parents_of.get(anc)
            if not ok:
                print(f"{path}: {name} is outside the clade of its Pango ancestor {p}")

        missing = defaultdict(list)
        for lin in designated - all_in_constraints:
            if recent is not None and lin not in recent:
                continue
            p = parent(lin)
            if p in tipset:
                missing[p].append(lin)
        for p in sorted(missing):
            print(f"{path}: children of {p} not in any constraint: {', '.join(sorted(missing[p]))}")


if __name__ == "__main__":
    main()
