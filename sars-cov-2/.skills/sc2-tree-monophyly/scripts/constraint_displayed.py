# Usage: python constraint_displayed.py PRUNED_CONSTRAINT.nwk TREE.nwk
# For each constraint clade (restricted to tips present in both), check whether the tree has a node whose
# constrained-tip set equals it (unconstrained tips may be mixed in). Prints clades NOT displayed.
import sys
from Bio import Phylo
c = Phylo.read(sys.argv[1], "newick"); t = Phylo.read(sys.argv[2], "newick")
ttips = {x.name for x in t.get_terminals()}
ctips = {x.name for x in c.get_terminals()} & ttips
tree_sets = set()
for n in t.get_nonterminals():
    s = frozenset(x.name for x in n.get_terminals()) & ctips
    tree_sets.add(s)
total = bad = 0
for n in c.get_nonterminals():
    s = frozenset(x.name for x in n.get_terminals()) & ctips
    if len(s) < 2 or len(s) == len(ctips): continue
    total += 1
    if s not in tree_sets:
        bad += 1
        print(f"{n.name}\t{len(s)}\t{','.join(sorted(s))[:150]}")
print(f"# {bad}/{total} constraint clades not displayed", file=sys.stderr)
