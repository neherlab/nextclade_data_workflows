# Usage: python subtree.py --data DATA_DIR --repo SC2_REPO --out OUT_DIR --tree wuhan --node QF.2.3.1 [--up 2] [--depth 6]
"""Print the subtree around a node (by node name or Nextclade_pango), with branch mutations, labels and clade."""
from load import Ctx, common_args

p = common_args(__doc__)
p.add_argument("--tree", required=True)
p.add_argument("--node", required=True)
p.add_argument("--up", type=int, default=1)
p.add_argument("--depth", type=int, default=6)
args = p.parse_args()
cx = Ctx(args.data, args.repo, args.out)
_, _, nodes = cx.load_tree(args.tree)
n = next((x for x in nodes if x.name == args.node), None) or next(x for x in nodes if x.lineage() == args.node)
for _ in range(args.up):
    n = n.parent or n


def show(x, ind=0):
    m = x.muts.get("nuc", [])
    aa = "; ".join(f"{k}:{','.join(v)}" for k, v in x.muts.items() if k != "nuc" and v)
    nuc = " ".join(m) if len(m) < 25 else f"{len(m)} muts"
    print("  " * ind + f"{x.name} [{x.lineage()}|{x.a('clade_nextstrain')}] nuc={nuc} | {aa[:300]}")
    if ind < args.depth:
        for c in x.children:
            show(c, ind + 1)


show(n)
