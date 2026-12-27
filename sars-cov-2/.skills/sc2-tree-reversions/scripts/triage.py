# Usage: micromamba run -n py12 python triage.py --reversions <outdir>/reversions.tsv --outdir <outdir> [--recent recent_lineages.txt --alias-key alias_key.json]
"""Collapse reversions.tsv into per-branch events and assign a first-pass class.

Event = one branch (tree, node) x one site. Contiguous deletion/undeletion runs on the
same branch are merged, and aa reversions are attached to the nuc event at their codon.

Classes:
  structural_outgroup  non-root-lineage tip in a rooted tree (BA.1/3/4/5 in the BA.2 tree) reverting root state
  structural_rec_top   top recombinant branch (child of rec_parent): reverting root state is the recombination itself
  masked_end           pos <= 54 or >= 29850 (pathogen.json placement_mask_ranges)
  pos44                known flip-flop site
  utr3_del             3'UTR deletion run (e.g. BA.2's 29734-29759)
  candidate            everything else
Writes events.tsv and candidates.tsv. With --recent, also writes recent_events.tsv:
events whose node_pango is a recent lineage or the parent of one.
"""

import argparse
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--reversions", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--recent", help="file with one lineage per line")
ap.add_argument("--alias-key", help="needed with --recent to compute parents")
args = ap.parse_args()
OUT = Path(args.outdir)

d = pd.read_csv(args.reversions, sep="\t", dtype={"nuc_pos": "Int64"}, keep_default_na=False, na_values=[""])
d["rec_top"] = d.parent == "rec_parent"
nuc, aa = d[d.gene == "nuc"], d[d.gene != "nuc"]

runs = []
for _, g in nuc.groupby(["tree", "node"], sort=False):
    run = []
    for _, r in g.sort_values("pos").iterrows():
        if run and r.is_deletion and run[-1].is_deletion and r.pos == run[-1].pos + 1:
            run.append(r)
        else:
            if run:
                runs.append(run)
            run = [r]
    runs.append(run)


def short(xs):
    return ",".join(xs) if len(xs) <= 3 else f"{xs[0]}..{xs[-1]}"


rows = []
for run in runs:
    r0, lo, hi = run[0], run[0].pos, run[-1].pos
    a = aa[(aa.tree == r0.tree) & (aa.node == r0.node)]
    a = a[(a.nuc_pos >= lo - 2) & (a.nuc_pos <= hi)]
    if r0.outgroup_vs_root:
        cls = "structural_outgroup"
    elif r0.rec_top:
        cls = "structural_rec_top"
    elif hi <= 54 or lo >= 29850:
        cls = "masked_end"
    elif lo == 44:
        cls = "pos44"
    elif lo >= 29675 and r0.is_deletion:
        cls = "utr3_del"
    else:
        cls = "candidate"
    rows.append(
        dict(
            tree=r0.tree, node=r0.node, node_pango=r0.node_pango, is_tip=r0.is_tip, n_tips=r0.n_tips,
            parent=r0.parent, pos=lo if lo == hi else f"{lo}-{hi}",
            nuc=short([x.reversion for x in run]), aa=",".join(a.reversion),
            reverts=short([x.reverts for x in run]),
            orig_node=r0.orig_node, orig_pango=r0.orig_pango, orig_n_tips=r0.orig_n_tips,
            region=r0.region, is_deletion=r0.is_deletion, in_recombinant=r0.in_recombinant,
            note_mentions=any(x.note_mentions_reversion_mut for x in run) or bool(a.note_mentions_reversion_mut.any()),
            note_says_reversion=r0.note_says_reversion,
            orig_in_note=any(x.orig_mut_in_orig_note for x in run) or bool(a.orig_mut_in_orig_note.any()),
            overwrite=r0.overwrite_for_lineage if isinstance(r0.overwrite_for_lineage, str) else "",
            cls=cls,
        )
    )
ev = pd.DataFrame(rows)
ev.to_csv(OUT / "events.tsv", sep="\t", index=False)

c = ev[ev.cls == "candidate"].copy()
c["site_recurrence"] = c.groupby(["tree", "nuc"]).node.transform("size")
c["priority"] = (
    c.aa.str.contains("S:").astype(int) * 3 + (~c.is_tip).astype(int) * 2
    + c.orig_in_note.astype(int) * 2 + c.n_tips.clip(upper=50) / 25
)
c.sort_values(["tree", "priority"], ascending=[True, False]).to_csv(OUT / "candidates.tsv", sep="\t", index=False)
print(ev.groupby(["tree", "cls"]).size().to_string())

if args.recent:
    from pango_aliasor.aliasor import Aliasor

    al = Aliasor(args.alias_key)
    R = [l.strip() for l in open(args.recent) if l.strip()]
    P = {al.parent(l) for l in R} - set(R) - {None}
    ev["recent"], ev["recent_parent"] = ev.node_pango.isin(R), ev.node_pango.isin(P)
    x = ev[ev.recent | ev.recent_parent]
    x.to_csv(OUT / "recent_events.tsv", sep="\t", index=False)
    print(f"recent/parent events: {len(x)} ({(x.cls == 'candidate').sum()} candidates) -> recent_events.tsv")
