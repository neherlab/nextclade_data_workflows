---
name: sc2-tree-monophyly
description: >
  Pango monophyly / homoplasy check for the SARS-CoV-2 Nextclade reference trees (BA.2.86.json,
  wuhan.json from nextstrain staging): finds lineages pulled out of their parent's subtree onto a
  branch shared with unrelated lineages (S:R346T, S:F456L, S:H445P, S:I478T/K478T reversion,
  S:N641K, S:T572I ...), sibling lineages grouped on a homoplasic branch, and parent tips that
  are not ancestral to their own children (consensus dropouts). Classifies each case as convergence
  or artefact and turns it into a constraint .nwk edit (defaults/constraint*.nwk) or a
  profiles/clades/lineage_overwrite.tsv line. Use whenever QC-ing an SC2 tree before a dataset
  release, when a new lineage sits in the wrong place in the tree, when "lineage X is grouped with Y",
  "two W193R/R346T branches", "lineage not monophyletic", or when deciding what to add to a constraint tree.
---

# SC2 tree monophyly / homoplasy check

**Fast path:**
- Run `monophyly.py` and then `recent_items.py`. Every `cross` row that involves a recent lineage is a real problem.
- The cause is almost always that **the displaced lineage is missing from the constraint tree**.
- The fix is to add it inside its parent's clade in `defaults/constraint*.nwk`.

Inputs and fetching (staging JSONs, `alias_key.json`, `lineage_notes.txt`, `recent_lineages.txt`) are described in the `sc2-tree-qc` skill. This skill does not repeat them. Use `micromamba run -n py12 python` (it has `pango_aliasor` and Bio). Scripts are in `scripts/` and each prints its usage at the top.

## Why it happens (read once)
- **Constraints cover only some tips.** The trees are built with IQ-TREE `-g pruned_constraint.nwk`, so only tips that are *in* the constraint are constrained. In Oct 2026, about half the tips and about 95% of newly designated lineages were missing.
- **Unconstrained tips follow homoplasies.** An unconstrained child can leave its parent's clade and follow a homoplasic mutation.
- **Duplicate branches get created.** Suppose a convergent sibling is constrained *outside* the parent clade, for example PQ.42 (W193R+I478T) outside PQ.2. IQ-TREE then creates a second branch for the shared mutation, and the unconstrained parent's children join it.
- **Polytomies don't help.** A multifurcating constraint clade allows any resolution inside it, so siblings within a constrained polytomy can still be grouped by homoplasy. To stop that, nest each child with its own descendants.

## Run
```sh
S=.skills/sc2-tree-monophyly/scripts; D=<dir with staging jsons + alias_key.json + lineage_notes.txt>; O=<workdir>
for b in BA.2.86 wuhan; do
  micromamba run -n py12 python $S/monophyly.py      $D/$b.json $D/alias_key.json defaults $O/${b}_monophyly.tsv
  micromamba run -n py12 python $S/find_homoplasy.py $D/$b.json $D/alias_key.json $D/lineage_notes.txt $O/$b
done
micromamba run -n py12 python $S/recent_items.py $D/alias_key.json $D/recent_lineages.txt $O/recent_items.tsv \
  BA.2.86=$D/BA.2.86.json:$O/BA.2.86_monophyly.tsv:$O/BA.2.86_groupings.tsv \
  wuhan=$D/wuhan.json:$O/wuhan_monophyly.tsv:$O/wuhan_groupings.tsv
micromamba run -n py12 python $S/constraint_coverage.py $D/BA.2.86.json defaults $O/missing_from_constraint.txt $D/recent_lineages.txt
micromamba run -n py12 python $S/inspect_nodes.py $D/BA.2.86.json defaults <TIP_OR_NODE> ...   # subtree + constraint context
```
All runs take about 1 minute in total.

## Reading the output
**`*_monophyly.tsv`** (the main signal) has one row per displaced clade, deduplicated to the most specific lineage L.
- `kind`:
  - `cross`: the clade sits on a branch shared with foreign lineages (listed in `partners`). Mutations along the shared path are in `shared_aa`/`shared_nuc`. This is the bad one.
  - `cross-ancestral`: the clade is grouped only with its own Pango ancestor's tip. This usually means the parent's consensus is wrong.
  - `basal`: the clade attaches above L's clade. A row with `host_pango == lineage` is a polytomy tie; ignore it.
- `*_in_constraint`: whether L, the displaced tips and the partners appear in any constraint tree (`c` = constraint.nwk, `c_XDV` = constraint_XDV.nwk, `-` = absent).

**`*_groupings.tsv`** lists nodes that group two or more children of a Pango parent P on a mutation-bearing branch while other children of P (or P's own tip) sit outside.
- `indep_in_notes` lists mutations that two or more grouped children each list in lineage_notes, which means Pango says they arose independently (homoplasy).
- Many rows are real unnamed intermediates. If the notes say "on X branch", the grouping is real; leave it.

**`recent_items.tsv`** keeps only the rows that touch a recent lineage. Rank those first, and only count the old rows.

## Verdict: convergence or artefact
Use all of the following signals together. Lab clustering is only one of them.

| Signal | Points to |
|---|---|
| Known convergent site: S:346, 445, 456, 475, 478 (reversion), 572, 641, 22N, 31F … | convergence |
| The same mutation is listed independently in the notes of the grouped lineages | convergence |
| The mutation recurs on many unrelated lineages from many labs | convergence |
| The parent's own tip lacks a mutation that most of its sequences carry | consensus artefact (dropout) |
| A dropout-prone site, reversion to reference, the 5'/3' ends, or a deletion missing from a recombinant | artefact |
| Low or unstable carrier fraction within the lineage, or one lab holding more than 50% of carriers but not more than 50% of the lineage overall | artefact |
| Site inside the first or last 100 nt (masked when the tree is built) | cosmetic; it cannot drive topology |

LAPIS (open, GenBank-only, no auth). Base URL: `https://lapis.cov-spectrum.org/open/v2/sample`. Write mutations as position plus base: `22995C`, `29734-`. The reference base is allowed. Use `L*` to include descendants.
```sh
curl -s "$U/aggregated?pangoLineage=PQ.2.1*&nucleotideMutations=22995C"          # carriers in lineage
curl -s -X POST "$U/aggregated" -H 'Content-Type: application/json' -d \
 '{"nucleotideMutations":["22995C"],"dateFrom":"2025-06-01","fields":["pangoLineage"],"orderBy":[{"field":"count","type":"descending"}],"limit":10}'
# same with "fields":["submittingLab"] / ["originatingLab"] / ["country"], optionally plus "pangoLineage":"X*"
```
- **Trap: new lineages are missing.** The open instance's lineage calls lag behind by months. Lineages from the last 3–4 months return `not a valid lineage`, or a count of 0. Query the parent with `*` plus the mutation instead, and say that GISAID-level data was not checked.
- **Trap: branch mutations are not reference mutations.** Tree branch mutations are relative to the parent node, not to Wuhan. `T22995C` in the BA.2.86 tree is a reversion, and in LAPIS it is `22995C`, which equals the reference.
- **Trap: `L*` includes descendants.** For a parent-tip check, also query the lineage without `*`.
- Haiku subagents work well for per-item LAPIS batches if you give them the exact queries above and a fixed TSV schema.

## Turning a finding into a fix
**Convergence: add the lineage to the constraint, inside its parent's clade.**
- Find the parent's clade name with `inspect_nodes.py`, or by searching the .nwk for the parent tip.
- Add each new child as `(child,grandchild,...)` inside the parent's children group. For example, in `constraint_XDV.nwk`, add `PQ.2.1.13,(PQ.2.1.16,TE.1),` into `internal_402da825`. Wrapping a child with its descendants is what stops them from being pulled apart.
- A sibling that is constrained outside the parent's clade causes the duplicate branch. Add the parent's missing children rather than moving that sibling.
- Lineages absent from all constraints never get flagged by a constraint conflict, so check `missing_from_constraint.txt` for the parents of every flagged lineage. Example: MC.10.1.4–8, PH.1 and PJ.* were missing from constraint.nwk, which surfaced as an S:T346R reversion grouping.
- Constraint names (`internal_xxxxxxxx`) are arbitrary unique labels; new ones only need to be unique.
- Recombinants go in `constraint_<X>.nwk`. Rebuild to confirm that the edit does not conflict.

**Consensus artefact: add a line to `profiles/clades/lineage_overwrite.tsv`** (TSV columns `lineage pos char`).
- Examples: `XFG.6	24034	T`, `RP.2.1	22482	T`, `XFN	29734-29759	-`.
- `pos` can be a range. `char` `-` means a deletion.
- A lineage ending in `*` applies to all descendants. It matches on the unaliased prefix, so `BA.2*` does **not** cover recombinants like XFN; add `XFN*` explicitly.
- Exact-lineage rows override wildcard rows.

**Broken lineage**, where the consensus lacks its parent's defining mutations: add an overwrite, or exclude it via `profiles/clades/excludes.txt`.
