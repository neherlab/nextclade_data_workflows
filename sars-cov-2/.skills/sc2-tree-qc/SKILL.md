---
name: sc2-tree-qc
description: Pre-release QC of the SARS-CoV-2 Nextclade reference trees (BA.2.86, wuhan-hu-1/orfs, wuhan-hu-1/proteins) built by this workflow — entry point that fetches staging trees and pango data and fans out the four checks (reversions, monophyly/homoplasy, missing lineage-note mutations, cross-tree consistency). Use when asked to check/QC/review the SC2 staging trees before a Nextclade dataset release, or to look for reversions, artefactual groupings, or missing defining mutations.
---

# SC2 reference tree QC

Four checks, each its own skill with scripts:

| Check | Skill | Finds | Typical fix |
|---|---|---|---|
| Reversions | `sc2-tree-reversions` | back-mutations on branches; artefact vs real | `lineage_overwrite.tsv` |
| Monophyly / homoplasy | `sc2-tree-monophyly` | lineages pulled together by shared muts, lineages outside their parent's clade | constraint `.nwk` (real convergence) or `lineage_overwrite.tsv` (artefact) |
| Missing defining muts | `sc2-tree-missing-muts` | lineage-note muts absent from the tip's root→tip genotype | `lineage_overwrite.tsv` |
| Consistency / completeness | `sc2-tree-consistency` | missing tips, cross-tree diffs, node labels, ref_nodes, long tip branches | config / excludes / constraints |

## 1. Fetch inputs

```
.skills/sc2-tree-qc/scripts/fetch_inputs.sh investigations/<date>-sc2-tree-qc/data [since YYYY-MM-DD]
```

Writes `BA.2.86.json`, `wuhan.json`, `proteins.json` (staging), `lineage_notes.txt`, `alias_key.json`
(pango-designation `origin/master`), `recent_lineages.txt`. Use staging JSONs as truth — local `builds/`
and `auspice/` are whatever was last built on this machine and are often months old.

## 2. Scope and priorities

- **Focus on lineages designated in the last ~4 months** (`recent_lineages.txt`) and their parents.
  Long-standing issues in old lineages: count them, don't verify.
- BA.2.86 tree is rooted at BA.2 and holds only BA.2 descendants (incl. BA.2-derived recombinants).
  Everything else is absent by design; use wuhan for the full set. Root-state muts are not on any branch.
- A lineage with descendant tips but no own tip (e.g. BA.3.2 → BA.3.2.1, BA.3.2.2) is represented, not missing.
- Ignore clade-label issues for clades whose designation is still pending.
- Withdrawn names get reused: a `*NAME` line in lineage_notes only means withdrawn if there is no live `NAME`
  line (HK.3.11, KP.2.14.1 and PC.2 each have both). Never flag a tip as withdrawn without checking.

## 3. Facts about the trees that drive interpretation

- Each tip = synthetic consensus of one Pango lineage (`scripts/create_synthetic.py`, from per-sequence
  nextclade substitutions + `profiles/clades/lineage_overwrite.tsv`). So "missing" or "extra" muts are usually
  consensus problems (dominant side branch, dropout filled with reference), fixed by overwrite lines.
- Topology is constrained by `defaults/constraint.nwk` and `defaults/constraint_X*.nwk`. Lineages not in the
  constraint float and get pulled by homoplasic muts (S:346, S:445, S:478, S:641 …).
- Recombinants hang under a dummy `rec_parent` node (`scripts/add_recombinants.py`) with a nonsense
  reconstructed sequence; its children show thousands of bogus aa "reversions". Filter it out.
- wuhan and proteins are separate tree runs; topology differences at homoplasic sites are expected noise,
  differences in tip genotype are not.

## 4. Deciding real vs artefact

Evidence, weighed together (no single one is required):
- Same mutation / same *set* of mutations recurring on unrelated branches.
- Carriers clustered by lab (LAPIS `fields=submittingLab,originatingLab,country`, compare to the lineage's lab mix).
- Dropout-prone or amplicon-boundary site; ORF1a start, ORF8, 3'UTR (29734-29759 deletion), 5' end (C44T).
- Reversion to reference state (gap filled with reference).
- Low or time-unstable fraction within the lineage; single tip.
- Named in lineage note / pango or lineage-proposals issue → likely real.

CoV-Spectrum open LAPIS (`https://lapis.cov-spectrum.org/open/v2/…`) is GenBank-only: stale pango calls and few
recent sequences. Select lineages by their defining mutations rather than `pangoLineage`, and state plainly
when a verdict rests only on notes/proposals.

## 5. Editing constraint trees

- Validate before and after editing:
  `micromamba run -n augur python .skills/sc2-tree-qc/scripts/validate_constraint.py --alias data/alias_key.json --notes data/lineage_notes.txt [--recent data/recent_lineages.txt] defaults/constraint*.nwk`
  It reports duplicate names, typos (e.g. `LF.7.3.5.LF.7.3.6`, trailing dots — Bio.Phylo accepts these silently,
  leaving the lineages unconstrained), withdrawn lineages, tips outside their Pango parent's clade, and designated
  children of constrained parents that are missing from every constraint. The "outside parent clade" hits for old
  lineages (B, BA.5.2.1, BA.2.75 …) are deliberate groupings; judge new hits only.
- Convention: `(Parent,(child1,(child2,grandchild),child3))` — parent tip basal, children grouped. Sometimes unrelated
  siblings are grouped deliberately to stop them joining something else (e.g. `(PQ.2.2,PQ.2.3,(PQ.2.4,…))`); keep those.
- iqtree `-g` only constrains the tips it lists: unconstrained tips can land *inside* a constraint clade. If they
  break up the clade's shared mutations, its stem gets near-zero length and `--polytomy` collapses it, so the clade
  vanishes from the tree (e.g. (PE.4,PE.4.1) swallowed by unconstrained PE.1.x). A pair constraint fails when the
  parent's other children float — constrain the competing siblings too. Check which constraint clades survived:
  `.skills/sc2-tree-monophyly/scripts/constraint_displayed.py builds/<b>/pruned_constraint.nwk builds/<b>/tree_raw.nwk`
  (most non-displayed clades are harmless sibling groupings with no shared mutation).
- Add a lineage's whole known subtree when fixing a misplacement; add new children to an existing parent group.
  Don't bulk-add every unconstrained lineage — floating is fine unless a check shows misplacement.
- Reformat after editing: `micromamba run -n augur nwkfmt defaults/<file>.nwk --inplace` (names new internal nodes;
  `nwkfmt` in py12 lacks `typer`).
- 3'UTR deletion 29734-29759: the `BA.2*`/`BA.4*`/`BA.5*` overwrite wildcards don't reach recombinants; every
  recombinant root with a BA.2/4/5-derived 3' end needs its own `X*	29734-29759	-` line (not XBC, not BA.1/Delta 3' ends).

## 6. Running it as a fleet

One Opus agent per check, each owning one numbered report in `investigations/<date>-sc2-tree-qc/NN-<topic>.md`
and its workdir `NN-<topic>/`; a shared `CONTEXT.md` with inputs, scope and the artefact criteria above.
Agents fan out per-item verification (LAPIS lookups, lab breakdowns) to Haiku in batches of 10–20 with exact
query templates and a fixed TSV output, then spot-check. Agents report proposed fixes; nobody edits repo
config until the coordinator has merged findings (several checks converge on the same lineage, e.g. RP.2.1
showed up as missing mut, misplacement and reversion).
