---
name: sc2-tree-reversions
description: >
  Find and triage reversions (back-mutations, nuc and aa) in the SARS-CoV-2 Nextclade reference
  trees (staging BA.2.86.json / wuhan.json / proteins.json), decide artefact vs real with LAPIS
  plus lab-clustering, and turn artefacts into lineage_overwrite.tsv lines or constraint.nwk edits.
  Use whenever QC-ing SC2 trees before a dataset release, when a lineage tip shows a mutation
  "reverting" an ancestral one (e.g. S:T346R under an R346T branch), when a 3'UTR deletion
  reappears as -29734G..., when Auspice shows hundreds of S:I19T / ORF1a:Y13H style mutations on
  XBB/XFG/XDV branches (the rec_parent dummy node), or when asked "is this reversion real".
---

# SC2 tree reversions

**Fast path:**
1. Run `scripts/find_reversions.py`, then `scripts/triage.py --recent ...`.
2. Read the `candidate` rows of `recent_events.tsv`.
3. Check each one against lineage notes and proposals, then `scripts/lapis_check.sh`.
4. Artefact → `lineage_overwrite.tsv` line, or a constraint.nwk edit if the cause is topology.

Data fetch, the recent-lineage list and shared conventions are in `../sc2-tree-qc/SKILL.md`. This skill does not repeat them.

## What it finds
A reversion is a branch mutation whose new state is one the site already had higher up the root→node path. Each site's history starts as [Wuhan state, root-node state], so mutations back to Wuhan count even in the BA.2-rooted tree. The scripts flag four kinds:
- **Topology artefacts.** A lineage is nested under the wrong sibling and "reverts" the sibling's mutation. Cause: lineages missing from `defaults/constraint.nwk`.
- **Consensus artefacts.** Dropout or reference-filling in the synthetic per-lineage sequence, e.g. 3'UTR deletion fills, ORF8, S:NTD, 22.8–23.0k RBD gaps.
- **Real homoplasic reversions.** S:478T/K, S:K679N, S:R493Q, S:W452R and the like.
- **Structural, not errors:**
  - top recombinant branches reverting root state (that is the recombination);
  - BA.1/BA.3/BA.4/5 tips in the BA.2-rooted tree;
  - masked ends and position 44.

## Run
```zsh
S=.skills/sc2-tree-reversions/scripts; D=<dir with BA.2.86.json wuhan.json lineage_notes.txt alias_key.json recent_lineages.txt>; O=<workdir>
micromamba run -n py12 python $S/find_reversions.py --tree BA.2.86=$D/BA.2.86.json --tree wuhan=$D/wuhan.json \
  --tree proteins=$D/proteins.json --wuhan-json $D/wuhan.json --notes $D/lineage_notes.txt --alias-key $D/alias_key.json --repo . --outdir $O
micromamba run -n py12 python $S/triage.py --reversions $O/reversions.tsv --outdir $O \
  --recent $D/recent_lineages.txt --alias-key $D/alias_key.json
```
Run from the `sars-cov-2/` directory. It takes about 10 s. Add `--keep-rec-parent` to count reversions without the rec_parent filter (raw Auspice view).
The proteins tree has its own genes (nsp*, ORF10); their Wuhan states come from that tree's root_sequence. Its topology differs from wuhan at homoplasic sites, so proteins-only reversions are usually topology noise (e.g. S:346T pulling JN.1.11.2 and KP.2 together); compare against wuhan before reporting. Outputs:
- `reversions.tsv`: one row per site and branch, nuc and aa.
- `rec_parent_mutations.tsv`
- `events.tsv`: contiguous deletion runs merged, aa attached by codon.
- `candidates.tsv`: ranked.
- `recent_events.tsv`: rows where node_pango is a recent lineage or its parent.

## Interpret
- Look first at `cls == candidate` in `recent_events.tsv`. Count the other classes but don't verify them.
- Key columns:
  - `reverts` / `orig_pango`: what was undone, and where.
  - `orig_is_root_state`: the reversion goes back to Wuhan.
  - `note_mentions`: the note lists this reversion, e.g. "S:K478T (rev)". Treat it as real.
  - `orig_in_note`: the undone mutation is note-defining. Suspicious.
  - `overwrite`: an overwrite already exists.
- An empty `aa` with an S-site nuc reversion is usually a codon change, not an aa reversion. For example `A22898G`+`G22899A` gives S:S446D. Check the branch's aa list before calling it a reversion.
- `S:K679N` is a genuine recurrent reversion. It is not lab-clustered: about 1% of JN.1-descendant sequences, 41 labs. The `22995` S:478 flip-flops are mostly documented real homoplasy.
- For a tip-only reversion of a parent mutation, print the subtree (node names, nuc and S mutations) to see whether the parent mutation sits on a branch it shouldn't. That is how topology artefacts show up.

## Verify
1. Read the lineage note and any parent notes in `lineage_notes.txt`. Then read the proposal: `gh issue view <n> -R sars-cov-2-variants/lineage-proposals --json body,comments`. Proposals often state "all X samples have Y rev", or give the exact branch mutation list.
2. Use LAPIS open (`lapis.cov-spectrum.org/open/v2/sample`, GenBank only).
   - **`pangoLineage` and `nextcladePangoLineage` are stale for lineages under about 6 months old.** Define lineages with `advancedQuery` built from note-defining mutations, and exclude children by prefixing their defining mutation with an exclamation mark. For example, MC.10.1.7 proper is `ORF1a:1228G & ORF1b:1230I & !ORF1b:76I & !S:439K`.
   - Syntax: `22882T` (base), `22882-` (deletion), `S:440N`, `S:346.` (= reference). Combine with `&`.
   - Fields: `submittingLab`, `originatingLab` (mostly null), `country`, `dateYear`, `dateMonth`, `nextcladePangoLineage`, `pangoLineage`.
   - Run `scripts/lapis_check.sh 'L' 'R' 'A'`. It prints n_L, n_R, n_A, frac_R and the lab, country and month breakdowns for carriers vs the whole lineage.
   - Australian, South Korean and South African lineages often have 0 open sequences. Then the verdict rests on notes and proposals; say so.
3. Fan out: 5–10 items per Haiku batch in parallel, using `scripts/haiku_batch_prompt.md`. Spot-check 1–2 rows yourself.
4. Weigh the signals together. Lab clustering is one signal, not a requirement.

| Signal | Points to |
|---|---|
| Reverted state concentrated in 1–2 labs, or one country while the lineage is global | artefact |
| Same reversion, or the same set of mutations, on unrelated tips | artefact |
| Dropout-prone site (3'UTR, ORF8, S:NTD 21.6–22.2k, RBD 22.8–23.0k, ORF1a start), or reverted state = reference | artefact |
| Low or unstable fraction of carriers; single tip; a note-defining mutation reverted | artefact |
| frac_R near 1 across many labs and countries and stable over months; listed in note or proposal | real |

## Fixes
- **Consensus artefact** → a line in `profiles/clades/lineage_overwrite.tsv`. The format is `lineage<TAB>pos<TAB>char`. A position range `a-b` is allowed, and `char` can be `-`. `X*` applies to all descendants, with more specific entries winning. Examples:
  - `QF.7.2	29734-29759	-` puts back a deletion that was filled in.
  - `SS.1.1	28254	C` removes a spurious reversion.
  An overwrite on a parent propagates to its children, because `create_synthetic.py` starts each lineage from its parent's mutations.
- **Topology artefact** → add the missing lineages to `defaults/constraint.nwk`, or `constraint_X*.nwk` for recombinants, at the correct parent block. For example, under `internal_f29f63bd`: `(MC.10.1.6, PH.1), (MC.10.1.7, PJ.1, (PJ.2, PJ.2.1))`. Check with `grep -o 'MC\.10[^,()]*' defaults/constraint.nwk`.
- **Real but missing from the note** (e.g. PJ.2 S:K440N, RC.12 S:K679N): no tree fix. Optionally ask pango to update the note.

## Traps
- **`rec_parent` dummy node.** Created in `scripts/add_recombinants.py`, it gets a garbage reconstructed sequence:
  - wuhan/proteins: about 200 aa changes with no nuc changes (S T→I, ORF1a H→Y, S:*1274C);
  - BA.2.86: gap→T fills of BA.2 deletions, plus S:R346T and S:R493Q.

  Every recombinant top branch then "reverts" these. Fixed in the build by commit 4b34226 (rec_parent now has 0 mutations); keep the filter for older trees. `find_reversions.py` ignores them and dumps them to `rec_parent_mutations.tsv`. Any other tree walker must do the same, or you get about 37k bogus aa reversions. The root-cause fix is to pin `rec_parent` to the root sequence, e.g. with a zero-length root tip under it.
- **BA.2.86.json root.** `root_sequence` is the BA.2.86 dataset reference, not BA.2. The root branch carries about 100 mutations that turn it into BA.2. Apply them before seeding the history.
- **`exclude_sites.tsv`** (S:681, 484, 212) only affects topology (`augur tree --exclude-sites`). Mutations at those sites are still reconstructed and show up as reversions.
- **Position 44** flips often and lies inside the placement mask (0–50). `create_synthetic.py` already uses stricter reversion thresholds there. Ignore it.
- **`create_synthetic.py` thresholds.** A child drops a parent mutation only when fewer than 20% of its sequences carry it (more than 3 covered). It adds a mutation only above 90% (or 70% with fewer than 11 sequences). So a consensus reversion needs strong data support or missing coverage.
