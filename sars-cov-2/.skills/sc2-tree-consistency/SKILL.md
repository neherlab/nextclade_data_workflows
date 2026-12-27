---
name: sc2-tree-consistency
description: Completeness and cross-tree consistency check for the SARS-CoV-2 Nextclade reference trees (BA.2.86, wuhan-hu-1/orfs, wuhan-hu-1/proteins). It finds designated Pango lineages missing from a tree and works out why, compares tip genotypes and placement between BA.2.86 and wuhan, and compares wuhan with proteins. It also checks Nextclade_pango labels on internal nodes, Nextstrain clade labels and monophyly, ref_nodes against current clades, long tip branches and placement_prior. Use whenever someone asks if the SC2 staging trees are complete, consistent or ready for release, whether a newly designated lineage or recombinant (XH*) made it into the tree, why a lineage is missing from the Nextclade tree, why wuhan and proteins disagree, or whether the ref_nodes cover new clades.
---

# SC2 tree consistency / completeness

**Fast path.** Fetch the inputs with `sc2-tree-qc` (`.skills/sc2-tree-qc/scripts/fetch_inputs.sh`), then run the three scripts below. Most of the output is expected noise. The rules under "Interpret" tell you what actually matters.

```sh
S=.skills/sc2-tree-consistency/scripts; D=investigations/<date>-sc2-tree-qc/data; O=investigations/<date>-sc2-tree-qc/04-consistency
curl -sS https://raw.githubusercontent.com/nextstrain/ncov/master/defaults/clades.tsv -o $O/clades.tsv
micromamba run -n py12 python $S/coverage.py  --data $D --repo . --out $O --recent $D/recent_lineages.txt
micromamba run -n py12 python $S/crosstree.py --data $D --repo . --out $O
micromamba run -n py12 python $S/nodeattrs.py --data $D --repo . --out $O --clades $O/clades.tsv
```
Run these from `sars-cov-2/`. They need `pango_aliasor`, which is in the py12 env. Each takes 20–60 s. `load.py` is the shared loader: each node's `.geno` is its full state relative to Wuhan-Hu-1, so trees with different references can be compared directly.

## Interpret

### Coverage (`coverage.py` → `missing_tips.tsv`)
- **Represented = a tip, OR descendant tips are present.** BA.3.2, B.1.1.529 and LF.3.1 have no tip of their own but have labelled nodes above their children. Never report those as missing.
- **Scope comes from `scripts/synthetic_pick.py`:**
  - wuhan/proteins hold all Omicron, all X* recombinants, and the pre-Omicron lineages listed in `defaults/nr.tsv`.
  - In BA.2.86, only BA.2 descendants count as omissions. That includes BA.2-derived recombinants, but not families listed in `profiles/clades/BA.2.86/excluded_recombinants.txt`. The tree also contains BA.3/4/5 and outgroup tips, which is fine.
  - `profiles/clades/excludes.txt` applies to every tree.
- **Why an in-scope lineage is still absent:** a synthetic sequence is only built when designated strains from pango `lineages.csv` match the Nextstrain metadata by strain name.
  - Chinese designations named `CHN/XXCDC-2024-…` never match: GISAID uses `Anhui/…`, `Henan/…`. JN.1.49.3 is the case that hit this.
  - To check, `grep ",LINEAGE$"` pango-designation `lineages.csv` for the designated strain names, then grep those names in `data/metadata.tsv.zst`. Count the lineage's sequences in metadata column 5 (`pango_lineage`) as well.
  - No designated strains at all, or none matched, means it's expected by mechanism. It's fixable in the designation name join.
- **`*NAME` lines in lineage_notes** can coexist with a live line of the same name, because withdrawn names get reused (HK.3.11, KP.2.14.1, PC.2). Trust the non-star line.
- **New recombinants:** a single-tip recombinant (no sublineages) sits under `rec_parent`. It needs no `tree-recombinants` entry in `profiles/clades/builds.yaml` and no `defaults/constraint_X*.nwk`. Every family **with** sublineages must be in `tree-recombinants`.

### Cross-tree (`crosstree.py`)
- **BA.2.86 vs wuhan genotypes:** gap-vs-base at neighbouring positions is the same deletion aligned against two references. Examples: 22028/22034, 28270/28271, 238/241, 23009/23012. Ignore these. Only base-vs-base differences are real inconsistencies.
- **Parent-label differences:** recombinant top-levels and outgroups differ by design, because `rec_parent` hangs off B in one tree and BA.2 in the other; the script already drops them. The rest come from homoplasy at S:346/445/478/679 and 22995 (PQ.2/PQ.17, PE.1/PE.4, LF.9, HA.*). Report the recent ones.
- **wuhan and proteins come from separate tree runs** with the same input. Tip genotypes match, apart from equivalent gaps at 29574–29582. About 70 clades differ by polytomy or homoplasy resolution, which is expected.
  - What matters is an internal `Nextclade_pango` label that differs between them, especially at a clade root.
  - Example: in proteins the 26C root was labelled PQ.16.1.1 and contained the PQ.16.1 tip.

### Node attributes (`nodeattrs.py` → `nodeattrs.json`)
- **`ref_node_missing_clades`:** clades in the tree that a ref_node `qry` list doesn't cover. Only clades descended from the ref-node lineage matter. For JN.1 that means 26A–E, and not 25I (BA.3.2).
  - Compare against `profiles/clades/*/auspice_config.json` at HEAD and in the working tree. Staging may have been built from an older config.
  - Fix by extending the `qry` list, or by dropping `qry` (a node-only criterion), then rebuild.
- **`internal_label_not_ancestor` / `tip_outside_pango_parent_clade`:**
  - Old, ignore: the outgroup scaffold (BA.2/B.1.1.529 nodes over A, B, BA.1, …), BA.4 inside BA.2, BL.1, BY.1/BA.2.75.6, BQ.1.1.74.
  - Real: a node labelled with a sibling lineage. Example: QF.2.3.1 grouped with QF.2.1 because both carry S:N641K, while its tip branch carries QF.2.3's C13247T.
- **`tip_lacks_clade_defining`:** these don't change clade calls, because Nextclade assigns clades by placement. Check each against the note: "S:K679N (rev)" and "S:T19I rev" mean real. Unexplained ones are consensus artefacts.
- **`clade_not_monophyletic`:** a single row at the root (19A, or 21L in BA.2.86) is the outgroup scaffold and is expected.
- **`long_tip_branch`:**
  - Known real saltations: BA.2.87.1, B.1.640.1, BJ.1, BA.2.83, PJ.2.1.
  - Deletions that a note designates are real. Examples: TB.2 ORF8 del33-65; the ORF7a deletions in BE.7, BA.5.3.x and JH.2.
  - Verify new ones with Haiku. Use `haiku_longbranch_prompt.md`, give each Haiku 10–20 lineages, and spot-check 2–3 results yourself.
- **`placement_prior`:** recent lineages sit at the floor, around −9.5 to −10, because they had no placements in the previous run. Outgroup tips in BA.2.86 have high priors, because pre-Omicron queries land on them. Both are expected.

## Verification that worked
- **LAPIS open** (`lapis.cov-spectrum.org/open/v2`) has GenBank data only.
  - Use `nextcladePangoLineage=` (supports `X*`), because `pangoLineage=` is often empty for recent lineages.
  - The response has no `data` key when the lineage is unknown.
  - Useful queries: `sample/nucleotideMutations?nextcladePangoLineage=L&minProportion=0.3&dataFormat=tsv`, and `sample/aggregated?nextcladePangoLineage=L*&nucleotideMutations=C8782T`.
  - A count of 0 among 50 or more sequences means the consensus carries an artefact.
- **Designation-sample bias:** a lineage's designated sequences can over-sample one sub-branch. C8782T entered the PQ.16.1.1/SV.1 consensus this way (0/142 in LAPIS). Check the proposal issue (`gh issue view N -R sars-cov-2-variants/lineage-proposals`) for where the mutation actually sits.
- **Exploring a region:** `scripts/subtree.py --data D --repo . --out O --tree wuhan --node LINEAGE [--up 2]` prints the subtree with mutations, labels and clade.

## Findings → fixes (report these; don't edit them yourself)
- **Consensus lacks or gains a mutation:** add a line to `profiles/clades/lineage_overwrite.tsv`, written as `LINEAGE<TAB>pos<TAB>base`. For example, `RP.2.1	24989	T` forces the mutation, and `PQ.16.1.1	8782	C` removes an artefact. A `LIN*	start-end	-` range is also accepted. Descendants inherit the line unless they override it.
- **Lineage grouped by homoplasy:** nest it in the right `defaults/constraint*.nwk`, for example `(QF.2.3,QF.2.3.1)` in `constraint_XFG.nwk`, or `(PQ.16.1,(PQ.16.1.1,…))` in `constraint_XDV.nwk`. Constraints are partial, so check with `grep -oE "[(,]NAME[,)]"` before you add one.
- **Missing lineage that is in scope:** fix the designation strain-name mapping; there's no tree fix.
- **ref_nodes stale:** fix `auspice_config.json` (all 3 builds), then rebuild.

## Traps
- ncov `clades.tsv` parent rows have 3 fields and mutation rows have 4. Apply mutation definitions root-first, so that child clades override parents: 20A redefines 19A's 14408.
- Under zsh, `[(,]$l[,)]` in grep is a subscript error. Use `"[(,]${l}[,)]"` with `-E`.
- The local `builds/` and `auspice/` dirs are stale. Use the staging JSONs.
