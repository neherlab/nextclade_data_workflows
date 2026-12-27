---
name: sc2-tree-missing-muts
description: >
  Check that the defining mutations in Pango lineage_notes.txt are present in the SARS-CoV-2 Nextclade
  reference trees (BA.2.86.json, wuhan.json on nextstrain staging). Also check that they sit on the lineage's
  own path and are inherited by its descendants. Then turn the misses into lineage_overwrite.tsv lines.
  Use whenever QC'ing SC2 staging trees before a dataset release, when a newly designated lineage's spike
  mutation (e.g. S:H445P, S:R346K) is "missing from the tree", when a tip looks identical to its parent, when
  Nextclade calls a lineage as its parent, or when asked "which lineage-defining mutations are missing or wrongly
  placed", "parse lineage notes", "missing muts", "lineage_overwrite".
---

# sc2-tree-missing-muts

**Fast path:** to check the recent lineages, run `scripts/check_notes.py` and `scripts/recent_checks.py` (below). A missing
spike SNP whose child tip carries it on its own branch = consensus problem → add `lineage<TAB>pos<TAB>char` to
`profiles/clades/lineage_overwrite.tsv`. Data fetch and shared conventions: see `.skills/sc2-tree-qc/`.

## What it finds
- **missing**: a note mutation is not in the tip genotype. Tips are synthetic per-lineage consensus sequences, and the
  ancestral reconstruction does not change tip states. So a miss means the consensus lacks the mutation (or the note
  is wrong, or there is an alignment-representation mismatch). It is never caused by tree placement.
- **placed above**: the nearest pango-ancestor tip already carries the lineage's mutation (`parent_status=present`).
  Usually the parent consensus is dominated by child-lineage sequences.
- **descendant gaps**: a lineage's mutation is absent in some pango-descendant tips. The descendant consensus lost it,
  or the note's reversion is real.
- **nearby_hits**: for a miss, the branches within 3 nodes up that do carry the exact mutation. A hit on the child's
  tip branch is the strongest "real, sits one level too low" signal.

## Run
From `sars-cov-2/`, with DIR holding `BA.2.86.json`, `wuhan.json`, `lineage_notes.txt` and `alias_key.json` (fetch
these as in `sc2-tree-qc`):
```zsh
S=.skills/sc2-tree-missing-muts/scripts; D=<data dir>; O=<workdir>
micromamba run -n py12 python $S/check_notes.py --data $D --out $O          # all lineages, ~30 s
micromamba run -n py12 python $S/recent_checks.py --data $D --recent $D/recent_lineages.txt --out $O
```
This needs `biopython` and `pango_aliasor` (both in py12). Outputs:
- `results.tsv`: every parsed mutation, with `status` present/missing/neg_ok/neg_violated/not_checkable and
  `tip_state`, `masked`, `nearby_hits`, and `other_tree` (the same check in the other tree).
- `descendant_gaps.tsv`
- `parsed_notes.tsv` and `unparsed_notes.tsv`
- `recent_checks.tsv` plus stdout: the flagged rows, then each flagged lineage's tip-vs-parent diff and tip-branch
  mutations. Use those mutations as LAPIS anchors and for overwrite design.

### Recent-lineage list from pango-designation history
```zsh
cd ~/code/pango-designation && git fetch -q origin
OLD=$(git rev-list -1 --before=2026-06-01 origin/master)
comm -13 <(git show ${OLD}:lineage_notes.txt | cut -f1 | grep -v '^\*' | sort -u) \
         <(git show origin/master:lineage_notes.txt | cut -f1 | grep -v '^\*' | sort -u) | grep -v '^Lineage$' > recent_lineages.txt
```
In zsh, write `${OLD}:lineage_notes.txt`. Bare `$OLD:l…` is parsed as a history modifier (`:l` lowercases). Lineages
whose note *changed* need a separate check: `diff` the two `git show` outputs.

## Notes parser: what it handles, and what to do with the unparsed lines
- Gene-prefixed aa: `S:F456L`, `ORF1a:T4175I`, case-insensitive (`ORf1a`, `Orf9b`). `ORF1ab:`, and `nsp12:` via the
  nsp start table, are mapped to ORF1a/ORF1b. **`ORF1a:` with pos > 4401 is ORF1ab numbering**, so it maps to ORF1b
  pos−4401 (e.g. GA.10 `ORF1a:V4520I`).
- `ORF10` is not annotated in the trees, so it shows as `not_checkable`. Check it by nucleotide instead: ORF10 starts at
  29558, so codon n starts at 29558+3(n−1). For example SV.2.6 ORF10:Q29* = C29642T.
- Deletion forms: `S:Y144-`, `S:S31del`, `S:31del`, `ORF1a:del82-86`, `S:185-189del` and `S:Δ` are expanded per
  residue. `ins…` and `S:180/184del` are ignored.
- Nucleotide: `C12345T`, and `A261G reversion`.
- Bare aa after a gene-prefixed one in the same comma clause inherits the gene (`S:K444T and G446S`).
- Clause scoping: `without|lacking|lack of|absence of` → negated (expect absent: `neg_ok`/`neg_violated`).
  `rev|reversion` → accept either notation, because notes write a reversion both as the original (`S:K444T reversion`)
  and as the reversion itself.
- `Alias of …`, URLs and `#1234` are stripped first. Context mentions ("on C10615T branch", "on branch with S:R346T")
  are kept: they must be present in the genotype too, though not necessarily on the lineage's own branch.
- **Unparsed** (~2200 of ~6000 lineages): almost all are old geography-only notes, pre-Omicron free text
  (`"(L18F, L452R, …)"`, `681R`), or recombinant notes (`Recombinant lineage of A, B (breakpoints …)`).
  - For recent unparsed lineages, read the lines in `unparsed_notes.tsv`.
  - For recombinants, check only that the tip exists in BA.2.86.json/wuhan.json. Breakpoint checks belong to the
    recombinant/constraint skills.
  - Do not extend the regexes for old free text. Count those lines and move on.

## Interpret / traps
- **Tip genotype = `root_sequence` + the root node's own branch mutations + the path.** In BA.2.86.json the
  root_sequence is not BA.2; the root branch carries ~100 mutations that turn it into BA.2. Mutations at or above BA.2
  live in that root state, not on branches.
- **Tree choice:** BA.2 descendants (uncompressed `B.1.1.529.2.*`) and **all recombinants**, including aliased ones
  whose letters don't start with X (PQ, SV, SZ, RP, NB, TF… uncompress to `X…`), go to BA.2.86.json. Everything else,
  including BA.3.2 (`RE.*`, `SS.*` = `B.1.1.529.3.*`), goes to wuhan.json. Never count a non-BA.2 lineage as missing
  from BA.2.86.
- **Deletion representation ≠ missing.** PJ.2.1 has a 6-nt deletion near 23423–23431:
  - BA.2.86.json renders it as S:V622-,A623-.
  - wuhan.json and Nextclade/LAPIS render it as S:V620-,P621-,A623S (23423–23428 deleted plus G23429T).
  - The note's `S:S621P, S:A623S` is a third rendering of the same indel.

  Other cases of this kind: N:G34E next to the BA.2.86 N:31-33 deletion (tip state `-`), and ORF7b:F14-, S:I210T/S at
  the 211–212 deletion. Whenever `tip_state` is `-`, or the mutation sits next to an indel, compare `other_tree` and
  LAPIS before calling it missing.
- **Codons are lineage-relative.** BA.2.86 lineages have S:445 = CAT (H) and S:1143 = CTT (L). So H445P = A22896C,
  H445R = A22896G and L1143F = C24989T. Read the base from the child's tip branch or from LAPIS
  `nucleotideMutations`; don't derive it from the Wuhan codon.
- Masking: only nt 1–100 and 29804–29903 are masked (`augur mask`). `defaults/exclude_sites.tsv` affects tree topology
  only; the mutations still appear on branches.
- Synthetic-consensus thresholds (`scripts/create_synthetic.py`): a new mutation is added at freq > 0.9 (≥ 0.7 if
  < 11 sequences). An inherited mutation is dropped at < 0.2 among > 3 sequences. So a single-SNP lineage whose
  sequences are partly misassigned parent sequences loses its SNP. That is the common failure for new lineages
  (SZ.3, SV.4.3, SV.2.6.1, PQ.2.4.5, RP.2.1 on 2026-10-09).
- A parent tip carrying the child's mutations (PJ.2 has PJ.2.1's D839K/A958S) means the parent's own sequences are
  rare. That is low-impact; fix it only if Nextclade mis-calls the child.

## Verification
- **Open LAPIS** `https://lapis.cov-spectrum.org/open/v2/sample/…`:
  - Endpoints: `aggregated`, `nucleotideMutations`, `aminoAcidMutations` (with `minProportion`), and `details`
    (`fields=strain,date,country,pangoLineage,nextcladeCoverage`).
  - Filters: `pangoLineage=X*`, `nucleotideMutations=C1T,G2A` and `aminoAcidMutations=S:H445P,ORF1b:T2537I`. Comma
    means AND.
  - Pitfalls: the instance is GenBank-only, its `pangoLineage` calls are stale (new lineages have 0 sequences), and an
    unknown alias can return an error with no `data` key.
  - So for new lineages, use **anchor queries**: count(anchors) vs count(anchors + target), where the anchors are
    mutations from the tip branch (printed by `recent_checks.py`).
  - Check the anchor hits with `details` before trusting a fraction. Single or homoplastic anchors match unrelated
    sequences: on 2026-10-09, S:S98F+S:G476S matched 2021 B.1.221 sequences.
- **Proposals:** `gh issue view <n> -R sars-cov-2-variants/lineage-proposals` (the issue number is in the note,
  `from …#n`) gives the branch order and the exact nucleotide (e.g. "S:H445P (22896C)").
- Fan out LAPIS batches to Haiku with a prebuilt URL table. Spot-check its filtering: once it reported "no S:6xx
  entries" although S:V620- etc. were present.

## Fixes
- `profiles/clades/lineage_overwrite.tsv` is tab-separated with header `lineage pos char`, and groups are separated by
  blank lines:
  ```
  SZ.3	22896	C

  RP.2.1	22482	T
  RP.2.1	24989	T
  ```
  - An overwrite applies to that lineage and is inherited by its descendants.
  - `char` = the reference base removes a mutation.
  - `char` = `-` gives a deletion.
  - `pos` may be a range (`21633-21641`).
  - `LIN*` applies to the whole subtree (general entries first, exact entries win).
- Add an overwrite only when the mutation is real: the child carries it, or the proposal or LAPIS supports it. Note
  wrong or outdated → report it for a pango-designation note fix instead. Alignment-representation cases → no fix.
- A descendant missing a parent's mutation (RP.2.1 lost RP.2's S:T307I) → overwrite the descendant back to the parent
  state.
