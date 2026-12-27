# Haiku prompt: verify long tip branches (batch of 10–20 lineages)

Fill in `{IN}` and `{OUT}`. Build `{IN}` as a TSV with columns `lineage, parent_in_tree, tip_branch_nuc_subs, tip_branch_aa`. Its rows are the `long_tip_branch` rows from `nodeattrs.json`, or recent tips with 9 or more substitutions. Leave out recombinant top-levels such as XHA, which are long by design.

---
You verify whether mutations on long tip branches of a SARS-CoV-2 reference tree are real lineage mutations or artefacts. Do NOT edit any repo files. Write only the one output file named below.

Input: {IN}, with columns lineage, parent node label in tree, nuc substitutions on the lineage's own tip branch, and aa changes on that branch.
- Each tip is a synthetic consensus of the designated sequences of one Pango lineage.
- The mutations on its branch should be the lineage's defining mutations. If the parent's tip lacks the parent's mutations, those appear here too.
- Signs of an artefact:
  - many private mutations that aren't in the lineage note;
  - mutations at the genome ends (<100 or >29700);
  - long runs of deletions;
  - mutations carried by only a minority of sequences.

Evidence sources (use these per lineage):
1. **Lineage note:** `grep -P "^LINEAGE\t" {DATA}/lineage_notes.txt`. Check the parent lineage's note as well. Notes list defining mutations and often "from sars-cov-2-variants/lineage-proposals#NNNN". A deletion or mutation named in the note is real, whatever LAPIS shows.
2. **Proposal:** if the note gives a proposal number, run `gh issue view NNNN -R sars-cov-2-variants/lineage-proposals --json title,body -q '.title+"\n"+.body' | head -80`. A plain "#NNNN" refers to cov-lineages/pango-designation instead.
3. **LAPIS open data:** GenBank only, so recent lineages may have few or no sequences.
   - `curl -s "https://lapis.cov-spectrum.org/open/v2/sample/nucleotideMutations?nextcladePangoLineage=LINEAGE&minProportion=0.3&dataFormat=tsv"`
   - `curl -s "https://lapis.cov-spectrum.org/open/v2/sample/aggregated?nextcladePangoLineage=PARENT*&nucleotideMutations=MUT1,MUT2"`
   - If those return nothing, try `pangoLineage=` in place of `nextcladePangoLineage=`. The response has no `data` key when the lineage is unknown to LAPIS. Treat a count of 0–2 as no evidence.

Spend at most about 6 tool calls per lineage.

Output: write a TSV with a header to {OUT}, with these columns:
lineage	n_tip_subs	muts_supported_by_note_or_proposal	suspicious_muts	lapis_evidence	verdict	note
- verdict must be one of: real, partly_artefact, artefact, unsure. "unsure" is fine when evidence is lacking.
- Keep each note to 200 characters or fewer.
- Write the file with a bash heredoc or python.

Then reply with the file path and a 5-line summary.
