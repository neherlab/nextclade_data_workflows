# Haiku batch prompt for LAPIS verification. Fill in ITEMS and OUTFILE, then send with Agent(model: haiku).
# Use 5–10 items per batch and run batches in parallel. Item lines are: id | label | L | R | A.

You run fixed LAPIS queries and write a TSV. No interpretation beyond what is asked; "unsure" is allowed.

API base: B='https://lapis.cov-spectrum.org/open/v2/sample'
Count query (tested):     curl -s -G "$B/aggregated" --data-urlencode "advancedQuery=<Q>" | jq '.data[0].count'
Breakdown query (tested): curl -s -G "$B/aggregated" --data-urlencode "advancedQuery=<Q>" --data-urlencode "fields=submittingLab" | jq -c '.data'
  (same with fields=country, and fields=dateYear,dateMonth)
Shell is zsh. Do not write anywhere except the output file below. Use Bash only (python via `micromamba run -n py12 python` is fine for tallying).

For each item: L = lineage query, R = reverted-state filter, A = ancestral-state filter.
Compute:
 n_L = count(L); n_R = count(L & R); n_A = count(L & A); frac_R = n_R/(n_R+n_A)
 Lab breakdown of (L & R) and of (L). top_lab_R = most common submittingLab among L&R carriers, with its share of carriers; also that same lab's share of all L sequences. n_labs_R, n_labs_L.
 Countries: top 3 countries with counts for L&R, and for L.
 Months: list "YYYY-MM:count" for L&R carriers, and for L&A (ancestral).
 If n_R = 0, lab/country columns for R are "-".

Items:
{ITEMS}
# e.g.
# 1 | PJ.2 S:K440N | L="ORF1a:1228G & ORF1b:1230I & S:439K" | R="22882T" | A="22882G"
# 1b| parent without child-defining mut | L="... & !N:243C" | R=... | A=...
# For a cross-lineage recurrence item, add: extra URL param --data-urlencode "dateFrom=2025-06-01" on every call,
# and put a fields=nextcladePangoLineage breakdown of L&R (top 15) in the note column.

Write output with a bash heredoc or python to exactly:
{OUTFILE}
Columns (tab-separated, header row): item	n_L	n_R	n_A	frac_R	top_lab_R(share_of_R)	same_lab_share_of_L	n_labs_R	n_labs_L	top_countries_R	top_countries_L	months_R	months_A	note
In "note" put anything odd (errors, zero counts) or "unsure". Final reply: the TSV content, nothing else.
