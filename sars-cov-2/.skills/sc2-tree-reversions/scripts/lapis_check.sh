#!/usr/bin/env zsh
# Usage: lapis_check.sh '<lineage advancedQuery L>' '<reverted state R>' '<ancestral state A>' [extra curl --data-urlencode args, e.g. dateFrom=2025-06-01]
# Example: lapis_check.sh 'ORF1a:1228G & ORF1b:1230I & S:439K' '22882T' '22882G'
# Prints n_L, n_R, n_A, frac_R, then submittingLab / country / month breakdowns for L&R and for L.
# Uses the open (GenBank-only) LAPIS. Its pangoLineage fields are stale for recent lineages, so define
# L by note-listed defining mutations, not by lineage name.
B='https://lapis.cov-spectrum.org/open/v2/sample'
L=$1 R=$2 A=$3
shift 3
extra=()
for e in "$@"; do extra+=(--data-urlencode "$e"); done

cnt() { curl -s -G "$B/aggregated" --data-urlencode "advancedQuery=$1" "${extra[@]}" | jq '.data[0].count // .detail'; }
brk() { curl -s -G "$B/aggregated" --data-urlencode "advancedQuery=$1" --data-urlencode "fields=$2" "${extra[@]}" \
  | jq -r --arg f "$2" '.data | sort_by(-.count) | .[:8][] | "\(.count)\t\([($f|split(","))[] as $k | .[$k]|tostring]|join("-"))"'; }

nL=$(cnt "$L"); nR=$(cnt "$L & $R"); nA=$(cnt "$L & $A")
echo "n_L=$nL n_R=$nR n_A=$nA frac_R=$(( nR + nA > 0 ? 1.0 * nR / (nR + nA) : -1 ))"
for f in submittingLab country dateYear,dateMonth; do
  echo "## $f  carriers (L & R)"; brk "$L & $R" "$f"
  echo "## $f  whole lineage (L)"; brk "$L" "$f"
done
