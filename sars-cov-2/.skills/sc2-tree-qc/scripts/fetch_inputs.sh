#!/usr/bin/env bash
# Usage: fetch_inputs.sh <outdir> [since-date, default 4 months ago, YYYY-MM-DD] [pango-designation clone, default ~/code/pango-designation]
# Fetches the staging Nextclade SC2 trees plus latest pango lineage_notes.txt / alias_key.json,
# and writes recent_lineages.txt (non-withdrawn lineages added to lineage_notes since <since-date>).
set -euo pipefail
out=${1:?outdir}
since=${2:-$(date -v-4m +%Y-%m-%d 2>/dev/null || date -d '4 months ago' +%Y-%m-%d)}
pango=${3:-$HOME/code/pango-designation}
mkdir -p "$out"

base=https://nextstrain-staging.s3.amazonaws.com
curl -sf --compressed -o "$out/BA.2.86.json"  "$base/nextclade_sars-cov-2_BA.2.86.json"
curl -sf --compressed -o "$out/wuhan.json"    "$base/nextclade_sars-cov-2.json"
curl -sf --compressed -o "$out/proteins.json" "$base/nextclade_sars-cov-2_proteins.json"

git -C "$pango" fetch -q origin
git -C "$pango" show origin/master:lineage_notes.txt > "$out/lineage_notes.txt"
git -C "$pango" show origin/master:pango_designation/alias_key.json > "$out/alias_key.json"

old_rev=$(git -C "$pango" rev-list -1 --before="$since" origin/master)
git -C "$pango" show "${old_rev}:lineage_notes.txt" | cut -f1 | sort -u > "$out/.old"
cut -f1 "$out/lineage_notes.txt" | grep -v '^\*' | sort -u > "$out/.new"
comm -13 "$out/.old" "$out/.new" | grep -v -E "^(Lineage)?$" > "$out/recent_lineages.txt"
rm "$out/.old" "$out/.new"

for f in BA.2.86 wuhan proteins; do
  python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print(sys.argv[2], 'updated', d['meta'].get('updated'))" "$out/$f.json" "$f"
done
echo "recent lineages since $since: $(wc -l < "$out/recent_lineages.txt")"
