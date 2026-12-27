---
name: sc2-new-clade
description: Add newly designated Nextstrain clades (e.g. 26C, 26D, ...) to the SARS-CoV-2 Nextclade reference-tree workflow — color ordering, labeled mutations / virus_properties overrides, recombinant allow-list, ncov branch for unmerged designations, CHANGELOG. Use when nextstrain/ncov designates a new clade, when asked "add the new clades", "update for clade 26X", or to check which ncov clades this workflow is missing.
---

# Add new Nextstrain clades to the SC2 workflow

Work in `nextclade_data_workflows/sars-cov-2`. Don't commit unless asked. Release steps
(changelog lineages, copying trees) are in the `sc2-dataset-release` skill.

## 1. Find the new clades

```sh
git -C ~/code/ncov fetch origin
git -C ~/code/ncov show origin/master:defaults/clade_display_names.yml | tail
gh pr list -R nextstrain/ncov --state all --limit 20 --search "Designate"
git -C ~/code/ncov branch -r | grep -i -E '26|designate'   # unmerged designation branches
```

ncov designates a clade in one commit touching `clades.tsv`, `clade_display_names.yml`,
`color_ordering.tsv`, `clade_hierarchy.tsv`, `clade_emergence_dates.tsv`. A branch can exist
without a PR; competing branches for the same letter happen (2026-09: `designate-26F` = SW.2.1
by Bedford vs `26F-PJ.2.1`). Ask the user which is canonical rather than guessing.

Status of every clade vs this repo (what's missing, override lines to paste):

```sh
micromamba run -n py12 python .skills/sc2-new-clade/scripts/new_clade_status.py --ref origin/master
micromamba run -n py12 python .skills/sc2-new-clade/scripts/new_clade_status.py --ref origin/<designation-branch>
```

## 2. Checklist

| # | File | Action | Precedent |
|---|---|---|---|
| 1 | `profiles/clades/builds.yaml` `ncovbranch` | Clades are curled from ncov at build time (`download_clades`, `download_clade_display_names` in `workflow/snakemake_rules/preprocess.smk`). Nothing to copy. If the designation is unmerged, set `ncovbranch` to the ncov branch; reset to `master` after merge. | 421c9c5 |
| 2 | `defaults/color_ordering.tsv` | Append the clade to all four sections: `clade_membership`, `clade`, `clade_legacy` (`26C (Omicron)`), `clade_nextstrain`. No hex codes; `scripts/assign-colors.py` assigns from `color_schemes.tsv` by position. | 2957876, cfd96b2, bf65630, df72b22 |
| 3 | `scripts/overwrite_recombinant_clades.py` | Only if the clade's unaliased name starts with an X-prefix not covered by the allow-list (`XBB, XDV.1, XEC, XFG, XFC, XFJ`); otherwise it collapses to `recombinant`. Sublineages of XFG / XDV.1 (NB.1.8.1, PQ.*, RK.*) need nothing. | 154f3f3, ef4576e, 461a5f7 |
| 4 | `scripts/generate_virus_properties.py` | Add an override per new clade (the metadata `clade_nextstrain` comes from the released dataset, so new clades are absent): `df.loc[is_lineage_or_sublineage(df["unaliased"], "<unaliased>"), "Nextstrain_clade"] = "26X"  # <lineage>`. Use the unaliased name (`Aliasor().uncompress`). Comment out overrides once the clade is in released metadata. | a4d86a5, cfd96b2, 4a0124d |
| 5 | `defaults/labeled_muts.json` + `virus_properties.json` | Regenerate (step 3 below). | a4d86a5, 4a0124d, 5916746, cfd96b2 |
| 6 | `defaults/CHANGELOG.md` `## Unreleased` | One bullet: "Include the N newly designated Nextstrain clades 26A (XFG.1.1), ... See <ncov PR links> for details." | 5916746, user WIP 2026-09 |
| 7 | `profiles/clades/*/auspice_config.json` | Nothing, now that ref_nodes match by node name only. Before that (≤2957876) each new clade was added to the `qry.clade` list of the JN.1 ref node in all three configs (d00263e, 0921394). Edit only to add a new reference node. | — |
| 8 | Constraint trees / `lineage_overwrite.tsv` | Not per se required, but clade commits often came with them (df72b22, ec10046, 154f3f3): make sure the clade's root lineage and its children are constrained so the clade is monophyletic. | df72b22, ec10046 |

Not touched for a new clade (checked in history): `profiles/clades/clades_who.tsv` (Greek letters
only, unchanged since 0c61e98), `defaults/description.md`, `profiles/clades/description.md`.

## 3. Regenerate labeled mutations

Needs the private ncov metadata in the cwd (`aws s3 cp s3://nextstrain-ncov-private/metadata.tsv.zst .`, 1.6 GB):

```sh
cp defaults/labeled_muts.json tmp/labeled_muts.before.json
aws s3 cp s3://nextstrain-ncov-private/metadata.tsv.zst tmp/metadata_$(date +%F).tsv.zst   # fresh; don't clobber the user's copy
METADATA=tmp/metadata_$(date +%F).tsv.zst micromamba run -n py12 python scripts/generate_virus_properties.py   # 15-70 min, ~10 GB RAM; writes both files
```

Use fresh metadata: a lineage designated after the last snapshot has no `Nextclade_pango` calls, so its clade gets
nothing (check: `zstdcat F | cut -f34 | grep -c '^PJ\.2\.1'`; column 34 = Nextclade_pango). ~200 calls is enough.

Check that the diff only adds the new clades (some lists reorder by count; that is fine), and that the
ncov clade-defining nuc mutations got labeled — `new_clade_status.py` column `defining_labeled`.
A clade with `0/N` means no sequences in the metadata carry the lineage call (lineage designated after
the metadata snapshot). `(+k ref-allele)` counts defining sites whose clade base equals Wuhan-Hu-1 (reversions,
e.g. 22995C = S:K478T in 26D/26E). These can never be labeled: labeled_muts is keyed by substitutions from the
reference. That is expected, not a coverage problem.

The fraction's denominator is all clade sequences; N/missing counts as not mutated. To check whether a low
fraction is dropout, get per-site states from the private Nextclade TSV (the metadata has no missing ranges):

```sh
aws s3 cp s3://nextstrain-ncov-private/nextclade.tsv.zst - | zstdcat | micromamba run -n py12 python -I \
  .skills/sc2-new-clade/scripts/site_coverage.py --spec 26D=RF.5:22021T,22995C,29774T > tmp/site_coverage.tsv   # ~10 min stream
```

Columns: mutated/all (what the generator uses), missing, ambig, del, other, ref, and mutated among covered sequences.

## 4. Validate (cheap, no full build)

```sh
micromamba run -n py12 python -c "import json,yaml;[json.load(open(f)) for f in ['defaults/labeled_muts.json','virus_properties.json']];yaml.safe_load(open('profiles/clades/builds.yaml'))"
micromamba run -n py12 python scripts/assign-colors.py --ordering defaults/color_ordering.tsv --color-schemes defaults/color_schemes.tsv --output tmp/colors.tsv && grep -P '^clade_nextstrain\t26' tmp/colors.tsv
B=<ncov ref>; git -C ~/code/ncov show $B:defaults/clades.tsv > tmp/c.tsv; git -C ~/code/ncov show $B:defaults/clade_display_names.yml > tmp/d.yml
micromamba run -n py12 python scripts/rename_clades.py --input-clade-files tmp/c.tsv --name-mapping tmp/d.yml --output-clades tmp/cd.tsv
```

After the build: clade present in `builds/*/clades_nextstrain.json`, `builds/*/colors.tsv`,
`auspice/*/auspice.json`, and not collapsed to `recombinant`.

## Traps

- `str.startswith("XFG.1.1")` also matches `XFG.1.10`; use `is_lineage_or_sublineage`.
- Override order matters only for nested clades: put the more specific clade after its parent.
- `python3` on the host lacks pandas/yaml; use `micromamba run -n py12 python`.
- 5'-end artefacts (C21T, C37T, C44T) can reach 20-30% in a small clade; `MUTS_TO_DROP` covers 21T and 44T only.
- In a Bash `until pgrep -f <pattern>` loop the pattern matches the loop's own shell; wait on the PID instead.
- Changing `ncovbranch` to a branch that later gets force-pushed or deleted breaks the download rules; reset to `master` once merged.
