# Usage: micromamba run -n py12 python new_clade_status.py [--repo SC2_DIR] [--ncov ~/code/ncov] [--ref origin/master] [--alias alias_key.json]
"""Compare Nextstrain clades in nextstrain/ncov (at --ref) with what this workflow knows about.

For every ncov clade from 23I on, report whether it is in each color_ordering.tsv section,
has an override line in generate_virus_properties.py, appears in defaults/labeled_muts.json,
and whether the ncov clade-defining nuc muts are labeled with it. Also checks the recombinant
allow-list and prints the override line to paste for clades that lack one.
Run `git -C <ncov> fetch origin` first.
"""
import argparse
import json
import re
import subprocess
from pathlib import Path

import yaml
from pango_aliasor.aliasor import Aliasor

p = argparse.ArgumentParser()
p.add_argument("--repo", default=".", help="sars-cov-2 dir of nextclade_data_workflows")
p.add_argument("--ncov", default=str(Path.home() / "code/ncov"))
p.add_argument("--ref", default="origin/master", help="ncov ref, e.g. origin/26F-PJ.2.1")
p.add_argument("--alias", default=None, help="alias_key.json (default: bundled with pango_aliasor)")
p.add_argument("--min-clade", default="23I")
p.add_argument("--reference", default="references/MN908947/reference.fasta", help="relative to --repo")
a = p.parse_args()

repo = Path(a.repo)


def ncov_file(path):
    return subprocess.run(["git", "-C", a.ncov, "show", f"{a.ref}:{path}"],
                          check=True, capture_output=True, text=True).stdout


display = yaml.safe_load(ncov_file("defaults/clade_display_names.yml"))
defining = {}
for line in ncov_file("defaults/clades.tsv").splitlines():
    f = line.split("\t")
    if len(f) == 4 and f[1] == "nuc":
        defining.setdefault(f[0], []).append(f"{f[2]}{f[3]}")

sections = {}
for line in (repo / "defaults/color_ordering.tsv").read_text().splitlines():
    f = line.split("\t")
    if len(f) == 2:
        sections.setdefault(f[0], set()).add(f[1])

gvp = (repo / "scripts/generate_virus_properties.py").read_text()
overrides = set(re.findall(r'^df\.loc\[.*"Nextstrain_clade"\]\s*=\s*"(\w+)"', gvp, re.M))
labeled = json.loads((repo / "defaults/labeled_muts.json").read_text())["nucMutLabelMap"]
clades_in_labeled = {c for v in labeled.values() for c in v}
orc = (repo / "scripts/overwrite_recombinant_clades.py").read_text()
allow = re.search(r"startswith_in_list\(unaliased, \[(.*?)\]\)", orc).group(1)
allow = [x.strip().strip('"') for x in allow.split(",")]

ref = "".join(l.strip() for l in (repo / a.reference).read_text().splitlines() if not l.startswith(">"))
aliasor = Aliasor(a.alias) if a.alias else Aliasor()
ncovbranch = re.search(r'^ncovbranch:\s*"([^"]+)"', (repo / "profiles/clades/builds.yaml").read_text(), re.M)
print(f"ncov ref: {a.ref}   builds.yaml ncovbranch: {ncovbranch.group(1) if ncovbranch else '?'}\n")

hdr = ["clade", "lineage", "membership", "clade", "legacy", "nextstrain", "override", "in_labeled", "defining_labeled", "recomb_ok"]
print("\t".join(hdr))
todo = []
for clade, name in display.items():
    if not re.fullmatch(r"\d\d[A-Z]", str(clade)) or str(clade) < a.min_clade:
        continue
    m = re.search(r"\((.+)\)", name)
    lineage = m.group(1) if m else ""
    unal = aliasor.uncompress(lineage) if lineage else ""
    row = [clade, lineage]
    for sec, val in [("clade_membership", clade), ("clade", clade),
                     ("clade_legacy", f"{clade} (Omicron)"), ("clade_nextstrain", clade)]:
        row.append("ok" if val in sections.get(sec, set()) else "MISSING")
    row.append("ok" if clade in overrides else "-")
    row.append("ok" if clade in clades_in_labeled else "MISSING")
    # defining genotypes equal to the reference base are reversions: they never appear as
    # substitutions, so labeled_muts cannot carry them. Count them separately.
    d = [x for x in defining.get(clade, []) if ref[int(x[:-1]) - 1] != x[-1]]
    nrev = len(defining.get(clade, [])) - len(d)
    hit = [x for x in d if clade in labeled.get(x, [])]
    row.append(f"{len(hit)}/{len(d)}" + (f" (+{nrev} ref-allele)" if nrev else ""))
    if unal.startswith("X"):
        row.append("ok" if any(unal.startswith(x) for x in allow) else "ADD " + unal.split(".")[0])
    else:
        row.append("n/a")
    print("\t".join(row))
    if clade not in overrides and clade not in clades_in_labeled and unal:
        todo.append(f'df.loc[is_lineage_or_sublineage(df["unaliased"], "{unal}"), "Nextstrain_clade"] = "{clade}"  # {lineage}')

if todo:
    print("\nOverride lines for generate_virus_properties.py:")
    print("\n".join(todo))
