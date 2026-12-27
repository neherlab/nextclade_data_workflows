# Usage: aws s3 cp s3://nextstrain-ncov-private/nextclade.tsv.zst - | zstdcat | micromamba run -n py12 python -I site_coverage.py --spec 26A=XFG.1.1:21850T,22896C,22916C --spec 26D=RF.5:22021T,22995C > out.tsv
"""Per clade and site: fraction mutated among all sequences (what generate_virus_properties.py uses),
fraction N/missing/outside alignment, deleted, other base, and fraction mutated among covered sequences.

Reads a Nextclade TSV (needs Nextclade_pango, alignmentStart, alignmentEnd, substitutions, deletions,
missing, nonACGTNs) on stdin. Clade membership = lineage or sublineage of the given lineage (unaliased),
the same rule as the overrides in generate_virus_properties.py. --qc-good restricts to qc.overallStatus=good.
"""
import argparse
import sys
from collections import Counter, defaultdict

from pango_aliasor.aliasor import Aliasor

p = argparse.ArgumentParser()
p.add_argument("--spec", action="append", required=True, help="CLADE=LINEAGE:123A,456T")
p.add_argument("--alias", default=None)
p.add_argument("--qc-good", action="store_true")
a = p.parse_args()

aliasor = Aliasor(a.alias) if a.alias else Aliasor()
specs = []
for s in a.spec:
    clade, rest = s.split("=")
    lin, muts = rest.split(":")
    specs.append((clade, aliasor.uncompress(lin), [(int(m[:-1]), m[-1]) for m in muts.split(",")]))

memo = {}


def clade_of(pango):
    if pango not in memo:
        try:
            u = aliasor.uncompress(pango)
        except Exception:
            u = ""
        memo[pango] = [c for c, root, _ in specs if u == root or u.startswith(root + ".")]
    return memo[pango]


def in_ranges(pos, field):
    if not field:
        return False
    for r in field.split(","):
        r = r.split(":")[-1] if ":" in r else r  # nonACGTNs entries look like "R:123-123"
        lo, _, hi = r.partition("-")
        if not lo.isdigit():
            continue
        if int(lo) <= pos <= int(hi or lo):
            return True
    return False


header = sys.stdin.readline().rstrip("\n").split("\t")
ix = {k: header.index(k) for k in ["Nextclade_pango", "alignmentStart", "alignmentEnd", "substitutions",
                                   "deletions", "missing", "nonACGTNs", "qc.overallStatus"]}
counts = defaultdict(Counter)
n = Counter()
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    if len(f) <= max(ix.values()):
        continue
    cl = clade_of(f[ix["Nextclade_pango"]])
    if not cl:
        continue
    if a.qc_good and f[ix["qc.overallStatus"]] != "good":
        continue
    try:
        start, end = int(f[ix["alignmentStart"]]), int(f[ix["alignmentEnd"]])
    except ValueError:
        continue
    subs = {}
    for m in f[ix["substitutions"]].split(","):
        if m:
            subs[int(m[1:-1])] = m[-1]
    for c, _, muts in specs:
        if c not in cl:
            continue
        n[c] += 1
        for pos, alt in muts:
            if pos in subs:
                k = "mut" if subs[pos] == alt else "other"
            elif pos < start or pos > end or in_ranges(pos, f[ix["missing"]]):
                k = "missing"
            elif in_ranges(pos, f[ix["nonACGTNs"]]):
                k = "ambig"
            elif in_ranges(pos, f[ix["deletions"]]):
                k = "del"
            else:
                k = "ref"
            counts[(c, pos, alt)][k] += 1

print("clade\tmut\tn\tmut_frac_all\tmissing_frac\tambig_frac\tdel_frac\tother_frac\tref_frac\tmut_frac_covered")
for c, _, muts in specs:
    for pos, alt in muts:
        k = counts[(c, pos, alt)]
        tot = n[c] or 1
        cov = k["mut"] + k["ref"] + k["other"]
        print(f"{c}\t{pos}{alt}\t{n[c]}\t{k['mut']/tot:.3f}\t{k['missing']/tot:.3f}\t{k['ambig']/tot:.3f}\t"
              f"{k['del']/tot:.3f}\t{k['other']/tot:.3f}\t{k['ref']/tot:.3f}\t{(k['mut']/cov if cov else 0):.3f}")
