# Usage: python check_notes.py --data DIR --ref references/MN908947/reference.fasta --out OUTDIR
#   DIR holds BA.2.86.json, wuhan.json, lineage_notes.txt, alias_key.json. Writes parsed_notes.tsv,
#   unparsed_notes.tsv, results.tsv, descendant_gaps.tsv to OUTDIR.
"""Check that the mutations listed in Pango lineage notes are present in the tip genotypes of the
Nextclade SC2 reference trees (BA.2.86.json primary, wuhan.json for non-BA.2 lineages)."""
import argparse
import csv
import json
import re
from collections import Counter

TREE_GENES = {"E", "M", "N", "ORF1a", "ORF1b", "ORF3a", "ORF6", "ORF7a", "ORF7b", "ORF8", "ORF9b", "S"}
GENE_CANON = {g.upper(): g for g in TREE_GENES}
GENE_CANON.update({"ORF1AB": "ORF1ab", "ORF10": "ORF10", "ORF8A": "ORF8", "SPIKE": "S"})
# ORF1ab aa start of each nsp (1-based), for notes written in nsp coordinates
NSP_START = {1: 1, 2: 181, 3: 819, 4: 2764, 5: 3264, 6: 3570, 7: 3860, 8: 3943, 9: 4141, 10: 4254,
             12: 4393, 13: 5325, 14: 5926, 15: 6453, 16: 6799}
MASKED = set(range(1, 101)) | set(range(29804, 29904))  # augur mask --mask-from-beginning/end 100

# ------------------------------------------------------------------ notes parsing
AA_RE = re.compile(
    r"\b(?P<gene>[A-Za-z][A-Za-z0-9]*):(?P<body>(?:del|Δ)?[A-Z*]?\d+(?:-\d+)?(?:[A-Z*]|-|del|\b))")
NUC_RE = re.compile(r"(?<![:\w])(?P<from>[ACGT])(?P<pos>\d{2,5})(?P<to>[ACGT-])(?![\w])")
BARE_AA_RE = re.compile(r"(?<![:\w])(?P<from>[A-Z*])(?P<pos>\d{1,4})(?P<to>[A-Z*-])(?![\w.])")
NEG_RE = re.compile(r"\b(without|lacking|lacks|lack of|absence of|minus|not have|no )\b", re.I)
REV_RE = re.compile(r"\brev(ersion|erted|ersal)?\b", re.I)


def norm_gene(g):
    gu = g.upper()
    if gu in GENE_CANON:
        return GENE_CANON[gu]
    m = re.fullmatch(r"NSP(\d+)", gu)
    return f"nsp{m.group(1)}" if m else None


def needs_mapping(gene, pos):
    return gene in ("ORF1ab", "ORF10") or gene.startswith("nsp") or (gene == "ORF1a" and pos > 4401)


def to_tree_coord(gene, pos):
    """Map note gene/pos to tree gene/pos. ORF1ab, nsp and ORF1a>4401 -> ORF1a/ORF1b. ORF10 -> None."""
    if gene.startswith("nsp"):
        n = int(gene[3:])
        if n not in NSP_START:
            return None, None
        gene, pos = "ORF1ab", NSP_START[n] + pos - 1
    if gene == "ORF1ab" or (gene == "ORF1a" and pos > 4401):
        return ("ORF1a", pos) if pos <= 4401 else ("ORF1b", pos - 4401)
    if gene == "ORF10":
        return None, None
    return gene, pos


def parse_body(gene, body):
    """aa body -> [(gene,pos,from,to)]: F456L, S31-, S31del, 31del, del144, 478T, del82-86, 185-189del."""
    m = re.fullmatch(r"(?:del|Δ)(\d+)(?:-(\d+))?", body)
    if m:
        a, b = int(m.group(1)), int(m.group(2) or m.group(1))
        return [(gene, p, None, "-") for p in range(a, b + 1)]
    m = re.fullmatch(r"([A-Z*])?(\d+)(?:-(\d+))?(del|-)", body)
    if m:
        a, b = int(m.group(2)), int(m.group(3) or m.group(2))
        return [(gene, p, m.group(1) if a == b else None, "-") for p in range(a, b + 1)]
    m = re.fullmatch(r"([A-Z*])?(\d+)([A-Z*])", body)
    if m:
        return [(gene, int(m.group(2)), m.group(1), m.group(3))]
    return []


def parse_note(desc):
    """Return list of dicts kind/gene/pos/frm/to/neg/rev/raw. Scope of 'without'/'reversion' = comma clause."""
    text = re.sub(r"Alias of [A-Z]+[\d.]*", "", desc)
    text = re.sub(r"https?://\S+", "", text)
    text = re.sub(r"(lineage-proposals|pango-designation)?#\d+", "", text)
    muts = []
    for clause in re.split(r"[,;]", text):
        neg, rev = bool(NEG_RE.search(clause)), bool(REV_RE.search(clause))
        spans, last_gene = [], None
        for m in AA_RE.finditer(clause):
            g = norm_gene(m.group("gene"))
            if g is None:
                continue
            last_gene = g
            spans.append(m.span())
            for gene, pos, frm, to in parse_body(g, m.group("body")):
                muts.append(dict(kind="aa", gene=gene, pos=pos, frm=frm, to=to, neg=neg, rev=rev, raw=m.group(0)))
        for m in NUC_RE.finditer(clause):
            if any(s <= m.start() < e for s, e in spans) or int(m.group("pos")) > 29903:
                continue
            spans.append(m.span())
            muts.append(dict(kind="nuc", gene="nuc", pos=int(m.group("pos")), frm=m.group("from"),
                             to=m.group("to"), neg=neg, rev=rev, raw=m.group(0)))
        if last_gene:  # "S:K444T and G446S": carry gene to bare aa tokens in the same clause
            for m in BARE_AA_RE.finditer(clause):
                if any(s <= m.start() < e for s, e in spans):
                    continue
                muts.append(dict(kind="aa", gene=last_gene, pos=int(m.group("pos")), frm=m.group("from"),
                                 to=m.group("to"), neg=neg, rev=rev, raw=m.group(0) + "(gene carried)"))
    return muts


def read_notes(path):
    notes, withdrawn = {}, set()
    with open(path) as f:
        next(f)
        for line in f:
            lin, _, desc = line.rstrip("\n").partition("\t")
            lin = lin.strip()
            if not lin:
                continue
            if lin.startswith("*"):
                withdrawn.add(lin[1:])
            else:
                notes[lin] = desc
    return notes, withdrawn


# ------------------------------------------------------------------ trees
class Tree:
    """Tip genotypes as diffs vs Wuhan-Hu-1, built from root_sequence + root-branch muts + path muts."""

    def __init__(self, path, ref, ref_aa):
        d = json.load(open(path))
        self.ref, self.ref_aa = ref, ref_aa
        self.ann = d["meta"]["genome_annotations"]
        self.tips, self.geno, self.parent, self.nodes, self.branch_muts, self.pango = set(), {}, {}, {}, {}, {}
        rs = d["root_sequence"]  # BA.2.86.json: NOT BA.2 - the root branch itself carries mutations
        base = {}
        for g in list(TREE_GENES) + ["nuc"]:
            refseq = ref if g == "nuc" else ref_aa[g]
            base.update({(g, i + 1): a for i, (a, b) in enumerate(zip(rs[g], refseq)) if a != b})
        stack = [(d["tree"], base, None)]
        while stack:
            node, state, par = stack.pop()
            nm = node["name"]
            self.nodes[nm], self.parent[nm] = node, par
            st, bm = dict(state), set()
            for g, ml in node.get("branch_attrs", {}).get("mutations", {}).items():
                for mm in ml:
                    pos, to = int(mm[1:-1]), mm[-1]
                    if to == self.refstate(g, pos):
                        st.pop((g, pos), None)
                    else:
                        st[(g, pos)] = to
                    bm.add((g, pos, to))
            self.branch_muts[nm] = bm
            self.pango[nm] = node.get("node_attrs", {}).get("Nextclade_pango", {}).get("value")
            if "children" in node:
                stack.extend((c, st, nm) for c in node["children"])
            else:
                self.geno[nm] = st
                self.tips.add(nm)

    def refstate(self, gene, pos):
        if gene == "nuc":
            return self.ref[pos - 1]
        return self.ref_aa[gene][pos - 1] if pos <= len(self.ref_aa[gene]) else "?"

    def state(self, tip, gene, pos):
        return self.geno[tip].get((gene, pos), self.refstate(gene, pos))

    def path(self, nm):
        p = []
        while nm is not None:
            p.append(nm)
            nm = self.parent[nm]
        return p


class Ctx:
    def __init__(self, data, ref_path):
        from Bio import SeqIO
        from pango_aliasor.aliasor import Aliasor
        self.ref = str(SeqIO.read(ref_path, "fasta").seq)
        self.aliasor = Aliasor(f"{data}/alias_key.json")
        wuhan_rs = json.load(open(f"{data}/wuhan.json"))["root_sequence"]  # == Wuhan-Hu-1 + translations
        ref_aa = {g: wuhan_rs[g] for g in TREE_GENES}
        assert wuhan_rs["nuc"] == self.ref, "wuhan.json root_sequence is expected to equal the reference"
        self.trees = {"BA.2.86": Tree(f"{data}/BA.2.86.json", self.ref, ref_aa),
                      "wuhan": Tree(f"{data}/wuhan.json", self.ref, ref_aa)}
        self.notes, self.withdrawn = read_notes(f"{data}/lineage_notes.txt")
        self.parsed = {lin: parse_note(desc) for lin, desc in self.notes.items()}

    def unc(self, lin):
        try:
            return self.aliasor.uncompress(lin)
        except Exception:
            return lin

    def choose_tree(self, lin):
        """BA.2 descendants and all recombinants -> BA.2.86.json; everything else (incl. BA.3.2) -> wuhan.json."""
        b, w = lin in self.trees["BA.2.86"].tips, lin in self.trees["wuhan"].tips
        u = self.unc(lin)
        if b and (u == "B.1.1.529.2" or u.startswith("B.1.1.529.2.") or u.startswith("X") or not w):
            return "BA.2.86"
        return "wuhan" if w else None

    def nearest_tip_ancestor(self, t, lin):
        p = self.aliasor.parent(lin)
        while p and p not in t.tips:
            p = self.aliasor.parent(p)
        return p

    def check(self, t, tip, m):
        """-> (status, tip_state). status: present | missing | not_checkable | bad_pos."""
        gene, pos = m["gene"], m["pos"]
        if needs_mapping(gene, pos):
            gene, pos = to_tree_coord(gene, pos)
            if gene is None:
                return "not_checkable", None
        if gene != "nuc" and pos > len(t.ref_aa[gene]):
            return "bad_pos", None
        s = t.state(tip, gene, pos)
        ok = s == m["to"]
        if not ok and m["rev"]:  # reversion notation is ambiguous: written as the reversion or as the original
            ok = s in {m["frm"], m["to"]} and s == t.refstate(gene, pos)
        return ("present" if ok else "missing"), s

    def tree_coord(self, m):
        return to_tree_coord(m["gene"], m["pos"]) if needs_mapping(m["gene"], m["pos"]) else (m["gene"], m["pos"])


def is_masked(t, gene, pos):
    if gene == "nuc":
        return pos in MASKED
    if gene not in TREE_GENES:
        return False
    a = t.ann[gene]["start"] + (pos - 1) * 3
    return any(n in MASKED for n in range(a, a + 3))


def nearby_hits(t, lin, gene, pos, to, up=3):
    """Branches carrying the exact mutation within the subtree `up` nodes above the tip."""
    p = t.path(lin)
    stack, hits = [p[min(up, len(p) - 1)]], []
    while stack:
        nm = stack.pop()
        if (gene, pos, to) in t.branch_muts.get(nm, ()):
            hits.append(f"{nm}({t.pango.get(nm)})")
        stack.extend(c["name"] for c in t.nodes[nm].get("children", []))
    return ";".join(hits[:5])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--ref", default="references/MN908947/reference.fasta")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cx = Ctx(a.data, a.ref)

    with open(f"{a.out}/parsed_notes.tsv", "w") as fp, open(f"{a.out}/unparsed_notes.tsv", "w") as fu:
        fp.write("lineage\tkind\tgene\tpos\tfrom\tto\tnegated\treversion\traw\n")
        fu.write("lineage\tdescription\n")
        for lin, ms in cx.parsed.items():
            for m in ms:
                fp.write(f"{lin}\t{m['kind']}\t{m['gene']}\t{m['pos']}\t{m['frm']}\t{m['to']}\t{m['neg']}\t{m['rev']}\t{m['raw']}\n")
            if not ms:
                fu.write(f"{lin}\t{cx.notes[lin]}\n")

    results, gaps = [], []
    for lin, ms in cx.parsed.items():
        tk = cx.choose_tree(lin)
        if tk is None:
            results += [dict(lineage=lin, tree="none", **m, status="lineage_not_in_trees") for m in ms]
            continue
        t = cx.trees[tk]
        other = "wuhan" if tk == "BA.2.86" else "BA.2.86"
        for m in ms:
            st, s = cx.check(t, lin, m)
            if m["neg"]:
                st = {"present": "neg_violated", "missing": "neg_ok"}.get(st, st)
            gene, pos = cx.tree_coord(m)
            hits = nearby_hits(t, lin, gene, pos, m["to"]) if st == "missing" else ""
            alt = ""
            if lin in cx.trees[other].tips:
                alt = "%s:%s:%s" % (other, *cx.check(cx.trees[other], lin, m))
            results.append(dict(lineage=lin, tree=tk, **m, status=st, tip_state=s or "",
                                masked=gene is not None and is_masked(t, gene, pos), nearby_hits=hits, other_tree=alt))
        # every pango descendant tip in the same tree should carry the lineage's (non-neg, non-rev) mutations
        u = cx.unc(lin)
        descs = [x for x in t.tips if x != lin and cx.unc(x).startswith(u + ".")]
        for m in ms:
            if m["neg"] or m["rev"] or cx.check(t, lin, m)[0] != "present":
                continue
            lacking = [f"{d}={s}" for d in descs for st, s in [cx.check(t, d, m)] if st == "missing"]
            if lacking:
                gaps.append(dict(lineage=lin, tree=tk, gene=m["gene"], pos=m["pos"], to=m["to"], raw=m["raw"],
                                 n_desc=len(descs), n_lacking=len(lacking), lacking=",".join(lacking[:30])))

    keys = ["lineage", "tree", "kind", "gene", "pos", "frm", "to", "neg", "rev", "raw", "status", "tip_state",
            "masked", "nearby_hits", "other_tree"]
    with open(f"{a.out}/results.tsv", "w") as f:
        w = csv.DictWriter(f, keys, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(results)
    gkeys = ["lineage", "tree", "gene", "pos", "to", "raw", "n_desc", "n_lacking", "lacking"]
    with open(f"{a.out}/descendant_gaps.tsv", "w") as f:
        w = csv.DictWriter(f, gkeys, delimiter="\t")
        w.writeheader()
        w.writerows(gaps)
    print("non-withdrawn lineages:", len(cx.notes), "| without parsable muts:", sum(1 for v in cx.parsed.values() if not v))
    print(Counter((r["tree"], r["status"]) for r in results))
    print("descendant gaps:", len(gaps))


if __name__ == "__main__":
    main()
