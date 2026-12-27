import csv
from typing import Dict, Set, Tuple
import typer


def main(
    ref: str = "references/MN908947/reference.fasta",
    matrix: str = "pre-processed/pango_matrix.npz",
    alias: str = "",
    overwrites: str = "",
    out: str = "synthetic.fasta",
    fallback_report: str = "",
):
    import numpy as np
    from pango_aliasor.aliasor import Aliasor
    from Bio import SeqIO

    npzfile = np.load(matrix)

    reference = str(SeqIO.read(ref, "fasta").seq)

    overwrite_dict: Dict[str, Set[Tuple[int, str]]] = {}

    def char_to_int(char):
        if char == "A":
            return 0
        elif char == "C":
            return 1
        elif char == "G":
            return 2
        elif char == "T":
            return 3
        elif char == "-":
            return 4

    def int_to_char(integer):
        if integer == 0:
            return "A"
        elif integer == 1:
            return "C"
        elif integer == 2:
            return "G"
        elif integer == 3:
            return "T"
        return "-"

    ref_vec = np.zeros(len(reference), dtype=np.int8)
    for i, c in enumerate(reference):
        ref_vec[i] = char_to_int(c)

    def mutations(seqr):
        """
        Given a lineage, return a dict of mutations
        (pos, char) -> freq, non-N count
        """
        muts = {}
        seqx = np.argmax(seqr, axis=1)
        mut_pos = np.nonzero(seqx - ref_vec)[0]
        for i in mut_pos:
            if seqr[i, seqx[i]] > 0:
                muts[(i + 1, int_to_char(seqx[i]))] = (
                    seqr[i, seqx[i]] / seqr[i].sum(),
                    seqr[i].sum(),
                )
        return muts

    if alias != "":
        aliasor = Aliasor(alias)
    else:
        aliasor = Aliasor()

    def parent(lineage):
        """
        Returns parent lineage
        """
        uncompressed = aliasor.uncompress(lineage)
        lineage_split = uncompressed.split(".")
        if len(lineage_split) == 1:
            return None
        else:
            try:
                compressed = aliasor.compress(".".join(lineage_split[:-1]))
            except:
                print(
                    f"uncompressed: {uncompressed}, lineage_split: {lineage_split}, lineage_split[:-1]: {lineage_split[:-1]}"
                )
                raise
            return compressed

    def resolve_calls(lineage, parent_lineage, inherited):
        try:
            counts = npzfile[lineage].reshape(-1, 6)[:, :5]
        except KeyError:
            return inherited

        calls = dict(inherited)
        for (pos, char), (freq, total) in mutations(counts).items():
            if freq > 0.9 or (freq >= 0.7 and total < 11):
                calls[pos] = char

        for pos, base in inherited:
            row = counts[pos - 1]
            total = row.sum()
            # Position 44 has artefactual flipping.
            depth, limit = (15, 0.1) if pos == 44 else (3, 0.2)
            if total <= depth or row[char_to_int(base)] / total >= limit:
                calls[pos] = base
                continue
            if calls[pos] != base:
                continue

            ref = reference[pos - 1]
            support = row[char_to_int(ref)]
            if support == row.max():
                del calls[pos]
                continue

            # Apply the reversion confidence threshold to a third nucleotide.
            # New gaps still require the ordinary mutation threshold.
            winner = int(row.argmax())
            if winner != 4 and row[winner] / total > 1 - limit:
                calls[pos] = int_to_char(winner)
            if fallback_report:
                override = dict(overwrite_dict.get(lineage, set())).get(pos)
                fallbacks[lineage, pos, base] = (
                    parent_lineage, ref, *row, support, total,
                    override or "", override or calls[pos],
                )
        return set(calls.items())

    muts: dict[str, set] = {}
    fallbacks = {}

    def defining_mutations(lineage):
        """
        Returns list of mutations compared to parent lineage
        Method:
        1. Lookup parent lineage mutations
        2. Check for new mutations
        3. Double check reversions
        """
        parent_lineage = parent(lineage)
        if parent_lineage is None:
            lineage_muts = set()
        else:
            if parent_lineage not in muts:
                defining_mutations(parent_lineage)
            lineage_muts = set(muts[parent_lineage])

        lineage_muts = resolve_calls(lineage, parent_lineage, lineage_muts)

        for pos, char in overwrite_dict.get(lineage, set()):
            # Remove any mutations at overwrite position
            new_lineage_muts = set([mut for mut in lineage_muts if mut[0] != pos])
            if char != reference[pos - 1]:
                new_lineage_muts.add((pos, char))

            # Printing to help understand overwrites
            if new_lineage_muts - lineage_muts:
                print(
                    f"Overwrote {lineage} with {pos}{char}, added: {new_lineage_muts - lineage_muts}"
                )
            if lineage_muts - new_lineage_muts:
                print(
                    f"Overwrote {lineage} with {pos}{char}, removed: {lineage_muts - new_lineage_muts}"
                )
            lineage_muts = new_lineage_muts

        muts[lineage] = lineage_muts
        return lineage_muts

    def clean_synthetic(lineage):
        """
        Given a lineage, return a synthetic sequence
        """
        template = list(reference)
        for pos, char in defining_mutations(lineage):
            template[pos - 1] = char
        return "".join(template)

    def parse_positions(pos_str):
        pos_str = str(pos_str)
        if "-" in pos_str:
            parts = pos_str.split("-", 1)
            if parts[0].isdigit() and parts[1].isdigit():
                return range(int(parts[0]), int(parts[1]) + 1)
        return [int(pos_str)]

    if overwrites != "":
        import pandas as pd

        overwrite_file = pd.read_csv(overwrites, sep="\t", dtype={"pos": str})

        wildcard_rows = []
        exact_rows = []
        for i, row in overwrite_file.iterrows():
            lineage = row["lineage"]
            if isinstance(lineage, str) and lineage.endswith("*"):
                wildcard_rows.append(row)
            elif isinstance(lineage, str) and lineage.strip():
                exact_rows.append(row)

        # Sort wildcards by depth (number of dots in uncompressed form)
        # General lineages first, more specific last — so specific overwrites general
        wildcard_rows.sort(
            key=lambda row: aliasor.uncompress(row["lineage"].rstrip("*")).count(".")
        )

        # Apply wildcards in topological order
        for row in wildcard_rows:
            base_lineage = row["lineage"].rstrip("*")
            base_uncompressed = aliasor.uncompress(base_lineage)
            positions = parse_positions(row["pos"])
            char = row["char"]
            for lin in npzfile.files:
                try:
                    lin_uncompressed = aliasor.uncompress(lin)
                except Exception:
                    continue
                if lin_uncompressed == base_uncompressed or lin_uncompressed.startswith(base_uncompressed + "."):
                    if lin not in overwrite_dict:
                        overwrite_dict[lin] = set()
                    for pos in positions:
                        overwrite_dict[lin] = set(
                            mut for mut in overwrite_dict[lin] if mut[0] != pos
                        )
                        overwrite_dict[lin].add((pos, char))

        # Apply exact entries last (highest priority)
        for row in exact_rows:
            lineage = row["lineage"]
            positions = parse_positions(row["pos"])
            char = row["char"]
            if lineage not in overwrite_dict:
                overwrite_dict[lineage] = set()
            for pos in positions:
                overwrite_dict[lineage] = set(
                    mut for mut in overwrite_dict[lineage] if mut[0] != pos
                )
                overwrite_dict[lineage].add((pos, char))

    with open(out, "w") as f:
        muts = {}
        for lineage in npzfile.files:
            f.write(f">{lineage}\n")
            f.write(clean_synthetic(lineage))
            f.write("\n")

    if fallback_report:
        with open(fallback_report, "w", newline="") as report:
            writer = csv.writer(report, delimiter="\t", lineterminator="\n")
            writer.writerow([
                "lineage", "pos", "inherited", "parent", "reference",
                "A", "C", "G", "T", "deletion", "ref_count", "called",
                "override", "final",
            ])
            for key, values in sorted(fallbacks.items()):
                writer.writerow((*key, *values))


if __name__ == "__main__":
    typer.run(main)
