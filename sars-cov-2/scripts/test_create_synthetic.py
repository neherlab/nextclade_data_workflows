import tempfile
import unittest
from pathlib import Path

import numpy as np
from Bio import SeqIO

from create_synthetic import main


class ConsensusTest(unittest.TestCase):
    def test_inherited_calls(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref = root / "reference.fa"
            ref.write_text(">ref\n" + "A" * 44 + "\n")
            alias = root / "aliases.json"
            alias.write_text('{"B": ""}')
            parent = np.zeros((44, 6), dtype=int)
            parent[:, 3] = 20
            child = np.zeros_like(parent)
            # Columns are A, C, G, T, deletion and unknown.
            cases = [
                ([0, 90, 0, 10, 0, 0], "C"),  # Third allele at exactly 90%.
                ([2, 12, 0, 0, 0, 0], "C"),
                ([19, 0, 0, 1, 0, 0], "A"),  # Supported reversion.
                ([0, 3, 0, 0, 0, 5], "T"),  # Insufficient depth.
                ([0, 8, 0, 2, 0, 0], "T"),  # Parent at exactly 20%.
                ([0, 9, 0, 1, 0, 0], "C"),
                ([0, 0, 0, 3, 24, 0], "T"),  # Below gap threshold.
                ([0, 0, 0, 1, 24, 0], "-"),
                ([0, 10, 10, 0, 0, 0], "T"),
                ([0, 0, 0, 0, 0, 9], "T"),
                ([0, 90, 0, 10, 0, 0], "G"),  # Manual override.
                ([0, 90, 0, 10, 0, 0], "A"),  # No inherited mutation.
            ]
            parent[11] = [20, 0, 0, 0, 0, 0]
            child[:len(cases)] = [row for row, _ in cases]
            child[43, 1] = 15
            matrix = root / "counts.npz"
            np.savez(matrix, **{"B.1": child, "B": parent})
            overrides = root / "overrides.tsv"
            overrides.write_text("lineage\tpos\tchar\nB.1\t11\tG\n")
            out = root / "result.fa"
            for report in ("", str(root / "audit.tsv")):
                main(str(ref), str(matrix), str(alias), str(overrides), str(out), report)
                with out.open() as handle:
                    seq = SeqIO.to_dict(SeqIO.parse(handle, "fasta"))["B.1"].seq
                self.assertEqual(str(seq), "".join(x for _, x in cases).ljust(44, "T"))


if __name__ == "__main__":
    unittest.main()
