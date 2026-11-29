import csv
import subprocess
import sys
import tempfile
import unittest
from contextlib import chdir
from pathlib import Path

from select_examples import SPLITS, SolveContext, Unit, solve_selection
from utils import write_fasta, write_instances

BIN = Path(__file__).resolve().parents[1] / "bin"


class SelectionTests(unittest.TestCase):
    def test_example_count_precedes_diversity(self):
        parents = {"p": "shared", "v": "val", "w": "partner"}
        units = []
        for i in range(11):
            a, b = f"a{i}", f"b{i}"
            pairs = [(f"{a}_{j}", b) for j in range(5)]
            parents.update({instance: a for instance, _ in pairs})
            parents[b] = b
            pairs.append(("p", b))
            units.append(Unit("train", "pos", {}, a, b, pairs, len(pairs)))
        units.append(Unit("val", "pos", {}, "v", "w", [("p", "w"), ("v", "w")], 2))

        self.assertTrue(solve_selection(units, parents, {"shared"}, 5, 30, SolveContext(solver="SCIP")))
        self.assertEqual([len(u.picked) for u in units], [5] * 11 + [2])
        self.assertFalse(any("p" in pair for u in units[:-1] for pair in u.picked))

    def test_fixed_rows_and_parent_claims(self):
        with tempfile.TemporaryDirectory() as work, chdir(work):
            parents = {"a1": "P", "a2": "A", "b1": "B", "b2": "B", "c1": "C", "c2": "P", "d1": "D"}
            write_instances(
                [dict(instance_id=i, family=i[0].upper(), protein_id=p) for i, p in parents.items()], "instances.tsv"
            )
            write_fasta(dict.fromkeys(parents, "AAAA"), parents, "seq.fa")
            header = "protein1,protein2,family1,family2,score,label\n"
            rows = ["a1,b1,A,B,7,1\nb2,a2,B,A,11,1\n", "c1,d1,C,D,3,1\n", ""]
            select = [sys.executable, BIN / "select_examples.py", "--instances", "instances.tsv", "--id", "fixed"]
            for split, data in zip(SPLITS, rows):
                Path("labelled.csv").write_text(header + data)
                subprocess.run(
                    [
                        sys.executable,
                        BIN / "extract_positives.py",
                        "labelled.csv",
                        "seq.fa",
                        f"{split}.csv",
                        f"{split}.fa",
                        "--instances",
                        "instances.tsv",
                        "--fixed-out",
                        f"{split}_fixed.csv",
                    ],
                    check=True,
                )
                select.extend([f"--{split}_ppis", f"{split}.csv", f"--{split}_fasta", f"{split}.fa"])
            Path("candidates.csv").write_text("protein1,protein2\nC,C\n")
            select.extend(
                ["--candidate-network", "candidates.csv", "--fixed-examples", *(f"{s}_fixed.csv" for s in SPLITS)]
            )
            subprocess.run(select, check=True)
            for split, data in zip(SPLITS, rows):
                expected = [line.rsplit(",", 1)[0] for line in (header + data).splitlines()]
                self.assertEqual(Path(f"{split}_examples.csv").read_text().splitlines(), expected)
            self.assertIn("P", Path("train_universe.txt").read_text().splitlines())
            self.assertNotIn("P", Path("val_universe.txt").read_text().splitlines())
            with open("val_candidate_examples.csv") as fh:
                self.assertEqual([(r["protein1"], r["protein2"]) for r in csv.DictReader(fh)], [("c1", "c1")])

            Path("family_labels.csv").write_text("protein1,protein2,label,score\nA,B,1,7\n")
            expand = (
                "--labelled family_labels.csv --examples train_examples.csv --candidate-examples train_candidate_examples.csv "
                "--universe train_universe.txt --reserve train_reserve.txt --instances instances.tsv "
                "--fasta train.fa --output labelled_instances.csv --split-name train --id fixed"
            )
            subprocess.run([sys.executable, BIN / "expand_negatives.py", *expand.split()], check=True)
            with open("labelled_instances.csv") as fh:
                self.assertEqual(list(csv.DictReader(fh)), list(csv.DictReader((header + rows[0]).splitlines())))


if __name__ == "__main__":
    unittest.main()
