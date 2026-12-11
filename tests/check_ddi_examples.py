import csv
import random
import subprocess
import sys
import tempfile
import unittest
from contextlib import chdir
from pathlib import Path

from select_examples import (
    SPLITS,
    SolveContext,
    Unit,
    component_partition,
    greedy_component,
    partition_reserve,
    solve_selection,
)
from utils import diverse_pick, write_fasta, write_instances

BIN = Path(__file__).resolve().parents[1] / "bin"


class SelectionTests(unittest.TestCase):
    def test_selection_helpers(self):
        def unit(split, a, b):
            return Unit(split, "pos", {}, a, b, [(a, b)], 1)

        parents = {"p1": "P", "p2": "P", "q1": "Q", "q2": "Q", "r": "R", "s": "S"}
        a, b, c = unit("train", "p1", "q1"), unit("val", "p2", "r"), unit("train", "q2", "s")
        self.assertEqual(component_partition([c, a, b], parents, {"P"}), [[a, b], [c]])

        x, y, z = ("p1", "q1"), ("p2", "q2"), ("r", "s")
        for seed in range(10):
            self.assertIn(set(diverse_pick([x, y, z], 2, parents, random.Random(seed))), ({x, z}, {y, z}))

        weights = {"train": 3, "val": 1, "test": 0}
        unused = {str(i) for i in range(100)}
        eligible = {p: set(weights) for p in unused} | {"0": {"val"}, "1": {"test"}, "2": set()}
        reserve = partition_reserve(unused, eligible, weights, 42, False)
        self.assertFalse(reserve["test"])
        self.assertGreater(len(reserve["train"]), len(reserve["val"]))
        self.assertTrue(reserve["val"] and reserve["train"].isdisjoint(reserve["val"]))
        self.assertIn("0", reserve["val"])
        self.assertEqual(reserve["train"] | reserve["val"], unused - {"1", "2"})
        self.assertEqual(partition_reserve(unused, eligible, weights, 42, True), dict.fromkeys(weights, unused))

        for method in ("greedy", "SCIP"):
            units = [unit("train", "p1", "q1"), unit("val", "p2", "r")]
            if method == "greedy":
                greedy_component(units, parents, {"P"}, 1, 42, "component")
            else:
                self.assertTrue(solve_selection(units, parents, {"P"}, 1, 30, SolveContext(solver=method)))
            self.assertEqual(sorted(len(u.picked) for u in units), [0, 1])
            claimed = [{parents[i] for pair in u.picked for i in pair} for u in units]
            self.assertTrue(claimed[0].isdisjoint(claimed[1]))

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
