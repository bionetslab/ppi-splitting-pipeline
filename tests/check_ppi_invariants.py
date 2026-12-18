#!/usr/bin/env python3
"""Check the invariants a PPI-mode run must satisfy, over a published results tree.

    python tests/check_ppi_invariants.py --results results/results_test --leaky-ids Leakage_split

--results is a single dataset directory or the whole outdir (`_shared` is skipped).
Per dataset and negative set it checks that all four split files exist, train, val and the
two test sets share no protein, no split repeats a pair, no pair carries both labels, no
negative is a known positive, and every split has abs(#neg - ratio * #pos) <=
max(1, 0.05 * ratio * #pos), with ratio 1 for train, val and test_balanced and
--realistic-ratio for test_realistic. Across negative sets the positives must be identical.
With --no-self-pairs no row may have protein1 == protein2.
For --leaky-ids datasets (split_method=random) the node-disjointness check must fail, which
proves the check can fail. Prints JSON; exits 1 on any failure.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

SPLITS = ["train", "val", "test_balanced", "test_realistic"]


def read_split(path):
    with open(path, newline="") as f:
        return [(*sorted((r["protein1"], r["protein2"])), r["label"]) for r in csv.DictReader(f)]


def discover_negsets(directory):
    """Return {negset: {split: path}}; "" for a single-set run. test_realistic is shared and unsuffixed.

    Paths may not exist: a negative set is found by its train file, and a missing split is a failure.
    """
    out = {}
    for train in sorted(directory.glob("train*.csv")):
        suffix = train.stem[len("train") :]
        paths = {s: directory / f"{s}{suffix}.csv" for s in SPLITS[:3]}
        paths["test_realistic"] = directory / f"test_realistic{suffix}.csv"
        if not paths["test_realistic"].exists():
            paths["test_realistic"] = directory / "test_realistic.csv"
        out[suffix.lstrip("_")] = paths
    return out


def check_ratio(rows, split, ratio):
    pos = sum(r[2] == "1" for r in rows)
    neg = len(rows) - pos
    if not pos or abs(neg - ratio * pos) > max(1, 0.05 * ratio * pos):
        return [f"{split} has {neg} negatives for {pos} positives, expected ratio {ratio}"]
    return []


def check_set(rows, realistic_ratio, leaky, no_self_pairs=False):
    """Return (failures, leaked_pairs) for one negative set's {split: rows}."""
    fails = []
    nodes = {s: {p for r in rows[s] for p in r[:2]} for s in SPLITS}
    pairs = list(zip(SPLITS, SPLITS[1:])) + [
        ("train", "test_balanced"),
        ("train", "test_realistic"),
        ("val", "test_balanced"),
        ("val", "test_realistic"),
    ]
    shared = {
        (a, b): len(nodes[a] & nodes[b]) for a, b in pairs if a != b and {a, b} != {"test_balanced", "test_realistic"}
    }
    leaks = {f"{a}/{b}": n for (a, b), n in shared.items() if n}
    if leaky and not leaks:
        fails.append("leaky dataset shows no shared protein: the leak check cannot fail")
    if not leaky and leaks:
        fails.append(f"proteins shared across splits: {leaks}")
    positives = {(a, b) for s in SPLITS for a, b, label in rows[s] if label == "1"}
    for s in SPLITS:
        if len(rows[s]) != len(set(rows[s])):
            fails.append(f"{s}: repeated rows")
        collide = [r for r in rows[s] if r[2] == "0" and r[:2] in positives]
        if collide:
            fails.append(f"{s}: {len(collide)} negatives are known positives, e.g. {collide[0]}")
    both = {r[:2] for s in SPLITS for r in rows[s] if r[2] == "1"} & {
        r[:2] for s in SPLITS for r in rows[s] if r[2] == "0"
    }
    if both:
        fails.append(f"{len(both)} pairs carry both labels")
    if no_self_pairs:
        selfs = [(s, r) for s in SPLITS for r in rows[s] if r[0] == r[1]]
        if selfs:
            fails.append(f"{len(selfs)} self pairs, e.g. {selfs[0]}")
    for s in SPLITS:
        fails += check_ratio(rows[s], s, realistic_ratio if s == "test_realistic" else 1)
    return fails, leaks


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", required=True, type=Path)
    ap.add_argument("--leaky-ids", nargs="*", default=[])
    ap.add_argument("--realistic-ratio", type=int, default=10)
    ap.add_argument("--no-self-pairs", action="store_true", help="fail on any row with protein1 == protein2")
    ap.add_argument("--expect-datasets", nargs="*", default=[], help="dataset ids that must be present")
    args = ap.parse_args()

    root = args.results
    dirs = (
        [root]
        if (root / "train.csv").exists() or list(root.glob("train_*.csv"))
        else sorted(d for d in root.iterdir() if d.is_dir() and d.name != "_shared")
    )
    report, ok = {}, True
    for d in dirs:
        negsets = discover_negsets(d)
        if not negsets:
            continue
        positives = {}
        entry = {}
        for name, paths in negsets.items():
            missing = [p.name for p in paths.values() if not p.exists()]
            if missing:
                entry[name or "default"] = {"failures": [f"missing split files: {', '.join(missing)}"]}
                ok = False
                continue
            rows = {s: read_split(p) for s, p in paths.items()}
            fails, leaks = check_set(rows, args.realistic_ratio, d.name in args.leaky_ids, args.no_self_pairs)
            positives[name] = {s: {r[:2] for r in rows[s] if r[2] == "1"} for s in SPLITS}
            entry[name or "default"] = {"failures": fails, "shared_proteins": leaks}
            ok &= not fails
        if len({json.dumps({s: sorted(v) for s, v in p.items()}) for p in positives.values()}) > 1:
            entry["cross_negset"] = {"failures": ["positives differ between negative sets"]}
            ok = False
        report[d.name] = entry
    missing = [d for d in args.expect_datasets if d not in report]
    if missing:
        report["missing_datasets"], ok = missing, False
    if not report:
        report, ok = {"error": f"no dataset with train*.csv under {root}"}, False
    print(json.dumps({"ok": ok, "datasets": report}, indent=2))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
