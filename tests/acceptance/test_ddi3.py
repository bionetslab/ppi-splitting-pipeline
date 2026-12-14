import csv
import os
import re
import subprocess
import sys
import tarfile
from collections import Counter
from io import BytesIO
from itertools import product
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PAIR = ("protein1", "protein2")
FAMILIES = ("family1", "family2")
SPLITS = ("train", "val", "test")
REMOVED = "re" + "serve"
OLD_TIPS = {
    "09-ddi3": "a7d63387da62e2fc82aabe93e19f79a7db3b6f1d",
    "10-ddi4": "b4ceeaf2f1d906b5215e50c3b77058d6e039ad2c",
    "10b-ddi-bias": "341f24dc62695fd4de453983b0bc1b053f72dbcc",
    "11-val": "c0be1a29905fa4d4f3607025944d7cc80892a48e",
    "12-docs": "2f7df55b0fdb1f03fc9040c81dd553042ed351e1",
    "13-negfix": "7adec8acdfcaf3f6edb39e76a678a3c70d7a5b5b",
    "14-no-self-pairs": "43844b2980591f65bc04708860e07499cd5d29dd",
}


def run(cwd, *args, env=None, timeout=90):
    return subprocess.run(args, cwd=cwd, env=env, capture_output=True, text=True, timeout=timeout)


def success(result):
    assert (
        result.returncode == 0
    ), f"{result.args} exited {result.returncode}\n{result.stdout[-6000:]}\n{result.stderr[-6000:]}"
    return result.stdout


def write_table(path, fields, rows, delimiter=","):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter=delimiter)
        writer.writerow(fields)
        writer.writerows(rows)


def read_table(path):
    assert path.is_file(), f"Missing CSV {path}"
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def instances(cwd, families):
    ids = {family: [f"{family}_{i}" for i in range(size)] for family, size in families.items()}
    write_table(
        cwd / "instances.tsv",
        ("instance_id", "protein_id", "family", "clan"),
        ((i, f"P{i}", family, f"CL{family}") for family, members in ids.items() for i in members),
        "\t",
    )
    return ids


def fasta(path, ids):
    path.write_text("".join(f">{i}\nAAAA\n" for i in ids))


def expand(cwd, families, positives, negatives, *, candidates=(), outside=(), project=ROOT, hash_seed="1"):
    cwd.mkdir()
    ids = instances(cwd, families)
    all_ids = [i for members in ids.values() for i in members]
    fasta(cwd / "split.fa", all_ids)
    (cwd / "universe.txt").write_text("".join(f"P{i}\n" for i in all_ids if i not in outside))
    write_table(
        cwd / "labelled.csv", (*PAIR, "label"), [(*pair, 1) for pair in positives] + [(*pair, 0) for pair in negatives]
    )
    write_table(
        cwd / "examples.csv",
        (*PAIR, *FAMILIES),
        (
            (left, right, a, b)
            for (a, b), count in positives.items()
            for left, right in list(product(ids[a], ids[b]))[:count]
        ),
    )
    write_table(
        cwd / "candidates.csv",
        (*PAIR, *FAMILIES),
        ((ids[a][i], ids[b][j], a, b) for a, b, i, j in candidates),
    )
    args = [
        sys.executable,
        project / "bin/expand_negatives.py",
        "--labelled",
        "labelled.csv",
        "--examples",
        "examples.csv",
        "--candidate-examples",
        "candidates.csv",
        "--universe",
        "universe.txt",
        "--instances",
        "instances.tsv",
        "--fasta",
        "split.fa",
        "--output",
        "expanded.csv",
        "--split-name",
        "test_realistic",
        "--id",
        "acceptance",
        "--seed",
        "42",
    ]
    if project != ROOT:
        (cwd / "legacy_parents.txt").write_text("".join(f"P{i}\n" for i in outside))
        args += [f"--{REMOVED}", "legacy_parents.txt"]
    success(run(cwd, *args, env=dict(os.environ, PYTHONHASHSEED=hash_seed, PYTHONDONTWRITEBYTECODE="1")))
    return read_table(cwd / "expanded.csv")


def counts(rows, label):
    return Counter(tuple(sorted(row[k] for k in FAMILIES)) for row in rows if row["label"] == str(label))


def population(quotas, capacities):
    pos = {(f"P{i:02d}", f"Q{i:02d}"): count for i, count in enumerate(quotas)}
    neg = [(f"X{i:02d}", f"Y{i:02d}") for i in range(len(capacities))]
    size = {a: 1 for a, _ in [*pos, *neg]}
    size.update({b: n for (_, b), n in zip(neg, capacities)})
    size.update({b: n for (_, b), n in pos.items()})
    return size, pos, neg


def checkout(path, ref):
    path.mkdir()
    archive = subprocess.check_output(["git", "archive", ref], cwd=ROOT)
    with tarfile.open(fileobj=BytesIO(archive)) as stream:
        stream.extractall(path, filter="data")
    return path


@pytest.fixture(scope="module")
def old_cli(tmp_path_factory):
    return checkout(tmp_path_factory.mktemp("ddi3_baseline") / "old", OLD_TIPS["09-ddi3"])


def test_A1():
    orphaned = "un" + "claimed"
    terms = re.compile(rf"(?<![a-z0-9])(?:{REMOVED}s?|{orphaned})(?![a-z0-9])", re.I)
    related_share = re.compile(r"\bshare\b.*\b(?:universe|parent proteins)\b", re.I)
    roots = ("bin", "processes", "subworkflows", "tools", "tests", ".claude/skills/verify-repo/baseline")
    hits = []
    for directory in roots:
        for path in sorted((ROOT / directory).rglob("*")):
            if not path.is_file() or "__pycache__" in path.parts or path.suffix == ".pyc":
                continue
            for number, line in enumerate(path.read_text(errors="replace").splitlines(), 1):
                if terms.search(line) or related_share.search(line):
                    hits.append(f"{path.relative_to(ROOT)}:{number}")
    assert not hits, "Retired parent-allocation references at:\n" + "\n".join(hits)


def ddi_smoke(cwd, profile, *extra):
    cwd.mkdir()
    (cwd / "data").symlink_to(ROOT / "data", target_is_directory=True)
    return success(
        run(
            cwd,
            "nextflow",
            "run",
            ROOT,
            "-profile",
            profile,
            "--outdir",
            cwd / "results",
            *extra,
            env=dict(os.environ, NXF_OFFLINE="true"),
            timeout=1200,
        )
    )


def test_A2(tmp_path):
    ids = instances(tmp_path, {f"F{i}": 1 for i in range(6)})
    args = [sys.executable, "-B", ROOT / "bin/select_examples.py", "--instances", "instances.tsv", "--id", "acceptance"]
    for index, split in enumerate(SPLITS):
        a, b = tuple(ids)[2 * index : 2 * index + 2]
        write_table(tmp_path / f"{split}.csv", PAIR, [(a, b)])
        fasta(tmp_path / f"{split}.fa", [*ids[a], *ids[b]])
        args += [f"--{split}_ppis", f"{split}.csv", f"--{split}_fasta", f"{split}.fa"]
    success(run(tmp_path, *args))
    for split in SPLITS:
        universe = tmp_path / f"{split}_universe.txt"
        assert universe.is_file() and universe.read_text().strip(), f"Missing or empty {universe.name}"
    retired = sorted(path.name for path in tmp_path.glob(f"*_{REMOVED}.txt"))
    assert not retired, f"SELECT_EXAMPLES still published {retired}"
    ddi_smoke(tmp_path / "preview", "test", "-preview")
    if (ROOT / "tools/check_ddi_invariants.py").is_file():
        smoke = tmp_path / "smoke"
        ddi_smoke(smoke, "test,test_ddi,conda")
        outputs = {path.name for path in (smoke / "results").rglob("*_instances.csv") if path.stat().st_size}
        for split in ("train", "val", "test_balanced", "test_realistic"):
            assert any(name.startswith(f"{split}_") for name in outputs), f"DDI smoke run omitted {split}: {outputs}"


def test_A3(tmp_path, old_cli):
    size = dict(A=1, B=2, C=1, D=2, E=1, F=2)
    positives, negatives = {("A", "B"): 2}, [("C", "D"), ("E", "F")]
    outside = ("D_1", "F_0", "F_1")
    old = expand(tmp_path / "old", size, positives, negatives, outside=outside, project=old_cli)
    assert counts(old, 0) == dict.fromkeys(negatives, 2), "Baseline did not fill both under-capacity pairs"
    cwd = tmp_path / "current"
    rows = expand(cwd, size, positives, negatives, outside=outside)
    assert counts(rows, 1) == positives, "Positive control was lost"
    allowed = set((cwd / "universe.txt").read_text().splitlines())
    outsiders = {row[k] for row in rows for k in PAIR if f"P{row[k]}" not in allowed}
    assert not outsiders, f"Expanded CSV used parents outside the universe: {outsiders}"
    assert counts(rows, 0) == {("C", "D"): 1}, "Expected one partial pair and one dropped pair"
    report = cwd / "test_realistic_expand_table_mqc.tsv"
    assert report.is_file(), f"Missing expansion summary {report.name}"
    lines = (line for line in report.read_text().splitlines() if line and not line.startswith("#"))
    (summary,) = csv.DictReader(lines, delimiter="\t")
    reported = [summary[key] for key in ("Negative pairs partial", "Negative pairs dropped")]
    assert reported == ["1", "1"], f"MultiQC did not count one partial and one dropped pair: {summary}"


def test_A4(tmp_path):
    dataset = tmp_path / "dataset"
    dataset.mkdir()
    examples = dataset / "examples"
    examples.mkdir()
    ids = instances(dataset, {f"F{i}": 1 for i in range(6)})
    for index, split in enumerate(("train", "val", "test_balanced", "test_realistic")):
        first = 2 * min(index, 2)
        a, b = f"F{first}", f"F{first + 1}"
        write_table(dataset / f"{split}_instances.csv", (*PAIR, *FAMILIES, "label"), [(ids[a][0], ids[b][0], a, b, 1)])
        key = "test" if split.startswith("test") else split
        (examples / f"{key}_universe.txt").write_text(f"P{ids[a][0]}\nP{ids[b][0]}\n")
    args = [
        sys.executable,
        "-B",
        ROOT / "tools/check_ddi_invariants.py",
        "--results",
        dataset,
        "--instances",
        dataset / "instances.tsv",
    ]
    success(run(tmp_path, *args))
    (examples / f"train_{REMOVED}.txt").write_text("PF0_0\n")
    (examples / "train_universe.txt").write_text("PF1_0\n")
    rejected = run(tmp_path, *args)
    message = rejected.stdout + rejected.stderr
    assert rejected.returncode == 1 and re.search(r"(?im)^\s*\[FAIL\].*\buniverse\b", message), message


def test_A5(tmp_path):
    quotas = [5, 5, 5, 4, 3, 2, 1]
    for number, expected in ((70, {5: 30, 4: 10, 3: 10, 2: 10, 1: 10}), (10, {5: 6, 4: 1, 3: 1, 2: 1, 1: 1})):
        rows = expand(tmp_path / str(number), *population(quotas, [6] * number))
        assert Counter(counts(rows, 1).values()) == Counter(quotas), "Positive histogram fixture changed"
        observed = Counter(counts(rows, 0).values())
        assert observed == expected, f"With {number} negatives, expected histogram {expected}, got {observed}"


def test_A6(tmp_path):
    size, pos, neg = population([5, 5, 1, 1, 1], [4] * 5)
    observed = counts(expand(tmp_path / "carry", size, pos, list(reversed(neg))), 0)
    expected = dict(zip(neg, (4, 4, 3, 1, 1)))
    assert (
        observed == expected
    ), f"Requests [5, 5, 3, 1, 1] against capacities of 4 should yield {expected}, got {observed}"


def test_A7(tmp_path):
    size, pos, _ = population([5, 4, 3, 2], [])
    size.update(A=5, B=5, C=2, D=3, E=2, F=3, G=5, H=4, I=4)
    narrow, wide, tied = ("A", "B"), ("C", "D"), ("E", "F")
    candidates = [(a, b, i, j) for a, b in (wide, tied) for i in range(2) for j in range(3)]
    candidates += [("A", "B", 0, 0), ("A", "B", 0, 1)]
    rows = expand(tmp_path / "network", size, pos, [narrow, tied, wide, ("G", "G")], candidates=candidates)
    observed = counts(rows, 0)
    assert observed == {("G", "G"): 5, wide: 4, tied: 3, narrow: 2}, f"Incorrect usable-network ranking: {observed}"
    network = {tuple(sorted((f"{a}_{i}", f"{b}_{j}"))) for a, b, i, j in candidates}
    chosen = {
        tuple(sorted(row[k] for k in PAIR))
        for row in rows
        if row["label"] == "0" and tuple(sorted(row[k] for k in FAMILIES)) in (narrow, wide, tied)
    }
    assert chosen <= network, f"Picker used pairs outside the ranked candidate pools: {chosen - network}"
    cross, same = ("H", "I"), ("G", "G")
    pos = dict(list(pos.items())[:2])
    rows = expand(tmp_path / "triangular", size, pos, [same, cross])
    observed = counts(rows, 0)
    assert observed == {cross: 5, same: 4}, f"Same-family capacity must rank below the 4×4 cross product: {observed}"


def balance_fixture():
    neg = [("A", f"C{i:02d}") for i in range(10)]
    size = {"A": 2, "B": 1, **{b: 2 for _, b in neg}}
    network = [(a, b, 0, j) for a, b in neg[:-1] for j in range(2)]
    network += [("A", neg[-1][1], i, 0) for i in range(2)]
    return size, {("A", "B"): 1}, neg, network


def use_counts(rows, label):
    return Counter(row[k] for row in rows if row["label"] == str(label) for k in PAIR)


def distance(positive, negative):
    p, n = sum(positive.values()), sum(negative.values())
    assert p and n, "An empty class has no normalised use vector"
    return sum(abs(positive[i] / p - negative[i] / n) for i in sorted(positive.keys() | negative.keys()))


def test_A8(tmp_path, record_property):
    size, pos, neg, candidates = balance_fixture()
    rows = expand(tmp_path / "scaled", size, pos, neg, candidates=candidates)
    assert counts(rows, 0) == dict.fromkeys(neg, 1), "Expected one example for each of the ten negative pairs"
    positive, negative = use_counts(rows, 1), use_counts(rows, 0)
    raw = negative.copy()
    raw["A_0"], raw["A_1"] = 9, 1
    scaled_l1, raw_l1 = distance(positive, negative), distance(positive, raw)
    record_property("scaled_l1", scaled_l1)
    record_property("raw_counterfactual_l1", raw_l1)
    assert negative["A_0"] == 10 and scaled_l1 <= raw_l1, (
        f"Nine pairs force A_0; scaled use debt should prefer A_0 again over A_1. "
        f"Uses: {negative}; scaled L1: {scaled_l1}; raw counterfactual L1: {raw_l1}"
    )


def test_A9(tmp_path):
    size, pos, neg = population([5, 3, 1], [6] * 9)
    first, second = tmp_path / "first", tmp_path / "second"
    rows = expand(first, size, pos, neg, hash_seed="1")
    assert len(counts(rows, 0)) == len(neg), "Determinism fixture must exercise negative picks at equal capacity"
    expand(second, size, pos, neg, hash_seed="2")
    assert (first / "expanded.csv").read_bytes() == (
        second / "expanded.csv"
    ).read_bytes(), "CSV depends on PYTHONHASHSEED"
    empty = expand(tmp_path / "empty", size, {}, neg)
    assert empty == [], f"Expansion without positives emitted rows: {empty}"


def test_A10():
    if not (ROOT / "tools/check_ddi_invariants.py").is_file():
        pytest.skip("09-ddi3 only requires the individual CLI fixtures and Nextflow preview")
    env = dict(
        os.environ,
        PYTEST_ADDOPTS=f"{os.environ.get('PYTEST_ADDOPTS', '')} --ignore=tests/acceptance -p no:cacheprovider",
    )
    scripts = ROOT / ".claude/skills/verify-repo/scripts"
    success(run(ROOT, "bash", scripts / "fast.sh", env=env, timeout=1200))
    output = success(run(ROOT, "bash", scripts / "e2e.sh", env=env, timeout=1200))
    assert re.search(r"\bPASS\b", output), f"e2e.sh did not print PASS\n{output[-6000:]}"


def test_A11(tmp_path, record_property):
    record_property("range_diff_directory", str(tmp_path))
    previous, *branches = OLD_TIPS
    failures = []
    tip = success(run(ROOT, "git", "rev-parse", f"split/{previous}")).strip()
    if tip == OLD_TIPS[previous]:
        failures.append(f"split/{previous} still points at the pre-change tip {tip}")
    legacy_patch = run(ROOT, "git", "merge-base", "--is-ancestor", OLD_TIPS["10-ddi4"], "split/10-ddi4")
    if legacy_patch.returncode != 1:
        failures.append(f"The legacy-only patch was expected to be dropped or rewritten: {legacy_patch.stderr}")
    for name in branches:
        parent, tip = f"split/{previous}", f"split/{name}"
        ancestor = run(ROOT, "git", "merge-base", "--is-ancestor", parent, tip)
        if ancestor.returncode:
            failures.append(f"{tip} does not descend from {parent}: {ancestor.stderr.strip()}")
        diff = success(
            run(ROOT, "git", "range-diff", "--no-color", f"{OLD_TIPS[previous]}..{OLD_TIPS[name]}", f"{parent}..{tip}")
        )
        (tmp_path / f"{name}.range-diff").write_text(diff)
        for line in diff.splitlines():
            removed = re.match(r"^\s*\d+:\s+([0-9a-f]+)\s+<", line)
            if removed and not OLD_TIPS["10-ddi4"].startswith(removed[1]):
                failures.append(f"{tip} lost a pre-rebase patch: {line}")
        project = checkout(tmp_path / name, tip)
        check = run(
            project,
            sys.executable,
            "-B",
            "tests/check_ddi_examples.py",
            env=dict(os.environ, PYTHONPATH=str(project / "bin"), PYTHONDONTWRITEBYTECODE="1"),
        )
        if check.returncode:
            failures.append(f"{tip} example checks failed:\n{check.stdout[-2000:]}\n{check.stderr[-2000:]}")
        previous = name
    assert not failures, "\n".join(failures)


def test_A12(tmp_path, old_cli, record_property):
    size, positives, neg, candidates = balance_fixture()
    metrics = {}
    for label, project in (("before", old_cli), ("after", ROOT)):
        rows = expand(tmp_path / label, size, positives, neg, candidates=candidates, project=project)
        assert counts(rows, 1) == positives, f"{label}: positive control changed"
        reached = sum(counts(rows, 0)[pair] == 1 for pair in neg) / len(neg)
        l1 = distance(use_counts(rows, 1), use_counts(rows, 0))
        metrics[label] = reached, l1
        record_property(f"{label}_quota_share", reached)
        record_property(f"{label}_l1", l1)
    before_share, before_l1 = metrics["before"]
    after_share, after_l1 = metrics["after"]
    assert before_share - after_share <= 0.05, f"Quota attainment fell by more than five points: {metrics}"
    assert after_l1 < before_l1, f"Expected smaller use-vector L1 at the 10:1 ratio: {metrics}"
