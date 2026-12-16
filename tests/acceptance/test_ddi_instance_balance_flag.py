import csv
import os
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
from collections import Counter
from itertools import product
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PAIR = ("protein1", "protein2")
FAMILIES = ("family1", "family2")
SPLITS = ("train", "val", "test_balanced", "test_realistic")
STACK = ("09-ddi3", "10-ddi4", "10b-ddi-bias", "11-val", "12-docs", "13-negfix", "14-no-self-pairs")
PRE_CHANGE_CLI = "05053970a7d115c291b1561b713c58da11129dfd"
PRE_CHANGE_PIPELINE = "2501fa6a2b71c5a19f73dff679ea65dc5010dfa6"
FLAG = "--no-instance-balance"
LEAKAGE = "DDI_Leakage_split"


def run(cwd, *args, timeout=120, env=None):
    result = subprocess.run(
        args,
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    assert result.returncode == 0, (
        f"{shlex.join(map(str, args))} in {cwd} exited {result.returncode}\n"
        f"{result.stdout[-6000:]}\n{result.stderr[-6000:]}"
    )
    return result.stdout


def snapshot(path, ref):
    archive = path.with_suffix(".tar")
    run(ROOT, "git", "archive", "-o", archive, ref)
    path.mkdir()
    with tarfile.open(archive) as stream:
        stream.extractall(path, filter="data")
    archive.unlink()
    return path


def write_table(path, fields, rows, delimiter=","):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter=delimiter)
        writer.writerow(fields)
        writer.writerows(rows)


def expand(cwd, fixture, *, project=ROOT, random_mode=False, seed=42, hash_seed="1"):
    sizes, positives, negatives, candidates, outside = fixture
    cwd.mkdir()
    all_instances = [(f"{family}_{i}", family) for family, size in sizes.items() for i in range(size)]
    write_table(
        cwd / "instances.tsv",
        ("instance_id", "protein_id", "family", "clan"),
        ((instance, f"P{instance}", family, f"CL{family}") for instance, family in all_instances),
        "\t",
    )
    (cwd / "split.fa").write_text("".join(f">{instance}\nAAAA\n" for instance, _ in all_instances))
    (cwd / "universe.txt").write_text(
        "".join(f"P{instance}\n" for instance, _ in all_instances if instance not in outside)
    )
    write_table(
        cwd / "labelled.csv",
        (*PAIR, "label"),
        [(*pair, 1) for pair in positives] + [(*pair, 0) for pair in negatives],
    )
    for name, pairs in (("examples.csv", positives), ("candidates.csv", candidates)):
        write_table(
            cwd / name,
            (*PAIR, *FAMILIES),
            ((left, right, *family_pair) for family_pair, pool in pairs.items() for left, right in pool),
        )
    output = cwd / "expanded.csv"
    args = [
        sys.executable,
        "-B",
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
        output,
        "--split-name",
        "train",
        "--id",
        "acceptance",
        "--seed",
        str(seed),
    ]
    if random_mode:
        args.append(FLAG)
    run(cwd, *args, env=dict(os.environ, PYTHONHASHSEED=hash_seed))
    assert output.is_file(), f"EXPAND_NEGATIVES did not write {output}"
    return output


def negative_rows(output):
    with output.open(newline="") as stream:
        rows = csv.DictReader(stream)
        assert set((*PAIR, *FAMILIES, "label")) <= set(rows.fieldnames or ()), f"Invalid instance CSV {output}"
        return [row for row in rows if row["label"] == "0"]


def by_family(rows):
    grouped = {}
    for row in rows:
        key = tuple(sorted(row[column] for column in FAMILIES))
        grouped.setdefault(key, []).append(row)
    return grouped


def instance_pairs(rows):
    return {tuple(sorted(row[col] for col in PAIR)) for row in rows}


def pool(a, b, na, nb):
    return list(product((f"{a}_{i}" for i in range(na)), (f"{b}_{i}" for i in range(nb))))


def selection_fixture(positive_instance=0):
    positives = {("A", "B"): [(f"A_{positive_instance}", f"B_{i}") for i in range(2)]}
    candidates = {("A", "C"): pool("A", "C", 2, 2), ("D", "E"): [("D_0", "E_0")]}
    return (
        dict(A=2, B=2, C=3, D=2, E=2, F=2, G=3),
        positives,
        [*candidates, ("F", "G")],
        candidates,
        {"G_2"},
    )


def count_fixture(*, cut=False, pair_count=4, positive_counts=(5, 5, 2, 2), capacity=4):
    positives = {(f"P{i}", f"Q{i}"): pool(f"P{i}", f"Q{i}", 1, n) for i, n in enumerate(positive_counts)}
    negatives = [(f"X{i:02}", f"Y{i:02}") for i in range(pair_count)]
    sizes = {family: size for (a, b), rows in positives.items() for family, size in ((a, 1), (b, len(rows)))}
    sizes.update({family: size for a, b in negatives for family, size in ((a, 1), (b, 6))})
    candidates = {
        (a, b): pool(a, b, 1, (1 if cut else 6) if i == 0 else capacity) for i, (a, b) in enumerate(negatives)
    }
    return sizes, positives, negatives, candidates, set()


def pipeline(project, cwd, *params, preview=False, trace=False):
    cwd.mkdir()
    (cwd / "data").symlink_to(project / "data", target_is_directory=True)
    args = [
        "nextflow",
        "run",
        project,
        "-profile",
        "test,test_ddi" if preview else "test,test_ddi,conda",
        "-work-dir",
        cwd / "work",
        "--outdir",
        cwd / "results",
    ]
    if preview:
        args.append("-preview")
    if trace:
        args.extend(("-with-trace", cwd / "trace.tsv"))
    run(cwd, *args, *params, timeout=1800, env=dict(os.environ, NXF_OFFLINE="true", CONDA_OFFLINE="true"))


def expected_expansions():
    single_sets = ("DDI_Blackbox_split", "DDI_ILP_split", "DDI_ILP_split_and_sampling", "DDI_Leakage_split")
    outputs = {(dataset, split, "") for dataset, split in product(single_sets, SPLITS)}
    multi = "DDI_ILP_two_negsets"
    outputs.update((multi, split, method) for split, method in product(SPLITS[:-1], ("ilp", "ilp_candidates")))
    return outputs | {(multi, "test_realistic", "")}


def instance_csvs(results, splits=SPLITS):
    files = {
        path.relative_to(results)
        for path in results.rglob("*_instances.csv")
        if any(path.name.startswith(f"{split}_") for split in splits)
    }
    expected = {
        Path(dataset) / f"{split}{'_' + method if method else ''}_instances.csv"
        for dataset, split, method in expected_expansions()
        if split in splits
    }
    assert files == expected, (
        f"Wrong instance CSVs in {results}. "
        f"Missing: {sorted(expected - files)}. Unexpected: {sorted(files - expected)}"
    )
    return {path: results / path for path in files}


@pytest.fixture(scope="module")
def ddi4(tmp_path_factory):
    return snapshot(tmp_path_factory.mktemp("instance_balance_ddi4") / "project", "split/10-ddi4")


def test_A2(tmp_path):
    original, changed = selection_fixture(0), selection_fixture(1)
    first = negative_rows(expand(tmp_path / "random", original, random_mode=True))
    second = negative_rows(expand(tmp_path / "random_shifted", changed, random_mode=True))
    assert first == second, "Changing positive instance IDs changed random negative rows"

    pools = {**original[3], ("F", "G"): pool("F", "G", 2, 2)}
    grouped = by_family(first)
    assert grouped.keys() == pools.keys(), f"Wrong negative family pairs: {list(grouped)}"
    for family_pair, eligible in pools.items():
        picks = [tuple(sorted(row[col] for col in PAIR)) for row in grouped[family_pair]]
        assert len(picks) == min(2, len(eligible)), f"{family_pair} picked the wrong number of rows: {picks}"
        assert len(set(picks)) == len(picks), f"{family_pair} contains repeated instance pairs: {picks}"
        assert set(picks) <= set(eligible), f"{family_pair} used pairs outside its pool: {set(picks) - set(eligible)}"
        if len(eligible) < 2:
            assert set(picks) == set(eligible), f"{family_pair} did not return its whole short pool"

    balanced = negative_rows(expand(tmp_path / "balanced", original))
    shifted = negative_rows(expand(tmp_path / "balanced_shifted", changed))
    assert instance_pairs(balanced) != instance_pairs(
        shifted
    ), "Balanced control did not respond to changed positive instance use"


def test_A3(tmp_path):
    full, cut = count_fixture(), count_fixture(cut=True)
    full_rows = by_family(negative_rows(expand(tmp_path / "random_full", full, random_mode=True)))
    cut_rows = by_family(negative_rows(expand(tmp_path / "random_cut", cut, random_mode=True)))
    possible_draws = {len(rows) for rows in full[1].values()}
    for fixture, grouped in ((full, full_rows), (cut, cut_rows)):
        assert grouped.keys() == fixture[3].keys(), f"Wrong negative family pairs: {list(grouped)}"
        for pair, eligible in fixture[3].items():
            allowed = {min(draw, len(eligible)) for draw in possible_draws}
            assert len(grouped[pair]) in allowed, f"{pair} emitted {len(grouped[pair])} rows, expected one of {allowed}"

    reduced, *others = full[2]
    clipped_count = min(len(full_rows[reduced]), len(cut[3][reduced]))
    assert len(cut_rows[reduced]) == clipped_count, f"{reduced} should have clipped to {clipped_count} rows"
    changed = [pair for pair in others if full_rows[pair] != cut_rows[pair]]
    assert not changed, f"Cutting {reduced}'s capacity changed other random negative pairs: {changed}"

    balanced_full = by_family(negative_rows(expand(tmp_path / "balanced_full", full)))
    balanced_cut = by_family(negative_rows(expand(tmp_path / "balanced_cut", cut)))
    assert any(
        len(balanced_full.get(pair, ())) != len(balanced_cut.get(pair, ())) for pair in others
    ), "Balanced control did not redistribute counts after the capacity cut"

    draws = count_fixture(pair_count=256, positive_counts=(5, 5, 5, 1), capacity=6)
    observed = {}
    for seed in (42, 43):
        grouped = by_family(negative_rows(expand(tmp_path / f"draws_{seed}", draws, random_mode=True, seed=seed)))
        assert grouped.keys() == draws[3].keys(), f"Seed {seed} omitted or added negative family pairs"
        counts = {pair: len(rows) for pair, rows in grouped.items()}
        histogram = Counter(counts.values())
        assert set(histogram) == {1, 5}, f"Seed {seed} drew counts outside the positive histogram: {histogram}"
        share = histogram[5] / len(counts)
        assert 0.60 <= share <= 0.90, (
            f"Seed {seed} drew 5 for {share:.1%} of 256 pairs. " "The draw pool contains three 5s and one 1."
        )
        observed[seed] = grouped
    assert any(
        len(rows) != len(observed[43][pair]) for pair, rows in observed[42].items()
    ), "Changing the seed left every per-pair count draw unchanged"

    sizes, positives, pairs, candidates, outside = draws
    remaining = pairs[1::2]
    subset = (sizes, positives, remaining, candidates, outside)
    subset_rows = by_family(negative_rows(expand(tmp_path / "subset", subset, random_mode=True, seed=42)))
    assert subset_rows == {
        pair: observed[42][pair] for pair in remaining
    }, "Removing unrelated negative family pairs changed the remaining pairs' draws"


def test_A4(tmp_path):
    fixture = count_fixture(pair_count=16, positive_counts=(3, 3, 3, 3))
    first = expand(tmp_path / "seed42_hash1", fixture, random_mode=True, seed=42, hash_seed="1")
    second = expand(tmp_path / "seed42_hash2", fixture, random_mode=True, seed=42, hash_seed="2")
    third = expand(tmp_path / "seed43_hash1", fixture, random_mode=True, seed=43, hash_seed="1")
    assert first.read_bytes() == second.read_bytes(), "Seed-42 output changed with PYTHONHASHSEED"
    assert first.read_bytes() != third.read_bytes(), "Seeds 42 and 43 produced byte-identical CSVs"
    assert instance_pairs(negative_rows(first)) != instance_pairs(
        negative_rows(third)
    ), "Changing the seed did not change any negative instance selections"


def test_A5(tmp_path, ddi4):
    previous_cli = snapshot(tmp_path / "previous_cli", PRE_CHANGE_CLI)
    current_cli = snapshot(tmp_path / "current_cli", "split/09-ddi3")
    for name, fixture in (
        ("A2", selection_fixture()),
        ("A2_shifted", selection_fixture(1)),
        ("A3", count_fixture()),
        ("A3_cut", count_fixture(cut=True)),
    ):
        before = expand(tmp_path / f"{name}_before", fixture, project=previous_cli)
        after = expand(tmp_path / f"{name}_after", fixture, project=current_cli)
        assert before.read_bytes() == after.read_bytes(), f"Default CLI output changed for {name}: {before} vs {after}"

    previous_pipeline = snapshot(tmp_path / "previous_pipeline", PRE_CHANGE_PIPELINE)
    before_run, after_run = tmp_path / "before_run", tmp_path / "after_run"
    pipeline(previous_pipeline, before_run)
    pipeline(ddi4, after_run)
    before = instance_csvs(before_run / "results", SPLITS[:-1])
    after = instance_csvs(after_run / "results", SPLITS[:-1])
    # split_method=random rows draw random negatives now, so their bytes are expected to change.
    kept = [path for path in sorted(before) if path.parts[0] != LEAKAGE]
    different = [str(path) for path in kept if before[path].read_bytes() != after[path].read_bytes()]
    assert not different, f"Default pipeline changed instance CSV bytes: {different}"


def assert_expand_flags(cwd):
    trace = cwd / "trace.tsv"
    assert trace.is_file(), f"Missing Nextflow trace {trace}"
    with trace.open(newline="") as stream:
        tasks = [
            row for row in csv.DictReader(stream, delimiter="\t") if re.search(r":EXPAND_NEGATIVES \(", row["name"])
        ]
    expected = Counter(
        f"{dataset}{'_' + method if method else ''}_{split}" for dataset, split, method in expected_expansions()
    )
    actual = Counter(row["name"].split("EXPAND_NEGATIVES (", 1)[1].split(":", 1)[0] for row in tasks)
    assert actual == expected, f"Wrong expansion tasks. Missing: {expected - actual}. Unexpected: {actual - expected}"

    failures = []
    for row in tasks:
        name = row["name"]
        assert row["status"] == "COMPLETED" and row["exit"] == "0", f"Expansion task did not complete: {row}"
        task_hash = row["hash"]
        assert re.fullmatch(r"[a-f0-9]{2}/[a-f0-9]+", task_hash), f"{name}: invalid trace hash {task_hash!r}"
        scripts = sorted((cwd / "work").glob(f"{task_hash}*/.command.sh"))
        assert len(scripts) == 1, f"{name}: expected one .command.sh for {task_hash}, found {scripts}"
        command = scripts[0].read_text().replace("\\\n", "")
        invocations = [
            tokens
            for line in command.splitlines()
            if "expand_negatives.py" in line
            if (tokens := shlex.split(line, comments=True))
            if any(Path(token).name == "expand_negatives.py" for token in tokens)
        ]
        assert len(invocations) == 1, f"{name}: expected one expand_negatives.py invocation in {scripts[0]}"
        realistic = name.split(": seeds ", 1)[0].endswith("_test_realistic")
        want_flag = realistic or f"({LEAKAGE}_" in name
        if (FLAG in invocations[0]) != want_flag:
            failures.append(f"{name}: expected {FLAG} {'present' if want_flag else 'absent'} in {scripts[0]}")
    assert not failures, "\n".join(failures)


def test_A6(tmp_path, ddi4):
    cwd = tmp_path / "default"
    pipeline(ddi4, cwd, trace=True)
    assert_expand_flags(cwd)


def test_A9(tmp_path):
    clone = tmp_path / "repo.git"
    run(ROOT, "git", "clone", "--shared", "--bare", "--quiet", ROOT, clone)
    harness_path = Path(".claude/skills/verify-repo")
    fast_suite = Path("tests/test_fast.py")
    this_test = Path(__file__).relative_to(ROOT)
    failures = []
    for index, name in enumerate(STACK):
        project = tmp_path / name
        run(clone, "git", "worktree", "add", "--quiet", "--detach", project, f"refs/heads/split/{name}")
        env = dict(os.environ, PYTHONPATH=str(project / "bin"), PYTHONDONTWRITEBYTECODE="1")
        env.setdefault("BLACK_NUM_WORKERS", "1")
        checks = [(sys.executable, "-m", "black", "-l", "120", "--check", "bin/expand_negatives.py")]
        if any((project / "tests").rglob("test_*.py")):
            checks.append((sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "--ignore", this_test, "tests"))
        if (project / "tests/check_ddi_examples.py").is_file():
            checks.append((sys.executable, "tests/check_ddi_examples.py"))
        if index:
            if not (project / harness_path).is_dir() and (ROOT / harness_path).is_dir():
                shutil.copytree(ROOT / harness_path, project / harness_path)
                if name == STACK[-1] and not (project / fast_suite).is_file() and (ROOT / fast_suite).is_file():
                    shutil.copy2(ROOT / fast_suite, project / fast_suite)
            checks.append(("bash", harness_path / "scripts/fast.sh"))
        if name == STACK[-1]:
            checks.append(("bash", harness_path / "scripts/e2e.sh"))
        env["PYTEST_ADDOPTS"] = f"{env.get('PYTEST_ADDOPTS', '')} --ignore={this_test} -p no:cacheprovider"
        for check in checks:
            try:
                run(project, *check, env=env, timeout=1800)
            except (AssertionError, OSError, subprocess.TimeoutExpired) as exc:
                failures.append(f"{name}: {exc}")
    assert not failures, "\n\n".join(failures)


def test_A10(tmp_path):
    project = snapshot(tmp_path / "project", "split/14-no-self-pairs")
    cwd = tmp_path / "random_without_self_pairs"
    pipeline(project, cwd, "--no_self_pairs", trace=True)
    assert_expand_flags(cwd)
    results = cwd / "results"
    files = instance_csvs(results)

    negative_count = 0
    violations = []
    for relative, output in sorted(files.items()):
        for row in negative_rows(output):
            negative_count += 1
            if row["family1"] == row["family2"] or row["protein1"] == row["protein2"]:
                violations.append((str(relative), tuple(row[col] for col in (*FAMILIES, *PAIR))))
    assert negative_count, "The combined-flags run emitted no negative instance examples"
    assert not violations, f"Negative self-pairs survived --no_self_pairs: {violations[:20]}"
