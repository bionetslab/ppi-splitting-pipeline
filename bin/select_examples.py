#!/usr/bin/env python3
"""Select up to N domain-instance examples per family pair across train, validation and test.
Use the split FASTAs and instances.tsv to assign each parent protein to one split,
except for the random baseline. Keep supplied positive examples under --fixed-examples.
Write the retained family pairs, positive and candidate examples, parent universes, reserves and MultiQC tables.
"""

import argparse
import csv
import math
import os
import random
import shutil
import statistics
import sys
import time
from collections import defaultdict
from dataclasses import dataclass, field

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import (  # noqa: E402
    diverse_pick,
    instances_by_family,
    mqc_sample,
    pair_candidates,
    read_fasta,
    read_instances,
    read_ppis,
    unordered,
    write_ppi_csv,
)
from solve_ilp import _solver_options  # noqa: E402

SPLITS = ["train", "val", "test"]
SHORTLIST_FACTOR = 4  # candidate examples per requested example
MAX_ILP_CANDIDATES = 200_000  # Per connected component.
EXAMPLE_COLUMNS = ["protein1", "protein2", "family1", "family2"]


@dataclass
class Unit:
    """One DDI (positive) or candidate_network pair, with its example candidates."""

    split: str
    kind: str  # "pos" | "cand"
    row: dict  # the source CSV row; protein1/protein2 hold the two families
    fam1: str
    fam2: str
    cands: list  # [(instance_a, instance_b)] after shortlisting
    n_raw: int  # candidates before the shortlist trim
    picked: list = field(default_factory=list)


# ---------------------------------------------------------------------------
# Candidate enumeration
# ---------------------------------------------------------------------------


def build_units(kind, rows_by_split, members, split_ids, parent_of, shortlist_k, seed):
    units = []
    for split in SPLITS:
        for row in rows_by_split[split]:
            fam1, fam2 = row["protein1"], row["protein2"]
            cands = pair_candidates(fam1, fam2, members, split_ids[split])
            n_raw = len(cands)
            if n_raw > shortlist_k:
                # Seeded per unit, so the shortlist does not depend on processing order.
                rng = random.Random(f"{seed}:{kind}:{split}:{fam1}:{fam2}")
                cands = diverse_pick(cands, shortlist_k, parent_of, rng)
            units.append(Unit(split, kind, row, fam1, fam2, cands, n_raw))
    return units


def fixed_positives(paths, rows_by_split, parent_of, n):
    units, parent_splits = [], defaultdict(set)
    for split, path in paths.items():
        pairs = defaultdict(list)
        with open(path) as fh:
            for row in csv.DictReader(fh):
                a, b = row["protein1"], row["protein2"]
                pairs[unordered(row["family1"], row["family2"])].append((a, b))
                parent_splits[parent_of[a]].add(split)
                parent_splits[parent_of[b]].add(split)
        for row in rows_by_split[split]:
            f1, f2 = row["protein1"], row["protein2"]
            picked = pairs[unordered(f1, f2)]
            if len(picked) > n:
                sys.exit(f"{path}: {f1}, {f2} exceeds --examples-target {n}.")
            units.append(Unit(split, "pos", row, f1, f2, [], 0, picked))
    return units, parent_splits


# ---------------------------------------------------------------------------
# The selection ILP
# ---------------------------------------------------------------------------


_WARNED = set()


def _warn_once(msg, key=None):
    """Print a warning only the first time its `key` (default: the message) is seen."""
    key = msg if key is None else key
    if key not in _WARNED:
        _WARNED.add(key)
        print(msg, file=sys.stderr)


def make_solver_env(solver):
    if (solver or "").upper() != cp.GUROBI:
        return None
    try:
        import gurobipy

        return gurobipy.Env()
    except Exception as exc:  # gurobipy absent, or the licence check failed here
        print(f"Note: no shared Gurobi environment ({exc!r}); each solve builds its own.", file=sys.stderr)
        return None


@dataclass
class SolveContext:
    """Solver settings and run-level counters, threaded through every stage solve."""

    solver: str = None
    seed: int = 42
    env: object = None
    stages: int = 0  # stage solves attempted
    timeouts: int = 0  # of those, the ones that returned an incumbent at the time limit


def _run_stage(problem, label, secs, ctx):
    """Solve one lexicographic stage; return its objective value, or None if no usable solution."""
    # Solver-specific names for time limit and seed; SCIP rejects the generic time_limit kwarg.
    kwargs = {"verbose": False}
    if ctx.env is not None:
        kwargs["env"] = ctx.env
    if ctx.solver:
        kwargs.update(_solver_options(ctx.solver, secs, ctx.seed))
        kwargs["solver"] = ctx.solver
    else:
        _warn_once("Warning: no --solver given, so the selection is unseeded; pass --solver for reproducibility.")
        kwargs["time_limit"] = secs

    ctx.stages += 1
    try:
        problem.solve(**kwargs)
    except cp.error.SolverError as exc:
        # e.g. a time limit hit before the first incumbent: fall back to the greedy.
        _warn_once(
            f"Warning: stage '{label}' raised {type(exc).__name__} ({exc}) at a {secs:.0f}s limit; that "
            f"component falls back to the greedy.",
            key=f"solvererror:{label}",
        )
        return None

    if problem.status not in cp.settings.SOLUTION_PRESENT:
        _warn_once(
            f"Warning: stage '{label}' returned status {problem.status} with no usable solution at a "
            f"{secs:.0f}s limit; that component falls back to the greedy.",
            key=f"nosolution:{label}",
        )
        return None
    if problem.status == cp.settings.USER_LIMIT:
        ctx.timeouts += 1
        _warn_once(
            f"Warning: stage '{label}' hit its {secs:.0f}s limit; using the best incumbent found.",
            key=f"userlimit:{label}",
        )
    return float(problem.value)


def solve_selection(units, parent_of, contested, n, max_sec, ctx):
    """Choose parent assignments by positive DDI coverage, full DDIs, positive examples, then candidate examples."""
    cand_index, unit_rows, unit_cols, caps = [], [], [], []
    for ui, u in enumerate(units):
        for pair in u.cands:
            unit_rows.append(ui)
            unit_cols.append(len(cand_index))
            cand_index.append((ui, pair))
        caps.append(min(n, len(u.cands)))
    n_units, n_cand = len(units), len(cand_index)

    claim_index = {}
    for ui, u in enumerate(units):
        for a, b in u.cands:
            for p in (parent_of[a], parent_of[b]):
                if p in contested:
                    claim_index.setdefault((p, u.split), len(claim_index))

    y = cp.Variable(n_cand, boolean=True)
    nz = cp.Variable(n_units, boolean=True)
    r = cp.Variable(n_units, boolean=True)

    per_unit = sp.coo_matrix((np.ones(n_cand), (unit_rows, unit_cols)), shape=(n_units, n_cand)).tocsr()
    unit_examples = per_unit @ y
    cons = [unit_examples <= np.array(caps, dtype=float), unit_examples >= nz, unit_examples >= n * r]

    c = cp.Variable(len(claim_index), boolean=True)
    by_prot = defaultdict(list)
    for (p, _), idx in claim_index.items():
        by_prot[p].append(idx)
    rows, cols = [], []
    for pi, (_p, idxs) in enumerate(sorted(by_prot.items())):
        for idx in idxs:
            rows.append(pi)
            cols.append(idx)
    one_split_per_parent = sp.coo_matrix(
        (np.ones(len(rows)), (rows, cols)), shape=(len(by_prot), len(claim_index))
    ).tocsr()
    cons.append(one_split_per_parent @ c <= np.ones(len(by_prot)))

    e_idx, cl_idx = [], []
    for k, (ui, (a, b)) in enumerate(cand_index):
        for p in {parent_of[a], parent_of[b]}:
            if p in contested:
                e_idx.append(k)
                cl_idx.append(claim_index[(p, units[ui].split)])
    cons.append(y[e_idx] <= c[cl_idx])

    pos_u = [i for i, u in enumerate(units) if u.kind == "pos"]
    cand_u = [i for i, u in enumerate(units) if u.kind == "cand"]
    pos_y = [k for k, (ui, _) in enumerate(cand_index) if units[ui].kind == "pos"]
    cand_y = [k for k, (ui, _) in enumerate(cand_index) if units[ui].kind == "cand"]
    stages = []
    if pos_u:
        stages.append(("keep every positive DDI", cp.sum(nz[pos_u]), 0.15))
        stages.append(("fill positives to N", cp.sum(r[pos_u]), 0.35))
        stages.append(("maximise positive examples", cp.sum(y[pos_y]), 0.25))
    if cand_u:
        stages.append(("expand candidate negatives", cp.sum(y[cand_y]), 0.25))

    total_share = sum(s for _, _, s in stages)
    for label, expr, share in stages:
        secs = max(1.0, max_sec * share / total_share)
        value = _run_stage(cp.Problem(cp.Maximize(expr), cons), label, secs, ctx)
        if value is None:
            return False
        cons.append(expr >= round(value))

    claimed = {p: None for p, _ in claim_index}
    claimed.update({p: split for (p, split), i in claim_index.items() if c.value[i] > 0.5})
    for u in units:
        pick_examples(u, parent_of, claimed, n, ctx.seed, "ilp")
    return True


# ---------------------------------------------------------------------------
# Decomposition, fallback and the driver over both
# ---------------------------------------------------------------------------


def component_partition(units, parent_of, contested):
    """Cut the ILP units into connected components over the contested parents they share.

    Components share no variable or constraint, so solving them separately is exact.
    Returns lists of Units, largest candidate count first.
    """
    uf = list(range(len(units)))

    def find(x):
        while uf[x] != x:
            uf[x] = uf[uf[x]]  # path halving
            x = uf[x]
        return x

    first_seen = {}
    for ui, u in enumerate(units):
        for a, b in u.cands:
            for p in (parent_of[a], parent_of[b]):
                if p not in contested:
                    continue
                if p in first_seen:
                    ra, rb = find(ui), find(first_seen[p])
                    if ra != rb:
                        uf[ra] = rb
                else:
                    first_seen[p] = ui

    groups = defaultdict(list)
    for ui in range(len(units)):
        groups[find(ui)].append(ui)
    # Deterministic order, since the time budget decides where the greedy takes over.
    keyed = sorted((-sum(len(units[i].cands) for i in idxs), idxs[0], idxs) for idxs in groups.values())
    return [[units[i] for i in idxs] for _, _, idxs in keyed]


def pick_examples(u, parent_of, claimed, n, seed, tag):
    usable = [
        (a, b)
        for a, b in u.cands
        if claimed.get(parent_of[a], u.split) == u.split and claimed.get(parent_of[b], u.split) == u.split
    ]
    rng = random.Random(f"{seed}:{tag}:{u.kind}:{u.split}:{u.fam1}:{u.fam2}")
    u.picked = sorted(diverse_pick(usable, n, parent_of, rng))


def greedy_component(units, parent_of, contested, n, seed, tag):
    """Deterministic greedy fallback for one component; keeps one split per parent, loses optimality.

    Positives first, seeded shuffle within each kind; each unit picks from candidates whose
    parents no other split has claimed yet.
    """
    rng = random.Random(f"{seed}:greedy:{tag}")
    order = []
    for kind in ("pos", "cand"):
        group = [u for u in units if u.kind == kind]
        rng.shuffle(group)
        order += group

    claimed = {}
    for u in order:
        pick_examples(u, parent_of, claimed, n, seed, "greedy")
        for a, b in u.picked:
            for p in (parent_of[a], parent_of[b]):
                if p in contested:
                    claimed[p] = u.split


def run_selection(units, parent_of, contested, n, max_sec, max_cand, ctx):
    """Solve every component, falling back to the greedy over the candidate cap or time budget.

    The budget is shared in proportion to candidate count, recomputed after each component.
    Returns the numbers for the DDI Example Selection ILP MultiQC table.
    """
    comps = component_partition(units, parent_of, contested)
    sizes = [sum(len(u.cands) for u in c) for c in comps]
    n_units = [len(c) for c in comps]
    print(
        f"  {len(comps):,} independent component(s); units min/median/max "
        f"{min(n_units):,}/{statistics.median(n_units):,.0f}/{max(n_units):,}, candidates "
        f"{min(sizes):,}/{statistics.median(sizes):,.0f}/{max(sizes):,}. Largest: "
        f"{sizes[0]:,} candidates over {n_units[0]:,} units.",
        file=sys.stderr,
    )

    started = time.monotonic()
    fallback, fallback_units, remaining_cand = 0, 0, sum(sizes)
    for ci, comp in enumerate(comps):
        elapsed = time.monotonic() - started
        kind, reason = None, None
        if sizes[ci] > max_cand:
            kind = "candidate cap"
            reason = f"{sizes[ci]:,} candidates exceeds the component limit ({max_cand:,})"
        elif elapsed >= max_sec:
            kind = "time budget"
            reason = f"the {max_sec}s ILP budget ran out after {ci:,} of {len(comps):,} components"
        if kind is None:
            share = (max_sec - elapsed) * sizes[ci] / remaining_cand
            if not solve_selection(comp, parent_of, contested, n, share, ctx):
                kind = "no solution"
                reason = "the solver returned no usable solution"
        remaining_cand -= sizes[ci]
        if kind is not None:
            fallback += 1
            fallback_units += len(comp)
            _warn_once(
                f"WARNING: at least one component fell back to the greedy selection ({reason}); "
                f"its selection is no longer optimal.",
                key=f"fallback:{kind}",
            )
            greedy_component(comp, parent_of, contested, n, ctx.seed, str(ci))

    info = {
        "units": len(units),
        "components": len(comps),
        "largest_units": n_units[0],
        "largest_cands": sizes[0],
        "fallback": fallback,
        "fallback_units": fallback_units,
        "timeouts": ctx.timeouts,
        "seconds": time.monotonic() - started,
    }
    print(
        f"  ILP done in {info['seconds']:,.1f}s over {ctx.stages:,} stage solves "
        f"({info['timeouts']:,} hit their time limit); {fallback:,} component(s) "
        f"covering {fallback_units:,} units fell back to the greedy.",
        file=sys.stderr,
    )
    return info


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def example_rows(units):
    """Return instance-pair rows (protein1/protein2 instances, family1/family2, extra input columns)."""
    rows = []
    for u in units:
        extra = {k: v for k, v in u.row.items() if k not in ("protein1", "protein2")}
        for a, b in u.picked:
            rows.append({"protein1": a, "protein2": b, "family1": u.fam1, "family2": u.fam2, **extra})
    return rows


def write_examples(units, path):
    rows = example_rows(units)
    write_ppi_csv(rows, path, EXAMPLE_COLUMNS)
    return len(rows)


def write_ids(ids, path):
    with open(path, "w") as fh:
        for i in sorted(ids):
            fh.write(f"{i}\n")


def partition_reserve(unclaimed, weights, seed, allow_shared):
    """Hand each never-in-play parent protein to one split, weighted by the DDIs each split kept.

    Under --allow-shared-parents every split gets the whole pool.
    """
    if allow_shared:
        return {s: set(unclaimed) for s in SPLITS}
    out = {s: set() for s in SPLITS}
    active = [s for s in SPLITS if weights.get(s, 0) > 0]
    if not active:
        return out
    total = float(sum(weights[s] for s in active))
    rng = random.Random(f"{seed}:reserve")
    for p in sorted(unclaimed):
        x = rng.random() * total
        acc = 0.0
        for s in active:
            acc += weights[s]
            if x < acc:
                out[s].add(p)
                break
    return out


def write_mqc(stats, ilp, id_):
    with open("select_examples_stats_mqc.tsv", "w") as fh:
        fh.write(
            "# id: 'ddi_examples_stats'\n"
            "# section_name: 'DDI Example Selection Stats'\n"
            "# description: 'Full N examples counts DDIs that reached the target. Partial counts DDIs with "
            "one or more examples but fewer than the target. The remaining columns describe examples, parent proteins "
            "and candidate pairs per split.'\n"
            "# plot_type: 'table'\n"
            "# pconfig:\n"
            "#     id: 'ddi_examples_stats_table'\n"
            "#     title: 'DDI Example Selection Stats'\n"
            "Sample\tID\tDDIs in\tDDIs kept\tFull N examples\tPartial\tExamples\tExamples per DDI\tProtein universe\t"
            "Contested parents\tShortlisted DDIs\tCandidate pairs\tCandidate examples\n"
        )
        for split in SPLITS:
            st = stats[split]
            per = st["examples"] / st["kept"] if st["kept"] else 0.0
            fh.write(
                f"{mqc_sample(id_, split)}\t{id_}\t{st['ddis_in']}\t{st['kept']}\t"
                f"{st['full']}\t{st['partial']}\t{st['examples']}\t"
                f"{per:.2f}\t{st['universe']}\t{st['contested']}\t{st['shortlisted']}\t"
                f"{st['cand_pairs']}\t{st['cand_examples']}\n"
            )

    with open("select_examples_ilp_mqc.tsv", "w") as fh:
        fh.write(
            "# id: 'ddi_examples_ilp'\n"
            "# section_name: 'DDI Example Selection ILP'\n"
            "# description: 'Each component groups interactions linked by contested parent proteins. "
            "For a greedy fallback, see the logged reason and raise ddi_select_max_sec if time ran out.'\n"
            "# plot_type: 'table'\n"
            "# pconfig:\n"
            "#     id: 'ddi_examples_ilp_table'\n"
            "#     title: 'DDI Example Selection ILP'\n"
            "Sample\tID\tUnits in ILP\tComponents\tLargest component (units)\tLargest component (candidates)\t"
            "Greedy fallback components\tGreedy fallback units\tStages at time limit\tILP seconds\n"
        )
        fh.write(
            f"{id_}\t{id_}\t{ilp['units']}\t{ilp['components']}\t{ilp['largest_units']}\t"
            f"{ilp['largest_cands']}\t{ilp['fallback']}\t{ilp['fallback_units']}\t{ilp['timeouts']}\t"
            f"{ilp['seconds']:.1f}\n"
        )


# ---------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train_ppis", required=True, help="train split CSV (Pfam family pairs)")
    ap.add_argument("--val_ppis", required=True)
    ap.add_argument("--test_ppis", required=True)
    ap.add_argument("--train_fasta", required=True, help="train split FASTA (domain instances)")
    ap.add_argument("--val_fasta", required=True)
    ap.add_argument("--test_fasta", required=True)
    ap.add_argument("--instances", required=True, help="instances.tsv: family/clan/instance/parent table")
    ap.add_argument(
        "--candidate-network",
        default=None,
        help="high-confidence negative family pairs, selected in the same ILP as the positives",
    )
    ap.add_argument(
        "--fixed-examples",
        nargs=3,
        metavar=("TRAIN", "VAL", "TEST"),
        help="positive instance pairs to keep as each DDI's only candidates (--precomputed_split)",
    )
    ap.add_argument("--examples-target", type=int, default=5, help="N: cap on examples per DDI (default 5)")
    ap.add_argument(
        "--candidate-factor",
        type=float,
        default=4.0,
        help="cap candidate_network pairs per split using the row's neg_ilp_pool_factor (default 4)",
    )
    ap.add_argument(
        "--allow-shared-parents",
        action="store_true",
        help="let a parent protein be used by several splits (for split_method=random)",
    )
    ap.add_argument(
        "--max-sec",
        type=int,
        default=300,
        help="total ILP time budget in seconds, shared across components (default 300)",
    )
    ap.add_argument("--solver", default=None, help="CVXPY solver name, e.g. GUROBI, SCIP (default: auto)")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--id", required=True, help="Dataset ID, for MultiQC tagging")
    args = ap.parse_args()

    n = args.examples_target
    if n < 1:
        sys.exit("--examples-target must be at least 1")

    inst_rows = read_instances(args.instances)
    members = instances_by_family(inst_rows)
    parent_of = {r["instance_id"]: r["protein_id"] for r in inst_rows}
    all_parents = set(parent_of.values())
    print(
        f"{len(inst_rows):,} instances over {len(members):,} families and {len(all_parents):,} parent proteins",
        file=sys.stderr,
    )

    ppi_paths = {"train": args.train_ppis, "val": args.val_ppis, "test": args.test_ppis}
    fasta_paths = {"train": args.train_fasta, "val": args.val_fasta, "test": args.test_fasta}
    rows_by_split = {s: read_ppis(p) for s, p in ppi_paths.items()}
    split_ids = {s: set(read_fasta(p)) for s, p in fasta_paths.items()}

    shortlist_k = SHORTLIST_FACTOR * n
    fixed_paths = dict(zip(SPLITS, args.fixed_examples or []))
    units, fixed = [], []
    splits_of = defaultdict(set)
    if fixed_paths:
        fixed, splits_of = fixed_positives(fixed_paths, rows_by_split, parent_of, n)
        if not args.allow_shared_parents:
            for p, splits in splits_of.items():
                if len(splits) > 1:
                    sys.exit(f"--fixed-examples: parent {p} occurs in multiple splits.")
            for split, ids in split_ids.items():
                split_ids[split] = {i for i in ids if parent_of[i] not in splits_of or split in splits_of[parent_of[i]]}
    else:
        units = build_units("pos", rows_by_split, members, split_ids, parent_of, shortlist_k, args.seed)

    cand_by_split = {s: [] for s in SPLITS}
    if args.candidate_network:
        # A set per family: under split_method=random a family can be in several splits.
        fam_splits = defaultdict(set)
        for s in SPLITS:
            for row in rows_by_split[s]:
                fam_splits[row["protein1"]].add(s)
                fam_splits[row["protein2"]].add(s)
        n_unplaced = 0
        for row in read_ppis(args.candidate_network):
            shared = fam_splits.get(row["protein1"], set()) & fam_splits.get(row["protein2"], set())
            for s in shared:
                cand_by_split[s].append(row)
            if not shared:
                n_unplaced += 1
        for s in SPLITS:
            limit = int(math.ceil(args.candidate_factor * len(rows_by_split[s])))
            if len(cand_by_split[s]) > limit:
                rng = random.Random(f"{args.seed}:candidate_network:{s}")
                keep = rng.sample(range(len(cand_by_split[s])), limit)
                cand_by_split[s] = [cand_by_split[s][i] for i in sorted(keep)]
                print(
                    f"  {s}: candidate_network capped to {limit:,} pairs "
                    f"(--candidate-factor {args.candidate_factor})",
                    file=sys.stderr,
                )
        print(
            f"  candidate_network: {sum(len(v) for v in cand_by_split.values()):,} pairs placed in a "
            f"split, {n_unplaced:,} skipped (families in different splits or in none)",
            file=sys.stderr,
        )
        units += build_units("cand", cand_by_split, members, split_ids, parent_of, shortlist_k, args.seed)

    for u in units:
        for a, b in u.cands:
            splits_of[parent_of[a]].add(u.split)
            splits_of[parent_of[b]].add(u.split)
    contested = set() if args.allow_shared_parents else {p for p, ss in splits_of.items() if len(ss) > 1}
    if args.allow_shared_parents:
        print(
            "--allow-shared-parents: parent proteins may be shared across splits; the ILP is skipped.",
            file=sys.stderr,
        )
    print(
        f"{len(units) + len(fixed):,} units ({len(fixed) + sum(u.kind == 'pos' for u in units):,} positive); "
        f"{len(splits_of):,} parent proteins in play, {len(contested):,} contested",
        file=sys.stderr,
    )

    free, ilp_units = [], []
    for u in units:
        if any(parent_of[a] in contested or parent_of[b] in contested for a, b in u.cands):
            ilp_units.append(u)
        else:
            free.append(u)
    print(f"  {len(free):,} decoupled (local greedy), {len(ilp_units):,} in the ILP", file=sys.stderr)

    for u in free:
        pick_examples(u, parent_of, {}, n, args.seed, "free")

    ilp = dict.fromkeys(
        ("units", "components", "largest_units", "largest_cands", "fallback", "fallback_units", "timeouts"), 0
    )
    ilp["seconds"] = 0.0
    if ilp_units:
        print("Solving the selection ILP …", file=sys.stderr)
        ctx = SolveContext(solver=args.solver, seed=args.seed, env=make_solver_env(args.solver))
        ilp = run_selection(
            ilp_units,
            parent_of,
            contested,
            n,
            args.max_sec,
            MAX_ILP_CANDIDATES,
            ctx,
        )
    else:
        why = "--allow-shared-parents" if args.allow_shared_parents else "no contested parent protein"
        print(f"ILP skipped ({why}): every unit's examples are decided locally.", file=sys.stderr)

    # Per-split protein universe: uncontested parents in play for the split plus the contested
    # parents its selected examples used (not c[p,s], which may claim unused parents).
    universe = {s: set() for s in SPLITS}
    for p, ss in splits_of.items():
        if p in contested:
            continue
        for s in ss:
            universe[s].add(p)
    for u in units:
        for a, b in u.picked:
            for p in (parent_of[a], parent_of[b]):
                if p in contested:
                    universe[u.split].add(p)

    units.extend(fixed)
    stats = {}
    for split in SPLITS:
        pos = [u for u in units if u.kind == "pos" and u.split == split]
        cand = [u for u in units if u.kind == "cand" and u.split == split]
        kept = [u for u in pos if u.picked]
        write_ppi_csv([u.row for u in kept], f"{split}_sel.csv")
        if fixed_paths:
            shutil.copyfile(fixed_paths[split], f"{split}_examples.csv")
            n_examples = sum(len(u.picked) for u in kept)
        else:
            n_examples = write_examples(kept, f"{split}_examples.csv")
        n_cand_examples = write_examples([u for u in cand if u.picked], f"{split}_candidate_examples.csv")
        write_ids(universe[split], f"{split}_universe.txt")
        stats[split] = {
            "ddis_in": len(pos),
            "kept": len(kept),
            "dropped": len(pos) - len(kept),
            "full": sum(1 for u in pos if len(u.picked) >= n),
            "partial": sum(1 for u in pos if 0 < len(u.picked) < n),
            "examples": n_examples,
            "universe": len(universe[split]),
            "contested": len(universe[split] & contested),
            "shortlisted": sum(1 for u in pos if u.n_raw > len(u.cands)),
            "cand_pairs": len(cand),
            "cand_examples": n_cand_examples,
        }
        st = stats[split]
        print(
            f"  {split}: {st['kept']:,}/{st['ddis_in']:,} DDIs kept "
            f"({st['full']:,} at full N, {st['partial']:,} partial, {st['dropped']:,} dropped), "
            f"{st['examples']:,} examples, {st['universe']:,} proteins claimed",
            file=sys.stderr,
        )

    # Parents no candidate ever reached. A contested parent the ILP left unused is in neither,
    # since handing it to a split now would reintroduce the leak.
    unclaimed = all_parents - set(splits_of)
    reserve = partition_reserve(unclaimed, {s: stats[s]["kept"] for s in SPLITS}, args.seed, args.allow_shared_parents)
    for split in SPLITS:
        write_ids(reserve[split], f"{split}_reserve.txt")
    print(
        f"{len(unclaimed):,} parent proteins never in play, split "
        + ", ".join(f"{len(reserve[s]):,} {s}" for s in SPLITS)
        + " (free for the negative sampler to extend a split's universe with)",
        file=sys.stderr,
    )

    write_mqc(stats, ilp, args.id)


if __name__ == "__main__":
    main()
