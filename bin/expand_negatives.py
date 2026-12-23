#!/usr/bin/env python3
"""
DDI mode: turn a family-level labelled CSV into domain-instance pairs.

Positives reuse the instance pairs SELECT_EXAMPLES chose. Negatives reuse
SELECT_EXAMPLES' candidate_network pairs where available; otherwise instance
pairs are drawn from this split's protein universe. Each negative pair's cap is drawn from
the split's positive examples-per-DDI counts, so both classes get the same
number of examples per family pair on average. Writes the instance-level
labelled CSV and MultiQC tables.
"""

import argparse
import csv
import os
import random
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import (  # noqa: E402
    fasta_ids,
    instances_by_family,
    mqc_sample,
    pair_candidates,
    read_instances,
    read_ppis,
    sorted_pair,
)

BASE_COLUMNS = ["protein1", "protein2", "label", "family1", "family2"]


def read_ids(path):
    with open(path) as fh:
        return {line.strip() for line in fh if line.strip()}


def read_header(path):
    """Column names of a CSV, so an empty split still knows its extra columns."""
    with open(path) as fh:
        return next(csv.reader(fh))


def deficit_pick(cands, n, owed, rng):
    """Up to n of `cands`, preferring instances whose negative uses lag their positive uses.

    Balancing each instance across both classes stops its identity from predicting the label.
    `owed` is read, not updated: the caller charges only the picks it keeps.
    """
    cands = sorted(cands)
    rng.shuffle(cands)
    taken, picked = Counter(), []
    for _ in range(min(n, len(cands))):
        best = max(range(len(cands)), key=lambda i: sum(owed[x] - taken[x] for x in cands[i]))
        pair = cands.pop(best)
        taken.update(pair)
        picked.append(pair)
    return sorted(picked)


def usable_pairs(fam1, fam2, members, usable):
    """How many instance pairs of (fam1, fam2) lie inside `usable`; self-interactions count (i, i)."""
    n1 = len(members.get(fam1, frozenset()) & usable)
    if fam1 == fam2:
        return n1 * (n1 + 1) // 2
    return n1 * len(members.get(fam2, frozenset()) & usable)


def assign_quotas(pos_counts, n_pairs):
    """Positive examples-per-DDI counts cycled to `n_pairs` entries, largest first."""
    ranked = sorted(pos_counts, reverse=True)
    return sorted((ranked[i % len(ranked)] for i in range(n_pairs)), reverse=True)


def write_expanded(records, extras, path):
    """Write instance-pair rows with label, family pair and extras; an empty split keeps the full header."""
    fieldnames = BASE_COLUMNS + extras
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(records)


def write_mqc(label, st, id_):
    sample = mqc_sample(id_, label)
    with open(f"{label}_expand_table_mqc.tsv", "w") as fh:
        fh.write(
            "# id: 'ddi_expand_stats'\n"
            "# section_name: 'DDI Instance Expansion'\n"
            "# description: 'Family pairs from the negative sampler expanded to domain-instance pairs. "
            "Positives reuse the SELECT_EXAMPLES choices.'\n"
            "# plot_type: 'table'\n"
            "# pconfig:\n"
            "#     id: 'ddi_expand_stats_table'\n"
            "#     title: 'DDI Instance Expansion'\n"
            "Sample\tID\tPositive pairs\tPositive examples\tNegative pairs\tNegative examples\t"
            "Negative pairs full N\tNegative pairs partial\tNegative pairs dropped\t"
            "From candidate_network\n"
            f"{sample}\t{id_}\t{st['pos_pairs']}\t{st['pos_examples']}\t{st['neg_pairs']}\t"
            f"{st['neg_examples']}\t{st['neg_full']}\t{st['neg_partial']}\t{st['neg_dropped']}\t"
            f"{st['from_cand']}\n"
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--labelled", required=True, help="family-level labelled CSV from SAMPLE_NEGATIVES")
    ap.add_argument("--examples", required=True, help="SELECT_EXAMPLES {split}_examples.csv (positives)")
    ap.add_argument(
        "--candidate-examples",
        required=True,
        help="SELECT_EXAMPLES {split}_candidate_examples.csv -- pairs already claimed inside its ILP",
    )
    ap.add_argument("--universe", required=True, help="SELECT_EXAMPLES {split}_universe.txt")
    ap.add_argument("--instances", required=True, help="instances.tsv")
    ap.add_argument("--fasta", required=True, help="this split's instance FASTA")
    ap.add_argument("--output", required=True, help="output instance-level labelled CSV")
    ap.add_argument("--split-name", required=True, help="train | val | test_balanced | test_realistic")
    ap.add_argument("--no-self-pairs", action="store_true", help="drop negative family pairs of a family with itself")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--id", required=True, help="Dataset ID, for MultiQC tagging")
    ap.add_argument(
        "--no-instance-balance",
        action="store_true",
        help="draw each negative pair's count from the positive counts and pick its instance pairs at random",
    )
    args = ap.parse_args()

    label = args.split_name

    inst_rows = read_instances(args.instances)
    members = instances_by_family(inst_rows)
    parent_of = {r["instance_id"]: r["protein_id"] for r in inst_rows}

    rows = read_ppis(args.labelled)
    header = read_header(args.labelled)
    pos_rows = [r for r in rows if int(r["label"]) == 1]
    neg_rows = [r for r in rows if int(r["label"]) == 0 and not (args.no_self_pairs and r["protein1"] == r["protein2"])]

    with open(args.examples) as fh:
        examples = csv.DictReader(fh)
        extras = [c for c in dict.fromkeys(header + examples.fieldnames) if c not in BASE_COLUMNS]
        records = [{**r, "label": 1} for r in examples]
    n_pos_examples = len(records)
    pos_counts = list(Counter(sorted_pair(r["family1"], r["family2"]) for r in records).values())
    ratio = len(neg_rows) / len(pos_rows) if pos_rows else 0.0
    owed = Counter(
        {x: ratio * n for x, n in Counter(x for r in records for x in (r["protein1"], r["protein2"])).items()}
    )
    cand_examples = defaultdict(list)
    for r in read_ppis(args.candidate_examples):
        cand_examples[sorted_pair(r["family1"], r["family2"])].append(r)
    universe = read_ids(args.universe)

    # Instances usable for a negative: in the split's FASTA and parented by an allowed protein.
    in_split = fasta_ids(args.fasta)
    from_universe = {i for i in in_split if parent_of[i] in universe}
    print(
        f"{label}: {len(pos_rows):,} positive and {len(neg_rows):,} negative family pairs; "
        f"{len(universe):,} proteins in the split universe -> {len(from_universe):,} usable "
        f"instances",
        file=sys.stderr,
    )

    cap = {}
    for row in neg_rows:
        key = sorted_pair(row["protein1"], row["protein2"])
        cap[key] = len(cand_examples[key]) if cand_examples.get(key) else usable_pairs(*key, members, from_universe)
    # Largest quotas go to the pairs with most usable instance pairs; a pair's shortfall is carried to the next.
    ordered = sorted(
        neg_rows,
        key=lambda r: (-cap[sorted_pair(r["protein1"], r["protein2"])], sorted_pair(r["protein1"], r["protein2"])),
    )
    quotas = assign_quotas(pos_counts, len(ordered)) if pos_counts else []
    max_count = max(pos_counts, default=0)

    from_cand, per_neg, carry = 0, [], 0
    # deficit_pick carries state across pairs, so fix the order.
    for row, quota in zip(ordered, quotas):
        fam1, fam2 = key = sorted_pair(row["protein1"], row["protein2"])
        extra = {k: v for k, v in row.items() if k in extras}
        tag = f"{args.seed}:neg:{label}:{fam1}:{fam2}"
        reused = cand_examples.get(key)
        if reused:
            cands = [
                (r["protein1"], r["protein2"]) if r["family1"] == fam1 else (r["protein2"], r["protein1"])
                for r in reused
            ]
            from_cand += 1
        else:
            cands = pair_candidates(fam1, fam2, members, from_universe)
        n = min(quota + carry, max_count)
        if args.no_instance_balance:
            picked = sorted(random.Random(tag).sample(sorted(cands), min(n, len(cands))))
        else:
            picked = deficit_pick(cands, n, owed, random.Random(tag))
            owed.subtract(x for pair in picked for x in pair)
        carry += quota - len(picked)
        per_neg.append((len(picked), quota))
        for a, b in picked:
            records.append(dict(protein1=a, protein2=b, label=0, family1=fam1, family2=fam2, **extra))
    n_neg_examples = len(records) - n_pos_examples

    write_expanded(records, extras, args.output)

    target_ratio = len(neg_rows) / len(pos_rows) if pos_rows else 0.0
    achieved_ratio = n_neg_examples / n_pos_examples if n_pos_examples else 0.0
    st = {
        "pos_pairs": len(pos_rows),
        "pos_examples": n_pos_examples,
        "neg_pairs": len(neg_rows),
        "neg_examples": n_neg_examples,
        "neg_full": sum(1 for k, n in per_neg if k >= n),
        "neg_partial": sum(1 for k, n in per_neg if 0 < k < n),
        "neg_dropped": sum(1 for k, _ in per_neg if k == 0),
        "from_cand": from_cand,
    }
    print(
        f"  {n_pos_examples:,} positive and {n_neg_examples:,} negative examples "
        f"({st['neg_full']:,} negative pairs at full N, {st['neg_partial']:,} partial, "
        f"{st['neg_dropped']:,} dropped; {from_cand:,} reused from candidate_network)",
        file=sys.stderr,
    )
    if target_ratio and abs(achieved_ratio - target_ratio) > 0.1 * target_ratio:
        print(
            f"Warning: {label} is balanced {target_ratio:.3f} negatives per positive at family level "
            f"but {achieved_ratio:.3f} at example level; raise ddi_examples_pool_factor to widen the "
            f"split's protein universe.",
            file=sys.stderr,
        )

    write_mqc(label, st, args.id)


if __name__ == "__main__":
    main()
