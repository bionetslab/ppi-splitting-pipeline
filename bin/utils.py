#!/usr/bin/env python3
"""Shared I/O utilities for PPI pipeline scripts."""

import csv
import heapq
import sys
from collections import defaultdict

import numpy as np

# ---------------------------------------------------------------------------
# FASTA I/O
# ---------------------------------------------------------------------------


def fasta_ids(path):
    """Return set of protein IDs present in a FASTA file."""
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].rstrip().split()[0])
    return ids


def read_fasta(path):
    """Return {protein_id: sequence} from a FASTA file."""
    seqs = {}
    acc, parts = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(parts)
                acc, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
    if acc and parts:
        seqs[acc] = "".join(parts)
    return seqs


def write_fasta(seqs, proteins, path):
    """Write proteins from seqs to a FASTA file, sorted by ID."""
    with open(path, "w") as fh:
        for p in sorted(proteins):
            if p in seqs:
                fh.write(f">{p}\n{seqs[p]}\n")


# ---------------------------------------------------------------------------
# PPI CSV I/O
# ---------------------------------------------------------------------------


def read_ppis(path):
    """Return list of row dicts from a PPI CSV, stripping protein ID whitespace."""
    seen, rows = set(), []
    with open(path) as fh:
        for row in csv.DictReader(fh):
            row["protein1"] = row["protein1"].strip()
            row["protein2"] = row["protein2"].strip()
            p1, p2 = row["protein1"], row["protein2"]
            key = sorted_pair(p1, p2)
            if key not in seen:
                seen.add(key)
                rows.append(row)
    print(f"  {len(rows):,} unique PPIs", file=sys.stderr)
    return rows


def write_ppi_csv(rows, path, empty_fields=("protein1", "protein2")):
    """Write PPI row dicts to CSV, preserving all columns from the input."""
    fieldnames = list(rows[0].keys()) if rows else empty_fields
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------------------
# Domain instance table I/O (DDI mode)
# ---------------------------------------------------------------------------

INSTANCE_COLUMNS = ["instance_id", "family", "clan", "protein_id", "start", "end", "taxon_id", "source_db"]


def read_instances(path):
    """Return list of row dicts from an instances.tsv."""
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_instances(rows, path):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=INSTANCE_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def sorted_pair(a, b):
    return (min(a, b), max(a, b))


def instances_by_family(rows):
    """Invert read_instances() output to {family: {instance_id}}."""
    members = {}
    for row in rows:
        members.setdefault(row["family"], set()).add(row["instance_id"])
    return members


def instance_parent(instance_id):
    """Return the parent protein of an instance id ({family}_{protein}_{start}_{end})."""
    return instance_id.rsplit("_", 3)[1]


def pair_candidates(fam1, fam2, members, available):
    """Return every instance pair of (fam1, fam2) within `available`; self-interactions include (i, i)."""
    # A family can be missing from instances.tsv (e.g. a dead Pfam accession).
    la = sorted(members.get(fam1, frozenset()) & available)
    if fam1 == fam2:
        return [(a, b) for i, a in enumerate(la) for b in la[i:]]
    lb = sorted(members.get(fam2, frozenset()) & available)
    return [(a, b) for a in la for b in lb]


def diverse_pick(pairs, k, parent_of, rng):
    """Prefer the least-used parent proteins, breaking ties in shuffled order."""
    order = sorted(pairs)
    rng.shuffle(order)
    heap = [(0, i) for i in range(len(order))]
    used, chosen = defaultdict(int), []
    while heap and len(chosen) < k:
        score, i = heapq.heappop(heap)
        a, b = order[i]
        pa, pb = parent_of[a], parent_of[b]
        current = used[pa] + used[pb]
        # Counts only increase, so a stale score is a lower bound.
        if current != score:
            heapq.heappush(heap, (current, i))
            continue
        chosen.append((a, b))
        used[pa] += 1
        used[pb] += 1
    return chosen


def expand_members(groups, members):
    """Return the union of the members of `groups`; identity when `members` is falsy (PPI mode)."""
    if not members:
        return set(groups)
    return {m for g in groups for m in members.get(g, ())}


def surviving_groups(ids, members):
    """Return the groups with a member in `ids`; identity when `members` is falsy (PPI mode)."""
    if not members:
        return set(ids)
    return {g for g, ms in members.items() if ms & ids}


# ---------------------------------------------------------------------------
# KaHIP partition I/O
# ---------------------------------------------------------------------------


def read_node_mapping(path):
    """Return {node_id (int, 1-indexed): protein_id}."""
    mapping = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            mapping[int(row["node_id"])] = row["protein_id"]
    return mapping


def read_partition(path):
    """Return list where element i is the partition of node (i+1)."""
    partitions = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                partitions.append(int(line))
    return partitions


def parse_kahip_partition(partition_path, node_mapping_path, instances=None):
    """Map proteins to partitions, or families via their clans in DDI mode."""
    nodes = read_node_mapping(node_mapping_path)
    partitions = read_partition(partition_path)
    # node_id is 1-indexed; partition_list is 0-indexed
    by_node = {node: partitions[i - 1] for i, node in nodes.items() if i - 1 < len(partitions)}
    if instances:
        return {r["family"]: by_node[r["clan"]] for r in instances}
    return by_node


def read_labelled_csv(path):
    """Return (pairs, labels) from a CSV with protein1, protein2, label columns."""
    pairs, labels = [], []
    with open(path) as fh:
        for row in csv.DictReader(fh):
            pairs.append((row["protein1"].strip(), row["protein2"].strip()))
            labels.append(int(row["label"]))
    return pairs, np.array(labels)


def read_family_pairs(path):
    """Return the sorted (family1, family2) pair per row, or None if the CSV has no family columns.

    Rows are in file order, so they line up with read_labelled_csv().
    """
    with open(path) as fh:
        reader = csv.DictReader(fh)
        cols = reader.fieldnames
        if "family1" not in cols or "family2" not in cols:
            return None
        pairs = []
        for row in reader:
            f1, f2 = row["family1"].strip(), row["family2"].strip()
            pairs.append(sorted_pair(f1, f2))
    return pairs


# ---------------------------------------------------------------------------
# Embeddings
# ---------------------------------------------------------------------------


def load_embeddings(path):
    """Return {protein_id: embedding_array} from an NPZ file."""
    raw = np.load(path, allow_pickle=False)
    return {k: raw[k] for k in raw.files}


# ---------------------------------------------------------------------------
# MultiQC sample naming
# ---------------------------------------------------------------------------

# MultiQC sorts rows alphabetically by Sample name. The <k> in mqc_sample() marks the split
# for bin/relabel_mqc.py, which replaces it with the run-wide row number in the report;
# mqc_category()'s prefix is the only thing ordering a per-dataset chart's bars.
# Every split name passed to these must be listed here (unknown names raise ValueError).
SPLIT_ORDER = ["train", "val", "test", "test_balanced", "test_realistic", "discarded"]


def mqc_sample(label, split):
    """Build a MultiQC Sample name for one dataset+split that sorts correctly."""
    return f"{label}_{SPLIT_ORDER.index(split) + 1}_{split}"


def mqc_category(name):
    """Same sort-key prefix as mqc_sample, for bar-chart categories that are
    already scoped to one dataset's own chart (no id_ qualification needed)."""
    return f"{SPLIT_ORDER.index(name) + 1}_{name}"


def write_neg_mqc(split_name, n_positives, n_negatives, gs_out, bar_out, id_):
    """General Statistics row and Positive vs Negative bar for one sampled split; shared by both negative
    samplers so every negative set shows up in both."""
    # Same 'id' across datasets lets MultiQC merge them into one table/plot;
    # Sample is dataset-qualified so rows don't collide across datasets.
    sample = mqc_sample(id_, split_name)
    with open(gs_out, "w") as fh:
        fh.write(
            "# id: 'neg_generalstats'\n"
            "# plot_type: 'generalstats'\n"
            "# pconfig:\n"
            "#     - ID:\n"
            "#         title: 'ID'\n"
            "#         description: 'Dataset ID, plus _<negative set> when the dataset has several'\n"
            "#     - n_positives:\n"
            "#         title: 'Positives'\n"
            "#         description: 'Positive pairs in the split'\n"
            "#         format: '{:,.0f}'\n"
            "#         scale: 'Blues'\n"
            "#     - n_negatives:\n"
            "#         title: 'Negatives'\n"
            "#         description: 'Sampled negatives for the split'\n"
            "#         format: '{:,.0f}'\n"
            "#         scale: 'Oranges'\n"
            "Sample\tID\tn_positives\tn_negatives\n"
            f"{sample}\t{id_}\t{n_positives}\t{n_negatives}\n"
        )

    with open(bar_out, "w") as fh:
        fh.write(
            "# id: 'pos_neg_bar'\n"
            "# section_name: 'Positive vs Negative Pairs'\n"
            "# description: 'Positive and sampled negative pairs per split, across every dataset.'\n"
            "# plot_type: 'bargraph'\n"
            "# pconfig:\n"
            "#     id: 'pos_neg_bar_plot'\n"
            "#     title: 'Positive vs Negative Pairs per Split'\n"
            "#     ylab: '# Pairs'\n"
            "Sample\tPositives\tNegatives\n"
            f"{sample}\t{n_positives}\t{n_negatives}\n"
        )
