#!/usr/bin/env python3
"""Shared I/O utilities for PPI pipeline scripts."""

import csv
import sys

import numpy as np

# ---------------------------------------------------------------------------
# FASTA I/O
# ---------------------------------------------------------------------------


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
            key = (min(p1, p2), max(p1, p2))
            if key not in seen:
                seen.add(key)
                rows.append(row)
    print(f"  {len(rows):,} unique PPIs", file=sys.stderr)
    return rows


def write_ppi_csv(rows, path):
    """Write PPI row dicts to CSV, preserving all columns from the input."""
    fieldnames = list(rows[0].keys()) if rows else ["protein1", "protein2"]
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


def instances_by_family(rows):
    """Invert read_instances() output to {family: {instance_id}}."""
    members = {}
    for row in rows:
        members.setdefault(row["family"], set()).add(row["instance_id"])
    return members


def instance_parent(instance_id):
    """Return the parent protein of an instance id ({family}_{protein}_{start}_{end})."""
    return instance_id.rsplit("_", 3)[1]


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


def read_labelled_csv(path):
    """Return (pairs, labels) from a CSV with protein1, protein2, label columns."""
    pairs, labels = [], []
    with open(path) as fh:
        for row in csv.DictReader(fh):
            pairs.append((row["protein1"].strip(), row["protein2"].strip()))
            labels.append(int(row["label"]))
    return pairs, np.array(labels)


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
            "#         description: 'Positive PPIs in the split'\n"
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
            "#     title: 'Positive vs Negative PPIs per Split'\n"
            "#     ylab: '# Pairs'\n"
            "Sample\tPositives\tNegatives\n"
            f"{sample}\t{n_positives}\t{n_negatives}\n"
        )
