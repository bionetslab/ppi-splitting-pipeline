#!/usr/bin/env python3
"""
Plot the positive/negative partner ratio of every node in DDI mode (ADR 0016).

Reads one manifest row per (dataset, negative set): label and the four split CSVs
(the *_instances.csv files with family1/family2 columns). Counts distinct positive and
distinct negative partners per node at instance, domain (family) and protein (parent)
level, and writes degree_ratio_mqc.html for MultiQC with two figures: a violin grid
of log2(observed / expected ratio), and the percentage of nodes left out because one
side has no partner.
"""

import argparse
import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from utils import instance_parent  # noqa: E402

SPLITS = ["train", "val", "test_balanced", "test_realistic"]
# test_realistic draws ten negatives per positive, as in bin/sample_negatives.py.
EXPECTED_RATIO = {"train": 1.0, "val": 1.0, "test_balanced": 1.0, "test_realistic": 1 / 10}
LEVELS = ["Instance", "Domain", "Protein"]
LEVEL_COLOURS = {"Instance": "#66C2A5", "Domain": "#FC8D62", "Protein": "#8DA0CB"}


def level_pair(row, level):
    if level == "Instance":
        return row["protein1"].strip(), row["protein2"].strip()
    if level == "Domain":
        return row["family1"].strip(), row["family2"].strip()
    return instance_parent(row["protein1"].strip()), instance_parent(row["protein2"].strip())


def partner_sets(rows, level):
    """{node: (positive partners, negative partners)}; a self pair adds the node once as its own partner."""
    partners = {}
    for row in rows:
        a, b = level_pair(row, level)
        side = 0 if int(row["label"]) == 1 else 1
        partners.setdefault(a, (set(), set()))[side].add(b)
        partners.setdefault(b, (set(), set()))[side].add(a)
    return partners


def ratio_stats(rows, level, expected):
    """(log2(observed / expected ratio) per eligible node, percentage of nodes left out)."""
    partners = partner_sets(rows, level)
    values = [math.log2(len(pos) / len(neg) / expected) for pos, neg in partners.values() if pos and neg]
    dropped = 100 * (len(partners) - len(values)) / len(partners) if partners else 0.0
    return values, dropped


def read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def read_manifest(path):
    """[(label, {split: csv path})] in manifest order."""
    entries = []
    with open(path) as fh:
        for line in fh:
            fields = line.split()
            if fields:
                entries.append((fields[0], dict(zip(SPLITS, fields[1:]))))
    return entries


def compute(entries):
    """{(label, split, level): (values, dropped %)}."""
    stats = {}
    for label, paths in entries:
        for split in SPLITS:
            rows = read_rows(paths[split])
            for level in LEVELS:
                stats[label, split, level] = ratio_stats(rows, level, EXPECTED_RATIO[split])
    return stats


def violin_figure(labels, stats):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(
        rows=len(LEVELS),
        cols=len(SPLITS),
        subplot_titles=[f"{level} / {split}" for level in LEVELS for split in SPLITS],
        shared_xaxes=True,
        vertical_spacing=0.08,
    )
    for r, level in enumerate(LEVELS, start=1):
        for c, split in enumerate(SPLITS, start=1):
            for label in labels:
                values = stats[label, split, level][0]
                # An empty group keeps its x slot through a single None value.
                fig.add_trace(
                    go.Violin(
                        x=[label] * len(values) if values else [label],
                        y=values if values else [None],
                        name=label,
                        meta={"level": level, "split": split, "label": label},
                        line_color=LEVEL_COLOURS[level],
                        box_visible=True,
                        meanline_visible=False,
                        points=False,
                        showlegend=False,
                        hovertemplate=f"{level} / {split}<br>{label}<br>log2 ratio: %{{y:.2f}}<extra></extra>",
                    ),
                    row=r,
                    col=c,
                )
            fig.add_hline(y=0, line_dash="dash", line_color="grey", row=r, col=c)
            fig.update_xaxes(categoryorder="array", categoryarray=labels, row=r, col=c)
    for r, level in enumerate(LEVELS, start=1):
        fig.update_yaxes(title_text=f"{level}: log2(obs / exp)", row=r, col=1)
    fig.update_layout(height=300 * len(LEVELS), margin=dict(l=60, r=20, t=40, b=40), autosize=True)
    return fig


def dropped_figure(labels, stats):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(
        rows=len(SPLITS),
        cols=len(labels),
        subplot_titles=[f"{split} / {label}" for split in SPLITS for label in labels],
        shared_yaxes=True,
        vertical_spacing=0.08,
    )
    for r, split in enumerate(SPLITS, start=1):
        for c, label in enumerate(labels, start=1):
            fig.add_trace(
                go.Bar(
                    x=LEVELS,
                    y=[stats[label, split, level][1] for level in LEVELS],
                    meta={"split": split, "label": label},
                    marker_color=[LEVEL_COLOURS[level] for level in LEVELS],
                    showlegend=False,
                    hovertemplate=f"{split} / {label}<br>%{{x}}: %{{y:.1f}} %<extra></extra>",
                ),
                row=r,
                col=c,
            )
        fig.update_yaxes(range=[0, 100], title_text=f"{split}: % left out", row=r, col=1)
    fig.update_layout(height=250 * len(SPLITS), margin=dict(l=60, r=20, t=40, b=40), autosize=True)
    return fig


def write_html(path, labels, stats):
    # MultiQC already loads Plotly; a second copy replaces it page-wide and recolours its bar plots.
    divs = [
        f.to_html(full_html=False, include_plotlyjs=False, config={"responsive": True})
        for f in (violin_figure(labels, stats), dropped_figure(labels, stats))
    ]
    with open(path, "w") as fh:
        fh.write(
            "<!--\n"
            "id: 'degree_ratio'\n"
            "section_name: 'Degree ratio per node and level'\n"
            "description: 'Top: per node, distinct positive partners divided by distinct negative partners, "
            "as log2 of observed over expected ratio (1 for train, val and test_balanced, 1/10 for test_realistic). "
            "Above 0 a node has more positive partners than its split predicts. Rows are instance, domain and "
            "protein level. Bottom: percentage of nodes left out because they have no positive or no negative partner.'\n"
            "-->\n"
        )
        fh.write("\n".join(divs))


def self_test():
    rows = [
        {"protein1": "F1_P1_1_9", "protein2": "F2_P2_1_9", "label": "1", "family1": "F1", "family2": "F2"},
        {"protein1": "F1_P1_1_9", "protein2": "F3_P3_1_9", "label": "0", "family1": "F1", "family2": "F3"},
        {"protein1": "F1_P1_1_9", "protein2": "F4_P4_1_9", "label": "0", "family1": "F1", "family2": "F4"},
        {"protein1": "F2_P2_1_9", "protein2": "F2_P2_1_9", "label": "0", "family1": "F2", "family2": "F2"},
        {"protein1": "F1_P1_20_30", "protein2": "F4_P4_1_9", "label": "0", "family1": "F1", "family2": "F4"},
    ]
    values, dropped = ratio_stats(rows, "Instance", 1.0)
    # F1_P1_1_9: 1 pos / 2 neg; F2_P2_1_9: 1 pos / 1 neg (self pair counts once); the other three have no positive.
    assert sorted(values) == [-1.0, 0.0], values
    assert dropped == 60.0, dropped
    values, dropped = ratio_stats(rows, "Domain", 1.0)
    # F1: {F2} / {F3, F4}; F2: {F1} / {F2}; F3 and F4 only negatives.
    assert sorted(values) == [-1.0, 0.0] and dropped == 50.0, (values, dropped)
    values, dropped = ratio_stats(rows, "Protein", 1.0)
    assert sorted(values) == [-1.0, 0.0] and dropped == 50.0, (values, dropped)

    realistic = [{"protein1": "A_PA_1_9", "protein2": "B_PB_1_9", "label": "1", "family1": "A", "family2": "B"}]
    realistic += [
        {"protein1": "A_PA_1_9", "protein2": f"N{i}_PN{i}_1_9", "label": "0", "family1": "A", "family2": f"N{i}"}
        for i in range(10)
    ]
    values, dropped = ratio_stats(realistic, "Instance", EXPECTED_RATIO["test_realistic"])
    assert values == [0.0], values
    assert math.isclose(dropped, 100 * 11 / 12), dropped
    print("self-test passed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", help="whitespace-separated rows: label train val test_balanced test_realistic")
    ap.add_argument("--mqc-order", default="", help="comma-joined display labels, in report order")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return
    if not args.manifest:
        ap.error("--manifest is required")
    entries = read_manifest(args.manifest)
    order = [s for s in args.mqc_order.split(",") if s]
    rank = {label: i for i, label in enumerate(order)}
    labels = sorted((label for label, _ in entries), key=lambda label: (rank.get(label, len(order)), label))
    write_html("degree_ratio_mqc.html", labels, compute(entries))
    print(f"Wrote degree_ratio_mqc.html for {len(labels)} (dataset, negative set) label(s)", file=sys.stderr)


if __name__ == "__main__":
    main()
