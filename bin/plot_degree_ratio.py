#!/usr/bin/env python3
"""
Plot the fraction of positive partners per node for MultiQC.

Read the four split CSVs per manifest label and write degree_ratio_mqc.html.
Show proteins for PPI and instances, domain families and parent proteins for DDI.
"""

import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from utils import instance_parent  # noqa: E402

SPLITS = ["train", "val", "test_balanced", "test_realistic"]
LEVEL_COLOURS = {"Instance": "#66C2A5", "Domain": "#FC8D62", "Protein": "#8DA0CB"}


def level_pair(row, level, ddi):
    if not ddi or level == "Instance":
        return row["protein1"].strip(), row["protein2"].strip()
    if level == "Domain":
        return row["family1"].strip(), row["family2"].strip()
    return instance_parent(row["protein1"].strip()), instance_parent(row["protein2"].strip())


def partner_sets(rows, level, ddi):
    """{node: (positive partners, negative partners)}; a self pair adds the node once as its own partner."""
    partners = {}
    for row in rows:
        a, b = level_pair(row, level, ddi)
        side = 0 if int(row["label"]) == 1 else 1
        partners.setdefault(a, (set(), set()))[side].add(b)
        partners.setdefault(b, (set(), set()))[side].add(a)
    return partners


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


def compute(entries, levels, ddi):
    """{(label, split, level): fractions}."""
    stats = {}
    for label, paths in entries:
        for split in SPLITS:
            rows = read_rows(paths[split])
            for level in levels:
                partners = partner_sets(rows, level, ddi)
                stats[label, split, level] = [len(pos) / (len(pos) + len(neg)) for pos, neg in partners.values()]
    return stats


def violin_figure(labels, stats, levels):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(
        rows=len(levels),
        cols=len(SPLITS),
        subplot_titles=SPLITS * len(levels),
        shared_xaxes=True,
        vertical_spacing=0.08,
    )
    for r, level in enumerate(levels, start=1):
        for c, split in enumerate(SPLITS, start=1):
            for label in labels:
                values = stats[label, split, level]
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
                        spanmode="hard",
                        showlegend=False,
                        hovertemplate=f"{level} / {split}<br>{label}<br>Fraction of positives: %{{y:.2f}}<extra></extra>",
                    ),
                    row=r,
                    col=c,
                )
            expected = 1 / 11 if split == "test_realistic" else 1 / 2
            fig.add_hline(y=expected, line_dash="dash", line_color="grey", row=r, col=c)
            fig.update_xaxes(categoryorder="array", categoryarray=labels, row=r, col=c)
    for r, level in enumerate(levels, start=1):
        fig.update_yaxes(title_text=f"{level}: Fraction of positives", row=r, col=1)
    fig.update_yaxes(range=[0, 1])
    fig.update_layout(height=300 * len(levels), margin=dict(l=60, r=20, t=40, b=40), autosize=True)
    return fig


def write_html(path, fig):
    # MultiQC already loads Plotly; a second copy replaces it page-wide and recolours its bar plots.
    with open(path, "w") as fh:
        fh.write(
            "<!--\n"
            "id: 'degree_ratio'\n"
            "section_name: 'Fraction of positives per node'\n"
            "description: 'For each node, divide the number of distinct positive partners by the sum of "
            "the distinct positive and negative partner counts. Dashed lines mark the expected fraction "
            "(1/11 for test_realistic, 1/2 otherwise).'\n"
            "-->\n"
        )
        fh.write(fig.to_html(full_html=False, include_plotlyjs=False, config={"responsive": True}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--manifest", required=True, help="whitespace-separated rows: label train val test_balanced test_realistic"
    )
    ap.add_argument("--mqc-order", default="", help="comma-joined display labels, in report order")
    ap.add_argument("--ddi", action="store_true", help="plot instance, domain and parent protein levels")
    args = ap.parse_args()
    levels = ["Instance", "Domain", "Protein"] if args.ddi else ["Protein"]
    entries = read_manifest(args.manifest)
    order = [s for s in args.mqc_order.split(",") if s]
    rank = {label: i for i, label in enumerate(order)}
    labels = sorted((label for label, _ in entries), key=lambda label: (rank.get(label, len(order)), label))
    stats = compute(entries, levels, args.ddi)
    write_html("degree_ratio_mqc.html", violin_figure(labels, stats, levels))
    print(f"Wrote degree_ratio_mqc.html for {len(labels)} (dataset, negative set) label(s)", file=sys.stderr)


if __name__ == "__main__":
    main()
