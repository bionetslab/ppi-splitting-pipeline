#!/usr/bin/env python3
"""
Apply the run-wide dataset order to the collected MultiQC files.

Runs inside MULTIQC, the only task that sees every dataset, so the order does not
enter the hash of the tasks that write the *_mqc.tsv / *_mqc.html files.

Copies every *_mqc file into --out, renumbering the Sample column of the TSVs
(zero-padded NN, so MultiQC's alphabetical row sort follows the order):
  "<label>_<k>_<split>[_<tail>]" -> "<NN>_<label>_<split>[_<tail>]"   (utils.mqc_sample)
  "<label>"                      -> "<N>_<label>"                     (dataset-level row)
  "<label> | <tail>"             -> "<N>_<label> | <tail>"            (robustness_summary.py)
and writes a MultiQC config whose report_section_order pins the section order.
"""

import argparse
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from utils import SPLIT_ORDER  # noqa: E402

# Sections merging every dataset's rows, in report order (ids as their writers set them).
SHARED_SECTIONS = [
    "pos_neg_bar",
    "classifier_metrics_test_balanced",  # train_classifier.py: classifier_metrics_<test set>
    "classifier_metrics_test_realistic",
    "classifier_metrics_test_balanced_family",
    "classifier_metrics_test_realistic_family",
    "ddi_examples_stats",
    "ddi_examples_ilp",
    "ddi_expand_stats",
    "neg_ilp_diagnostics",
    "neg_ilp_residuals",
]
# One section per dataset, id "<kind>_<label>"; each kind lists the datasets in order.
DATASET_KINDS = ["split_bar", "bias_scatter", "similarity_heatmap"]


def build_renames(order):
    """Every Sample name the writers can produce -> its renumbered form.
    Returns (exact, prefixed): dataset and split names, and the split names alone,
    longest first, for per-protein rows "<split name>_<protein>"."""
    dataset_width = len(str(len(order)))
    split_width = len(str(len(order) * len(SPLIT_ORDER)))
    exact, split_names = {}, {}
    for i, label in enumerate(order):
        exact[label] = f"{i + 1:0{dataset_width}d}_{label}"
        for k, split in enumerate(SPLIT_ORDER, start=1):
            split_names[f"{label}_{k}_{split}"] = f"{i * len(SPLIT_ORDER) + k:0{split_width}d}_{label}_{split}"
    exact.update(split_names)
    # The split number in the key keeps "a_1_train" from matching inside "a_b_1_train".
    prefixed = sorted(split_names.items(), key=lambda kv: len(kv[0]), reverse=True)
    return exact, prefixed


def rename(sample, exact, prefixed):
    if sample in exact:
        return exact[sample]
    for old, new in prefixed:
        if sample.startswith(old + "_"):
            return new + sample[len(old) :]
    label, sep, tail = sample.partition(" | ")
    if sep and label in exact:
        return exact[label] + sep + tail
    return sample  # utils.mqc_category() values and other rows carry no label


def rewrite_tsv(lines, exact, prefixed):
    """Renumber the Sample column; comment lines and the header row pass through."""
    out, seen_header = [], False
    for line in lines:
        if line.startswith("#"):
            out.append(line)
            continue
        if not seen_header:
            seen_header = True
            out.append(line)
            continue
        fields = line.rstrip("\n").split("\t")
        fields[0] = rename(fields[0], exact, prefixed)
        out.append("\t".join(fields) + "\n")
    return out


def write_config(path, order):
    """report_section_order: general stats, shared sections, then each per-dataset kind in dataset order.
    Ids of sections a run does not produce are listed too; MultiQC ignores them."""
    ranked = list(SHARED_SECTIONS)
    for kind in DATASET_KINDS:
        ranked += [f"{kind}_{label}" for label in order]
        if kind == "bias_scatter":
            ranked.append("degree_ratio")  # run-wide DDI section, ADR 0016
    # Base well above MultiQC's defaults (10, 20, ...) so no unlisted section ties; higher renders first.
    base, step = 100000, 10
    with open(path, "w") as fh:
        fh.write("# Generated per run by bin/relabel_mqc.py -- do not edit.\n")
        fh.write("report_section_order:\n")
        fh.write(f"  general_stats:\n    order: {base + step}\n")
        for i, sid in enumerate(ranked):
            fh.write(f"  {sid}:\n    order: {base - i * step}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("source", help="directory holding the collected *_mqc.tsv / *_mqc.html files")
    ap.add_argument("--out", required=True, help="directory to write the rewritten tree into")
    ap.add_argument("--mqc-order", default="", help="comma-joined display labels, in report order (main.nf)")
    ap.add_argument("--config", required=True, help="MultiQC config to write (report_section_order)")
    args = ap.parse_args()

    order = [s.strip() for s in args.mqc_order.split(",") if s.strip()]
    exact, prefixed = build_renames(order)

    src_root, out_root = os.path.abspath(args.source), os.path.abspath(args.out)
    n_files = 0
    for dirpath, dirnames, filenames in os.walk(src_root):
        # Never descend into our own output, and skip Nextflow's task files.
        dirnames[:] = [d for d in dirnames if os.path.join(dirpath, d) != out_root and not d.startswith(".")]
        for name in filenames:
            if not name.endswith(("_mqc.tsv", "_mqc.html")):
                continue
            # Copies, never in place: the staged inputs link into upstream tasks' cached outputs.
            src = os.path.join(dirpath, name)
            dst = os.path.join(out_root, os.path.relpath(src, src_root))
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            if name.endswith("_mqc.tsv"):
                with open(src) as fh:
                    lines = rewrite_tsv(fh.readlines(), exact, prefixed)
                with open(dst, "w") as fh:
                    fh.writelines(lines)
            else:
                shutil.copyfile(src, dst)
            n_files += 1

    write_config(args.config, order)
    print(f"Relabelled {n_files} MultiQC file(s), {len(order)} dataset(s): {', '.join(order)}", file=sys.stderr)


if __name__ == "__main__":
    main()
