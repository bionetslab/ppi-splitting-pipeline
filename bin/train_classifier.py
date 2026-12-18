#!/usr/bin/env python3
"""
Train a RandomForest PPI classifier with limited hyperparameter tuning.

Feature construction: concatenation of the two sorted protein embeddings.
Sorting by protein ID ensures the feature vector is the same regardless of
the order in which the pair appears in the CSV.

Hyperparameter search: 3 pre-defined configs (max_depth 5/10/30, max_samples 0.2)
evaluated by AUROC on val set. The best config is retrained on train+val, then
evaluated on both test sets.

DDI mode (CSV carries family1/family2): rows are domain-instance pairs, and the
predictions are additionally averaged per family pair and scored in a second table.
The config is then picked by the family-level val AUROC, so family pairs with many
sampled instance pairs do not dominate the choice.
"""

import argparse
import os
import sys

import numpy as np
from sklearn.ensemble import RandomForestClassifier

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import load_embeddings, read_family_pairs, read_labelled_csv
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    f1_score,
    matthews_corrcoef,
    precision_score,
    recall_score,
    roc_auc_score,
)

HP_CONFIGS = [
    {"n_estimators": 100, "max_depth": 5, "max_samples": 0.2},
    {"n_estimators": 100, "max_depth": 10, "max_samples": 0.2},
    {"n_estimators": 100, "max_depth": 30, "max_samples": 0.2},
]


def build_X(pairs, labels, embeddings):
    """Return (X, y, kept indices), dropping pairs where either protein is missing."""
    rows, y, kept = [], [], []
    skipped = 0
    for i, ((p1, p2), label) in enumerate(zip(pairs, labels)):
        a, b = (p1, p2) if p1 <= p2 else (p2, p1)
        if a in embeddings and b in embeddings:
            rows.append(np.concatenate([embeddings[a], embeddings[b]]))
            y.append(label)
            kept.append(i)
        else:
            skipped += 1
    if skipped:
        print(f"  skipped {skipped} pairs with missing embeddings", file=sys.stderr)
    return np.array(rows), np.array(y), kept


def compute_metrics(y_true, y_prob):
    y_pred = (y_prob >= 0.5).astype(int)
    return {
        "auroc": roc_auc_score(y_true, y_prob),
        "auprc": average_precision_score(y_true, y_prob),
        "f1": f1_score(y_true, y_pred, zero_division=0),
        "mcc": matthews_corrcoef(y_true, y_pred),
        "precision": precision_score(y_true, y_pred, zero_division=0),
        "recall": recall_score(y_true, y_pred, zero_division=0),
        "accuracy": accuracy_score(y_true, y_pred),
    }


def aggregate_families(y_true, y_prob, fam_pairs):
    """Return (y, prob): mean example probability per (family pair, label)."""
    groups = {}
    for label, prob, fam in zip(y_true, y_prob, fam_pairs):
        groups.setdefault((fam, int(label)), []).append(float(prob))
    keys = sorted(groups)
    y = np.array([label for _, label in keys])
    prob = np.array([float(np.mean(groups[k])) for k in keys])
    return y, prob


def val_auroc(clf, X_val, y_val, val_fams, val_kept):
    """Val AUROC per example, or per (family pair, label) when val_fams is given."""
    prob = clf.predict_proba(X_val)[:, 1]
    if val_fams is None:
        return roc_auc_score(y_val, prob)
    return roc_auc_score(*aggregate_families(y_val, prob, [val_fams[i] for i in val_kept]))


def write_mqc(results, id_, family=False):
    """One table per test split (test_balanced / test_realistic), each
    merging across datasets -- keeps either table from getting cluttered
    with the other's rows, matching the split evaluation of the two test
    sets."""
    cols = ["auroc", "auprc", "f1", "mcc", "precision", "recall", "accuracy"]
    description = (
        "Predictions averaged over each DDIs instance pairs, scored per domain family pair"
        if family
        else "RandomForest classifier. Hyperparameters tuned on val AUROC, per family pair in DDI mode "
        "(3 configs: max_depth 5/10/30, max_samples 0.2), then retrained on train+val."
    )
    ddi_header = "#     DDIs:       {description: 'Family pairs scored', format: '{:,.0f}'}\n" if family else ""
    for name, metrics, *counts in results:
        table_id = f"classifier_metrics_{name}" + ("_family" if family else "")
        with open(f"{table_id}_mqc.tsv", "w") as fh:
            fh.write(
                f"# id: '{table_id}'\n"
                f"# section_name: 'Classifier Performance{', DDI level' if family else ''} ({name})'\n"
                f"# description: '{description}'\n"
                "# plot_type: 'table'\n"
                "# pconfig:\n"
                f"#     id: '{table_id}_table'\n"
                f"#     title: 'RF Classifier - {name} Test Performance{' (per DDI)' if family else ''}'\n"
                "# headers:\n"
                "#     ID:         {description: 'Dataset ID'}\n"
                f"{ddi_header}"
                "#     AUROC:      {format: '{:.4f}'}\n"
                "#     AUPRC:      {format: '{:.4f}'}\n"
                "#     F1:         {format: '{:.4f}'}\n"
                "#     MCC:        {format: '{:.4f}'}\n"
                "#     Precision:  {format: '{:.4f}'}\n"
                "#     Recall:     {format: '{:.4f}'}\n"
                "#     Accuracy:   {format: '{:.4f}'}\n"
                "Sample\tID\t" + ("DDIs\t" if family else "") + "AUROC\tAUPRC\tF1\tMCC\tPrecision\tRecall\tAccuracy\n"
            )
            # metrics is None for an empty or single-class split: blank cells.
            row = "\t".join("" if metrics is None else f"{metrics[c]:.4f}" for c in cols)
            if family:
                row = f"{counts[0]}\t{row}"
            fh.write(f"{id_}\t{id_}\t{row}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--train", required=True)
    ap.add_argument("--val", required=True)
    ap.add_argument("--test_balanced", required=True)
    ap.add_argument("--test_realistic", required=True)
    ap.add_argument("--embeddings", required=True)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--id", required=True, help="Dataset ID, for MultiQC tagging")
    args = ap.parse_args()

    print("Loading embeddings ...", file=sys.stderr)
    embeddings = load_embeddings(args.embeddings)
    print(f"  {len(embeddings)} proteins", file=sys.stderr)

    results, family_results = train_and_evaluate(
        args.train, args.val, args.test_balanced, args.test_realistic, embeddings, args.seed
    )
    write_mqc(results, args.id)
    if family_results:
        write_mqc(family_results, args.id, family=True)


def train_and_evaluate(train, val, test_balanced, test_realistic, embeddings, seed):
    """Tune on val, retrain on train+val, return ([(test split, metrics or None)], [(test split, DDI metrics, DDIs)])."""
    train_pairs, y_train = read_labelled_csv(train)
    val_pairs, y_val = read_labelled_csv(val)

    X_train, y_train, _ = build_X(train_pairs, y_train, embeddings)
    X_val, y_val, val_kept = build_X(val_pairs, y_val, embeddings)
    val_fams = read_family_pairs(val)

    # Hyperparameter search on val AUROC; an empty val split falls back to the first config.
    if len(X_val) == 0:
        print("Val split is empty -- skipping tuning, using the first config", file=sys.stderr)
        best_cfg, best_auroc = HP_CONFIGS[0], float("nan")
    else:
        print("Tuning hyperparameters ...", file=sys.stderr)
        best_auroc, best_cfg = -1.0, None
        for cfg in HP_CONFIGS:
            clf = RandomForestClassifier(**cfg, random_state=seed, n_jobs=-1)
            clf.fit(X_train, y_train)
            auroc = val_auroc(clf, X_val, y_val, val_fams, val_kept)
            print(f"  {cfg}  →  val AUROC{'' if val_fams is None else ' per family pair'} {auroc:.4f}", file=sys.stderr)
            if auroc > best_auroc:
                best_auroc, best_cfg = auroc, cfg

        print(f"Best: {best_cfg}  (val AUROC {best_auroc:.4f})", file=sys.stderr)

    # Retrain on train + val combined (an empty split is a (0,)-shaped array).
    X_all = np.concatenate([X_train, X_val]) if len(X_val) else X_train
    y_all = np.concatenate([y_train, y_val]) if len(y_val) else y_train
    final_clf = RandomForestClassifier(**best_cfg, random_state=seed, n_jobs=-1)
    final_clf.fit(X_all, y_all)

    # Evaluate on both test sets
    results, family_results = [], []
    for name, path in [("test_balanced", test_balanced), ("test_realistic", test_realistic)]:
        pairs, y_test_raw = read_labelled_csv(path)
        X_test, y_test, kept = build_X(pairs, y_test_raw, embeddings)
        # None for a PPI-mode CSV.
        fam_pairs = read_family_pairs(path)
        # An empty or single-class split has no AUROC: report a blank row.
        if len(X_test) == 0 or len(set(y_test.tolist())) < 2:
            reason = "empty" if len(X_test) == 0 else "single-class"
            print(f"{name}: {reason} -- no metrics computed", file=sys.stderr)
            results.append((name, None))
            if fam_pairs is not None:
                n_ddis = len({(fam_pairs[i], int(label)) for i, label in zip(kept, y_test)})
                family_results.append((name, None, n_ddis))
            continue
        y_prob = final_clf.predict_proba(X_test)[:, 1]
        metrics = compute_metrics(y_test, y_prob)
        results.append((name, metrics))
        print(
            f"{name}: " + "  ".join(f"{k}={v:.4f}" for k, v in metrics.items()),
            file=sys.stderr,
        )

        if fam_pairs is None:
            continue
        y_fam, prob_fam = aggregate_families(y_test, y_prob, [fam_pairs[i] for i in kept])
        fam_metrics = compute_metrics(y_fam, prob_fam)
        family_results.append((name, fam_metrics, len(y_fam)))
        print(
            f"{name} (per DDI, {len(y_fam)} family pairs from {len(y_test)} examples): "
            + "  ".join(f"{k}={v:.4f}" for k, v in fam_metrics.items()),
            file=sys.stderr,
        )

    return results, family_results


if __name__ == "__main__":
    main()
