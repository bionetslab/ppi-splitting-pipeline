#!/usr/bin/env python3
"""
Bias analysis: utility and detectability for one PPI dataset attribute.

Run once per attribute (--attribute flag); Nextflow calls this in parallel for
all attributes.

Attributes
----------
sequence_similarity           – BLAST pident between the pair, normalised to [0,1]
embedding_similarity          – cosine similarity of the two protein embeddings
functional_relatedness_BP/MF/CC – Jaccard similarity of GO term sets
self_interactions             – 1 if both nodes are identical, 0 otherwise
same species                  – 1 if both proteins belong to the same species, 0 otherwise
topology_shortcut             – the two nodes' positive rate among the training split's own pairs
taxon_shortcut                – the two proteins' taxa's positive rate among the training split's own pairs
parent_degree                 – DDI mode only: how often this pair's parent proteins are reused
domain_cooccurrence           – DDI mode only: log1p of the proteins carrying both Pfam families

DDI mode is detected from the CSV's family1/family2 columns. functional_relatedness_*,
self_interactions and topology_shortcut then act on the family pair instead of the instance pair.

Utility       = NMI(A; Y) = MI / sqrt(H(A)·H(Y)), MI estimated by sklearn kNN, H(A) by histogram
Detectability = Spearman ρ of a Ridge regressor predicting A from the pair embedding X

Output
------
{attribute}_bias_mqc.tsv  – MultiQC table with splits as rows
"""

import argparse
import csv
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.feature_selection import mutual_info_classif

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import instance_parent, load_embeddings, read_family_pairs, read_labelled_csv


def build_pair_X(pairs, embeddings):
    """Return (X, mask) where mask[i]=True when both proteins have embeddings."""
    rows, mask = [], []
    for p1, p2 in pairs:
        a, b = (p1, p2) if p1 <= p2 else (p2, p1)
        if a in embeddings and b in embeddings:
            rows.append(np.concatenate([embeddings[a], embeddings[b]]))
            mask.append(True)
        else:
            mask.append(False)
    X = np.array(rows, dtype=np.float32) if rows else np.empty((0, 0), dtype=np.float32)
    return X, np.array(mask, dtype=bool)


def parse_blast_pident(path):
    """Return {prot: {other_prot: max_pident}} from BLAST outfmt-6 with pident at col 4."""
    sim = defaultdict(dict)
    with open(path) as fh:
        for line in fh:
            cols = line.rstrip().split("\t")
            if len(cols) < 5:
                continue
            q = cols[0]
            s = cols[1]
            if q == s:
                continue
            try:
                pident = float(cols[4])
            except ValueError:
                continue
            if pident > sim[q].get(s, -1):
                sim[q][s] = pident
            if pident > sim[s].get(q, -1):
                sim[s][q] = pident
    return sim


def seq_sim_within_pair(pairs, blast_sim):
    """BLAST pident between the two proteins in each pair, normalised to [0, 1]."""
    A = []
    for p1, p2 in pairs:
        pident = blast_sim.get(p1, {}).get(p2, 0.0)
        A.append(pident / 100.0)
    return np.array(A, dtype=np.float32)


def emb_sim_within_pair(pairs, embeddings):
    """Cosine similarity between the two individual protein embeddings in each pair."""
    sims = []
    for p1, p2 in pairs:
        e1, e2 = embeddings[p1], embeddings[p2]
        n1, n2 = np.linalg.norm(e1), np.linalg.norm(e2)
        sims.append(float(np.dot(e1, e2) / (n1 * n2)) if n1 > 0 and n2 > 0 else 0.0)
    return np.array(sims, dtype=np.float32)


def load_go_annotations(path):
    """Return {protein_id: {BP/MF/CC: frozenset[go_term]}} from the four-column TSV."""
    result = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            acc = row["protein_id"].strip()
            result[acc] = {
                cat: frozenset(t.strip() for t in row[col].strip().split(";") if t.strip())
                for cat, col in [("BP", "go_bp"), ("MF", "go_mf"), ("CC", "go_cc")]
            }
    return result


def self_interactions(pairs):
    """1 if both proteins in the pair are identical, 0 otherwise."""
    return np.array([1.0 if p1 == p2 else 0.0 for p1, p2 in pairs], dtype=np.float32)


def parent_degree(pairs):
    """Mean degree of the two parent proteins among this split's own pairs (DDI mode only).

    A self-pair counts its parent twice, as in build_train_degree_ratio().
    """
    parents = [(instance_parent(p1), instance_parent(p2)) for p1, p2 in pairs]
    deg = defaultdict(int)
    for a, b in parents:
        deg[a] += 1
        deg[b] += 1

    return np.array([(deg[a] + deg[b]) / 2.0 for a, b in parents], dtype=np.float32)


def load_species(path):
    """Return {protein_id: taxon_id} from the two-column TSV written by fetch_data.py."""
    mapping = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            mapping[row["protein_id"].strip()] = row["taxon_id"].strip()
    return mapping


def same_species_indicator(pairs, species_map):
    """1 if both proteins in the pair belong to the same species, 0 otherwise."""
    A = []
    for p1, p2 in pairs:
        t1 = species_map.get(p1, "")
        t2 = species_map.get(p2, "")
        A.append(1.0 if t1 and t2 and t1 == t2 else 0.0)
    return np.array(A, dtype=np.float32)


def taxon_pairs(pairs, species_map):
    return [(species_map.get(p1), species_map.get(p2)) for p1, p2 in pairs]


def load_cooccurrence(path):
    """Return {(family1, family2): proteins carrying both} from fetch_domains.py's cooccurrence.tsv."""
    with open(path) as fh:
        return {(r["family1"], r["family2"]): int(r["proteins"]) for r in csv.DictReader(fh, delimiter="\t")}


def domain_cooccurrence(pairs, counts):
    return np.array([np.log1p(counts.get(tuple(sorted(p)), 0)) for p in pairs], dtype=np.float32)


def build_train_degree_ratio(train_pairs, train_labels):
    """Return {node: pos_degree / (pos_degree + neg_degree)} from the
    training split's own labelled pairs. A node absent from training has
    no entry (undefined, not zero)."""
    pos = defaultdict(int)
    neg = defaultdict(int)
    for (p1, p2), y in zip(train_pairs, train_labels):
        bucket = pos if y == 1 else neg
        bucket[p1] += 1
        bucket[p2] += 1
    ratio = {}
    for p in set(pos) | set(neg):
        total = pos[p] + neg[p]
        if total > 0:
            ratio[p] = pos[p] / total
    return ratio


def topology_shortcut(pairs, train_degree_ratio):
    """Per pair, how exploitable the "topology shortcut" is: each endpoint's
    training positive-rate pos_degree_in_training(p)/pos_plus_neg_degree_in_training(p),
    using whichever endpoint(s) occurred in training (averaged if both did).
    NaN if neither endpoint occurred in training -- the caller drops those
    pairs, since the shortcut can't apply to a wholly-unseen pair."""
    A = []
    for p1, p2 in pairs:
        r1 = train_degree_ratio.get(p1)
        r2 = train_degree_ratio.get(p2)
        if r1 is None and r2 is None:
            A.append(np.nan)
        elif r1 is None:
            A.append(r2)
        elif r2 is None:
            A.append(r1)
        else:
            A.append((r1 + r2) / 2.0)
    return np.array(A, dtype=np.float32)


# sklearn's kNN MI estimator ignores every sample whose class has only one member.
MIN_PER_CLASS = 2


def smallest_class(y):
    """Size of the least-populated label in y; 0 if fewer than two labels are present."""
    counts = np.unique(y, return_counts=True)[1]
    if len(counts) < 2:
        return 0
    return int(np.min(counts))


def _prepare_split(pairs, y, embeddings):
    """Return (X, filtered_pairs, filtered_y, mask) keeping only pairs with embeddings."""
    X, mask = build_pair_X(pairs, embeddings)
    return X, [p for p, ok in zip(pairs, mask) if ok], y[mask], mask


def func_relatedness(pairs, go_anns, category):
    """Jaccard index of GO term sets for one category per pair; 0.0 if union is empty."""
    empty = frozenset()
    sims = []
    for p1, p2 in pairs:
        s1 = go_anns.get(p1, {}).get(category, empty)
        s2 = go_anns.get(p2, {}).get(category, empty)
        union_size = len(s1 | s2)
        sims.append(len(s1 & s2) / union_size if union_size > 0 else 0.0)
    return np.array(sims, dtype=np.float32)


def _entropy(counts):
    """Shannon entropy in nats; ignores zero-count bins."""
    c = counts[counts > 0].astype(float)
    p = c / c.sum()
    return float(-np.sum(p * np.log(p)))


def analyse(A, X, y, name, seed=42, n_bins=10):
    """Return dict with nmi, related, detectability (train-set Spearman ρ).

    NMI = MI(A; Y) / sqrt(H(A) · H(Y)) — symmetric, bounded in [0, 1].
    H(A) is estimated by binning A into n_bins equal-width histogram bins
    (or using unique values directly when A is already discrete).
    """
    discrete_features = name == "self_interactions"
    mi = float(mutual_info_classif(A.reshape(-1, 1), y, discrete_features=discrete_features, random_state=seed)[0])

    _, y_counts = np.unique(y, return_counts=True)
    h_y = _entropy(y_counts)

    if discrete_features:
        _, a_counts = np.unique(A, return_counts=True)
    else:
        a_counts, _ = np.histogram(A, bins=n_bins)
    h_a = _entropy(a_counts)

    denom = np.sqrt(h_a * h_y)
    nmi = float(np.clip(mi / denom, 0.0, 1.0)) if denom > 0 else 0.0
    print(f"    NMI(A;Y) = {nmi:.4f}  (related? {'Yes' if nmi > 0 else 'No'})", file=sys.stderr)

    if X.shape[0] < 10:
        detectability = 0.0
    else:
        reg = Ridge(alpha=1.0, solver="cholesky", random_state=seed, max_iter=1000)
        reg.fit(X, A)
        detectability = float(spearmanr(A, reg.predict(X))[0])

    return {"nmi": nmi, "related": nmi > 0, "detectability": detectability}


ATTRIBUTES = {
    "sequence_similarity": lambda pairs, ctx: seq_sim_within_pair(pairs, ctx["blast_sim"]),
    "embedding_similarity": lambda pairs, ctx: emb_sim_within_pair(pairs, ctx["embeddings"]),
    "functional_relatedness_BP": lambda pairs, ctx: func_relatedness(ctx["node_pairs"], ctx["go"], "BP"),
    "functional_relatedness_MF": lambda pairs, ctx: func_relatedness(ctx["node_pairs"], ctx["go"], "MF"),
    "functional_relatedness_CC": lambda pairs, ctx: func_relatedness(ctx["node_pairs"], ctx["go"], "CC"),
    "same_species": lambda pairs, ctx: same_species_indicator(pairs, ctx["species"]),
    # Node pair: proteins in PPI mode, Pfam families in DDI mode.
    "self_interactions": lambda pairs, ctx: self_interactions(ctx["node_pairs"]),
    "topology_shortcut": lambda pairs, ctx: topology_shortcut(ctx["node_pairs"], ctx["train_degree_ratio"]),
    "taxon_shortcut": lambda pairs, ctx: topology_shortcut(
        taxon_pairs(pairs, ctx["species"]), ctx["train_taxon_ratio"]
    ),
    # DDI mode only.
    "parent_degree": lambda pairs, ctx: parent_degree(pairs),
    "domain_cooccurrence": lambda pairs, ctx: domain_cooccurrence(ctx["node_pairs"], ctx["cooccurrence"]),
}


def write_mqc(attribute, results):
    fname = f"{attribute}_bias_mqc.tsv"
    with open(fname, "w") as fh:
        fh.write(
            f"# id: 'bias_{attribute}'\n"
            f"# section_name: 'Bias: {attribute}'\n"
            f"# description: 'Utility NMI(A;Y) = MI/sqrt(H(A)·H(Y)) and detectability (Ridge Spearman ρ) for {attribute}.'\n"
            "# plot_type: 'table'\n"
            "# pconfig:\n"
            f"#     id: 'bias_{attribute}_table'\n"
            f"#     title: 'Bias: {attribute}'\n"
            "# headers:\n"
            "#     'NMI(A;Y)':                    {format: '{:.4f}'}\n"
            "#     'Detectability (Spearman ρ)':   {format: '{:.4f}'}\n"
            "Split\tNMI(A;Y)\tRelated?\tDetectability (Spearman ρ)\n"
        )
        for split, r in results:
            fh.write(f"{split}\t{r['nmi']:.4f}\t{'Yes' if r['related'] else 'No'}\t{r['detectability']:.4f}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--attribute", required=True, choices=list(ATTRIBUTES), help="attribute to analyse")
    ap.add_argument("--train", required=True)
    ap.add_argument("--val", required=True)
    ap.add_argument("--test_balanced", required=True)
    ap.add_argument("--test_realistic", required=True)
    ap.add_argument("--blast", required=True)
    ap.add_argument("--embeddings", required=True)
    ap.add_argument(
        "--go_annotations",
        default=None,
        help="go_annotations.tsv from fetch_data; required for the functional_relatedness_* attributes",
    )
    ap.add_argument(
        "--species", default=None, help="species.tsv from fetch_data; required for same_species and taxon_shortcut"
    )
    ap.add_argument(
        "--cooccurrence", default=None, help="cooccurrence.tsv from fetch_domains; required for domain_cooccurrence"
    )
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    print(f"=== {args.attribute} ===", file=sys.stderr)

    compute = ATTRIBUTES[args.attribute]

    # Load data ---------------------------------------------------------------
    print("Loading embeddings ...", file=sys.stderr)
    embeddings = load_embeddings(args.embeddings)

    blast_sim = None
    if args.attribute == "sequence_similarity":
        print("Parsing BLAST similarities ...", file=sys.stderr)
        blast_sim = parse_blast_pident(args.blast)

    go_anns = None
    if args.attribute.startswith("functional_relatedness"):
        go_anns = load_go_annotations(args.go_annotations)

    species = None
    if args.attribute in ("same_species", "taxon_shortcut"):
        if args.species is None:
            sys.exit(f"--species is required for the {args.attribute} attribute")
        species = load_species(args.species)

    train_taxon_ratio = None
    if args.attribute == "taxon_shortcut":
        train_pairs, train_y = read_labelled_csv(args.train)
        train_taxon_ratio = build_train_degree_ratio(taxon_pairs(train_pairs, species), train_y)

    cooccurrence = load_cooccurrence(args.cooccurrence) if args.attribute == "domain_cooccurrence" else None

    train_degree_ratio, train_fams = None, None
    if args.attribute == "topology_shortcut":
        train_pairs, train_y = read_labelled_csv(args.train)
        train_fams = read_family_pairs(args.train)
        if train_fams is None:
            train_degree_ratio = build_train_degree_ratio(train_pairs, train_y)
        else:
            # DDI mode: count each distinct (family pair, label) once; instance rows repeat
            # positives more often than negatives and would inflate the positive rate.
            seen, nodes, labels = set(), [], []
            for fam_pair, label in zip(train_fams, train_y):
                key = (fam_pair, int(label))
                if key not in seen:
                    seen.add(key)
                    nodes.append(fam_pair)
                    labels.append(int(label))
            print(
                f"  DDI mode: {len(nodes)} distinct family pairs from {len(train_fams)} training rows",
                file=sys.stderr,
            )
            train_degree_ratio = build_train_degree_ratio(nodes, np.array(labels))

    split_paths = [
        ("train", args.train),
        ("val", args.val),
        ("test_balanced", args.test_balanced),
        ("test_realistic", args.test_realistic),
    ]

    results = []
    any_nontrain_qualified = False
    for split, path in split_paths:
        pairs, y = read_labelled_csv(path)
        fam_pairs = read_family_pairs(path)
        X, pairs_f, y_f, mask = _prepare_split(pairs, y, embeddings)

        # A split can be empty (a 0 split fraction, or no pair with embeddings).
        if X.shape[0] == 0:
            print(f"  {split}: 0 pairs with embeddings -- skipping", file=sys.stderr)
            continue

        ctx = {
            "blast_sim": blast_sim,
            "embeddings": embeddings,
            "go": go_anns,
            "species": species,
            "train_degree_ratio": train_degree_ratio,
            "train_taxon_ratio": train_taxon_ratio,
            "cooccurrence": cooccurrence,
            # Filtered by the same mask as pairs_f so the two stay index-aligned.
            "node_pairs": pairs_f if fam_pairs is None else [p for p, ok in zip(fam_pairs, mask) if ok],
        }
        A = compute(pairs_f, ctx)

        if args.attribute in ("topology_shortcut", "taxon_shortcut"):
            # Only pairs with at least one endpoint seen during training are
            # meaningful here; this is a no-op for every other attribute.
            valid = ~np.isnan(A)
            A, X, y_f = A[valid], X[valid], y_f[valid]
            if split != "train" and X.shape[0] > 0:
                any_nontrain_qualified = True
            if X.shape[0] == 0:
                print(f"  {split}: 0 pairs qualify for {args.attribute} (no training overlap)", file=sys.stderr)
                continue

        # Below MIN_PER_CLASS sklearn drops the class, and raises if that empties the array.
        # Checked after the topology_shortcut filter, which drops rows of its own.
        if smallest_class(y_f) < MIN_PER_CLASS:
            counts = ", ".join(f"{int(c)}x label {int(v)}" for v, c in zip(*np.unique(y_f, return_counts=True)))
            print(
                f"  {split}: {X.shape[0]} pairs but only {counts} -- fewer than {MIN_PER_CLASS} in a "
                "class, skipping this split",
                file=sys.stderr,
            )
            continue

        print(f"  {X.shape[0]} {split} pairs retained", file=sys.stderr)
        r = analyse(A, X, y_f, args.attribute, seed=args.seed)
        results.append((split, r))
        print(f"  [{split}] NMI={r['nmi']:.4f}  ρ={r['detectability']:.4f}", file=sys.stderr)

    if args.attribute == "topology_shortcut" and not any_nontrain_qualified:
        node = "Pfam family" if train_fams is not None else "protein"
        print(
            f"  topology_shortcut not applicable: no val/test_balanced/test_realistic "
            f"{node} occurs in the training set (expected for leakage-aware splits) "
            "-- skipping output.",
            file=sys.stderr,
        )
    elif results:
        write_mqc(args.attribute, results)
    else:
        # Every split was skipped; say so, so a missing section is not read as a measured zero.
        print(
            f"  {args.attribute}: no split had enough labelled pairs to analyse -- skipping output.",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
