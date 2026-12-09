#!/usr/bin/env python3
"""Turn a precomputed labelled split (e.g. a released train.csv) back into SPLIT_POSITIVES-style output.

Keeps the label == 1 rows without the label column (the negative samplers add their own and refuse an existing one)
and writes the FASTA of the split's proteins, so --precomputed_split can re-sample negatives on fixed positives.
With --instances (DDI mode) the input is an instance-level *_instances.csv: out_csv gets one family pair per DDI,
out_fasta the instances of those families, and --fixed-out the positive instance pairs.

Example:
    extract_positives.py train.csv sequences.fasta train_pos.csv train_pos.fasta
"""

import argparse
import csv
import sys

from utils import (
    expand_members,
    instances_by_family,
    read_fasta,
    read_instances,
    sorted_pair,
    write_fasta,
    write_ppi_csv,
)


def extract(labelled_csv, fixed_out=None):
    with open(labelled_csv) as fh:
        reader = csv.DictReader(fh)
        rows = [r for r in reader if r["label"].strip() == "1"]
    for r in rows:
        del r["label"]
        r["protein1"], r["protein2"] = r["protein1"].strip(), r["protein2"].strip()
    if fixed_out:
        write_ppi_csv(rows, fixed_out, [col for col in reader.fieldnames if col != "label"])
    return rows


def family_rows(rows):
    """Collapse instance-pair rows to one row per DDI, with the families as protein1/protein2."""
    out = {}
    for r in rows:
        key = sorted_pair(r["family1"], r["family2"])
        if key not in out:
            extra = {k: v for k, v in r.items() if k not in ("protein1", "protein2", "family1", "family2")}
            out[key] = {"protein1": r["family1"], "protein2": r["family2"], **extra}
    return list(out.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("labelled_csv")
    ap.add_argument("sequences")
    ap.add_argument("out_csv")
    ap.add_argument("out_fasta")
    ap.add_argument("--instances", help="instances.tsv; DDI mode")
    ap.add_argument("--fixed-out", help="DDI mode: CSV for the positive instance pairs")
    args = ap.parse_args()

    rows = extract(args.labelled_csv, args.fixed_out)
    if not rows and not args.instances:
        sys.exit(f"{args.labelled_csv}: no label == 1 rows")
    members = None
    if args.instances:
        rows = family_rows(rows)
        members = instances_by_family(read_instances(args.instances))
    proteins = expand_members({p for r in rows for p in (r["protein1"], r["protein2"])}, members)
    seqs = read_fasta(args.sequences)
    missing = proteins - seqs.keys()
    if missing:
        sys.exit(f"{args.labelled_csv}: {len(missing)} proteins have no sequence in {args.sequences}, "
                 f"e.g. {sorted(missing)[:3]}")
    write_ppi_csv(rows, args.out_csv)
    write_fasta(seqs, proteins, args.out_fasta)
    print(f"{args.labelled_csv}: {len(rows):,} positives, {len(proteins):,} proteins", file=sys.stderr)


if __name__ == "__main__":
    main()
