#!/usr/bin/env python3
"""Drop rows with protein1 == protein2 from a PPI or DDI CSV, keeping every other row and column as is.

Example:
    filter_self_pairs.py ppis.csv ppis_no_self.csv
"""

import argparse
import csv
import shutil
import sys

from utils import write_ppi_csv


def drop_self_pairs(rows):
    return [r for r in rows if r["protein1"].strip() != r["protein2"].strip()]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input_csv")
    ap.add_argument("output_csv")
    args = ap.parse_args()

    with open(args.input_csv) as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
    kept = drop_self_pairs(rows)
    if len(kept) == len(rows):
        shutil.copyfile(args.input_csv, args.output_csv)
    else:
        write_ppi_csv(kept, args.output_csv, reader.fieldnames)
    print(f"{args.input_csv}: dropped {len(rows) - len(kept):,} self pairs, kept {len(kept):,}", file=sys.stderr)


if __name__ == "__main__":
    main()
