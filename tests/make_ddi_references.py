"""Write synthetic Pfam and Swiss-Prot references for the DDI CI samplesheet."""

import csv
import gzip
import random
import sys
from pathlib import Path

from test_fetch_domains import dat_entry


def write_references(directory):
    with open("data/test_ddis.csv") as f:
        families = sorted({family for row in csv.DictReader(f) for family in row.values()} - {"PF99999"})

    directory.mkdir(parents=True, exist_ok=True)
    (directory / "Pfam-A.dead").write_text("")
    rng = random.Random(42)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    # Short shared segments give BLAST cross-clan hits below the CD-HIT identity cutoff.
    motifs = ["".join(rng.choices(alphabet, k=16)) for _ in range(3)]
    with (
        (directory / "Pfam-A.clans.tsv").open("w") as clans,
        gzip.open(directory / "Pfam-A.regions.tsv.gz", "wt") as regions,
        gzip.open(directory / "uniprot_sprot.dat.gz", "wt") as proteins,
    ):
        region_rows = []
        for i, family in enumerate(families):
            clans.write(f"{family}\tCL{i // 2:04d}\n")
            for j in range(4):
                parent = f"P{i:04d}{j}"
                domains = [family]
                if j == 0 and i % 8 == 0:
                    domains.append(families[(i + 2) % len(families)])
                sequence = ""
                for domain in domains:
                    start = len(sequence) + 1
                    sequence += motifs[i % 3] + "".join(rng.choices(alphabet, k=64))
                    region_rows.append((domain, parent, start, len(sequence)))
                proteins.write(dat_entry(parent, "9606" if j % 2 == 0 else "10090", True, sequence))
        writer = csv.writer(regions, delimiter="\t", lineterminator="\n")
        writer.writerow(["pfamA_acc", "pfamseq_acc", "ali_start", "ali_end"])
        writer.writerows(sorted(region_rows))


if __name__ == "__main__":
    write_references(Path(sys.argv[1]))
