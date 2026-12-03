"""Write synthetic Pfam and Swiss-Prot references for the DDI CI samplesheet."""

import csv
import gzip
import random
import sys
from pathlib import Path


def dat_entry(parent, taxon, sequence, status="Reviewed"):
    return (
        f"ID   {parent}_TEST   {status};   {len(sequence)} AA.\nAC   {parent};\n"
        f"OX   NCBI_TaxID={taxon};\nSQ   SEQUENCE   {len(sequence)} AA;\n     {sequence}\n//\n"
    )


def write_references(directory):
    with open("data/test_ddis.csv") as f:
        families = sorted({family for row in csv.DictReader(f) for family in row.values()} - {"PF99999"})

    directory.mkdir(parents=True, exist_ok=True)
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
                proteins.write(dat_entry(parent, "9606" if j % 2 == 0 else "10090", sequence))
        cases = {"PF07536", "PF16806", "PF27592", "PF29395"}
        rows = [(f, p, a, b, a, b, "") for f, p, a, b in region_rows if f not in cases]

        # PF07536 has one valid alignment, an out-of-range alignment and a stale checksum.
        sequence = "MACDEFGHIKLMNPQRSTVWY"
        proteins.write(dat_entry("SLICE", "9606", sequence))
        rows.extend(
            [
                ("PF07536", "SLICE", 1, 21, 2, 20, ""),
                ("PF07536", "SLICE", 1, 22, 1, 22, ""),
                ("PF07536", "SLICE", 1, 21, 1, 21, "0000000000000000"),
            ]
        )
        for parent, copies in (("REPEAT", 10), ("SINGLE", 1)):
            proteins.write(dat_entry(parent, "9606", sequence * copies))
            for n in range(copies):
                start, end = n * len(sequence) + 1, (n + 1) * len(sequence)
                rows.append(("PF16806", parent, start, end, start, end, ""))
        for n in range(26):
            parent = f"TIER{n}"
            proteins.write(dat_entry(parent, "9606" if n < 25 else "10090", sequence))
            rows.append(("PF27592", parent, 1, 21, 1, 21, ""))
        proteins.write(dat_entry("UNREVIEWED", "9606", sequence, "Unreviewed"))
        rows.append(("PF29395", "UNREVIEWED", 1, 21, 1, 21, ""))

        writer = csv.writer(regions, delimiter="\t", lineterminator="\n")
        writer.writerow(["pfamA_acc", "pfamseq_acc", "seq_start", "seq_end", "ali_start", "ali_end", "crc64"])
        writer.writerows(sorted(rows))


if __name__ == "__main__":
    write_references(Path(sys.argv[1]))
