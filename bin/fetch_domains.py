#!/usr/bin/env python3
"""Sample Pfam domain instances from regions, clans and UniProt flat files for DDI data prep."""

import argparse
import csv
import gzip
import random
import re
import sys
import time
import urllib.request
from collections import Counter, defaultdict, deque
from contextlib import contextmanager
from itertools import combinations_with_replacement

from fetch_data import _ssl_context, read_protein_list, write_species_tsv
from utils import write_fasta, write_instances

PFAM_BASE = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release"
SPROT_URL = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz"
TIERS = ("human_reviewed", "other_reviewed", "human_unreviewed", "other_unreviewed")
TAXON_RE = re.compile(r"NCBI_TaxID=(\d+)")
CRC64_RE = re.compile(r"[0-9A-Fa-f]{16}")


def _open_url(url, retries=3, timeout=120):
    req = urllib.request.Request(url, headers={"Accept-Encoding": "identity"})
    for attempt in range(retries):
        try:
            return urllib.request.urlopen(req, timeout=timeout, context=_ssl_context())
        except OSError as exc:
            if attempt < retries - 1:
                time.sleep(2**attempt)
                continue
            raise RuntimeError(f"Failed to fetch {url} after {retries} attempts: {exc}") from exc


_CRC64_POLY = 0xD800000000000000  # ISO 3309, reflected


def _crc64_table():
    table = []
    for i in range(256):
        crc = i
        for _ in range(8):
            crc = (crc >> 1) ^ _CRC64_POLY if crc & 1 else crc >> 1
        table.append(crc)
    return table


_CRC64_TABLE = _crc64_table()


def crc64(sequence):
    """UniProt's CRC64 of a sequence, as the 16-digit uppercase hex on its SQ line."""
    crc = 0
    for byte in sequence.encode("ascii", "replace"):
        crc = _CRC64_TABLE[(crc ^ byte) & 0xFF] ^ (crc >> 8)
    return f"{crc:016X}"


@contextmanager
def reference_text(path, url):
    if path:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8") as stream:
            yield stream
    else:
        with _open_url(url, timeout=600) as response, gzip.open(response, "rt", encoding="utf-8") as stream:
            yield stream


def read_regions(stream, wanted):
    reader = csv.reader(stream, delimiter="\t")
    header = next(reader, [])
    required = ("pfamA_acc", "pfamseq_acc", "ali_start", "ali_end")
    if missing := set(required) - set(header):
        raise ValueError(f"Pfam regions header is missing {', '.join(sorted(missing))}.")
    family_col, parent_col, start_col, end_col = (header.index(col) for col in required)
    last = max(family_col, parent_col, start_col, end_col)
    crc_col = header.index("crc64") if "crc64" in header else None
    seen = set()
    regions = defaultdict(list)
    for row in reader:
        if len(row) <= last or (family := row[family_col].strip()) not in wanted:
            continue
        seen.add(family)
        try:
            start, end = int(row[start_col]), int(row[end_col])
        except ValueError:
            continue
        crc = row[crc_col].strip().upper() if crc_col is not None and crc_col < len(row) else ""
        regions[row[parent_col].strip()].append((family, start, end, crc))
    return regions, seen


def cooccurrence(regions):
    """{(family1, family2): proteins carrying both}; a family pairs with itself when a protein has it twice."""
    counts = Counter()
    for hits in regions.values():
        families = Counter(hit[0] for hit in hits)
        for pair in combinations_with_replacement(sorted(families), 2):
            if pair[0] != pair[1] or families[pair[0]] > 1:
                counts[pair] += 1
    return counts


def uniprot_entries(stream, wanted):
    accession, taxon, status = "", "", ""
    parts = []
    in_sequence = False
    for line in stream:
        if line.startswith("ID   "):
            status = line.split()[2]
            if status not in ("Reviewed;", "Unreviewed;"):
                raise ValueError(f"Unknown UniProt review status in {line.strip()}.")
        elif line.startswith("AC   ") and not accession:
            accession = line[5:].split(";", 1)[0].strip()
        elif line.startswith("OX   "):
            if match := TAXON_RE.search(line):
                taxon = match[1]
        elif line.startswith("SQ   "):
            in_sequence = accession in wanted
        elif line.startswith("//"):
            if accession and taxon:
                if not status:
                    raise ValueError(f"UniProt entry {accession} has no review status.")
                tier = ("human" if taxon == "9606" else "other") + (
                    "_reviewed" if status == "Reviewed;" else "_unreviewed"
                )
                yield accession, taxon, tier, "".join(parts)
            accession, taxon, status = "", "", ""
            parts = []
            in_sequence = False
        elif in_sequence:
            parts.append(line.strip().replace(" ", ""))


def load_candidates(regions, sources, eligible):
    candidates = defaultdict(lambda: defaultdict(list))
    parents = {}
    source_tiers = set()
    stats = Counter()
    for path in sources:
        with reference_text(path, SPROT_URL) as stream:
            for accession, taxon, tier, sequence in uniprot_entries(stream, regions):
                source_tiers.add(tier)
                # The first flat file containing a primary accession determines its sequence and tier.
                hits = regions.pop(accession, ())
                if not hits or tier not in eligible:
                    continue
                checksum = None
                for family, start, end, expected in hits:
                    stats["eligible"] += 1
                    if not 1 <= start <= end <= len(sequence):
                        stats["coordinates"] += 1
                        continue
                    if CRC64_RE.fullmatch(expected):
                        stats["checked"] += 1
                        if checksum is None:
                            checksum = crc64(sequence)
                        if checksum != expected:
                            stats["crc"] += 1
                            continue
                    candidates[family, tier][accession].append((start, end))
                    parents[accession] = (taxon, sequence)
    if not source_tiers:
        raise ValueError("The UniProt input contains no proteins with a taxon.")
    if any(t.endswith("_unreviewed") for t in eligible) and not any(t.endswith("_unreviewed") for t in source_tiers):
        raise ValueError("Unreviewed tiers require a TrEMBL file in --uniprot-dat.")
    if any(t.startswith("other_") for t in eligible) and not any(t.startswith("other_") for t in source_tiers):
        raise ValueError("Non-human tiers require a UniProt file containing non-human proteins.")
    if stats["checked"] >= 100 and stats["checked"] == stats["crc"]:
        raise ValueError(f"All {stats['checked']} checked Pfam CRC64 values disagree with UniProt.")
    if stats["coordinates"] or stats["crc"]:
        print(
            f"Warning: {stats['coordinates']}/{stats['eligible']} eligible regions have invalid coordinates, "
            f"{stats['crc']}/{stats['checked']} checked CRC64 values disagree.",
            file=sys.stderr,
        )
    return candidates, parents


def pick_regions(by_parent, room, cap, rng):
    queues = []
    for parent in sorted(by_parent):
        coords = by_parent[parent]
        rng.shuffle(coords)
        queues.append((parent, coords[:cap]))
    rng.shuffle(queues)
    active = deque(queues)
    while active and room:
        parent, coords = active.popleft()
        start, end = coords.pop()
        yield parent, start, end
        room -= 1
        if coords:
            active.append((parent, coords))


def parse_tiers(value):
    names = {name.strip() for name in value.split(",") if name.strip()}
    if not names or names - set(TIERS):
        raise argparse.ArgumentTypeError(f"Choose one or more tiers from {', '.join(TIERS)}.")
    return names


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--families", required=True, help="Pfam family accessions, one per line")
    parser.add_argument("--examples-target", required=True, type=int, help="maximum instances per parent per family")
    parser.add_argument("--pool-factor", required=True, type=int, help="family pool size as a multiple of the target")
    parser.add_argument("--tiers", required=True, type=parse_tiers, help="comma-separated sampling tiers")
    parser.add_argument("--seed", type=int, default=42, help="sampling seed (default 42)")
    parser.add_argument("--pfam-regions", help="local Pfam-A.regions.tsv.gz")
    parser.add_argument("--clans", help="local Pfam-A.clans.tsv(.gz)")
    parser.add_argument(
        "--uniprot-dat", nargs="+", help="local UniProt flat file(s), Swiss-Prot first (default Swiss-Prot download)"
    )
    args = parser.parse_args()
    if args.examples_target < 1 or args.pool_factor < 1:
        parser.error("--examples-target and --pool-factor must be positive.")
    families = read_protein_list(args.families)
    with reference_text(args.pfam_regions, f"{PFAM_BASE}/Pfam-A.regions.tsv.gz") as stream:
        regions, seen = read_regions(stream, set(families))
    # Before load_candidates, which consumes `regions`.
    cooccurring = cooccurrence(regions)
    candidates, parents = load_candidates(regions, args.uniprot_dat or [None], args.tiers)
    with reference_text(args.clans, f"{PFAM_BASE}/Pfam-A.clans.tsv.gz") as stream:
        clans = {row[0]: row[1] for row in csv.reader(stream, delimiter="\t") if len(row) >= 2 and row[1]}

    rows, dropped = [], []
    sequences, species = {}, {}
    counts = Counter()
    # One parent can supply at most 1/pool_factor of the requested family pool.
    pool_size = args.examples_target * args.pool_factor
    for family in families:
        family_rows = []
        for tier in TIERS:
            room = pool_size - len(family_rows)
            if not room:
                break
            rng = random.Random(f"{args.seed}:{family}:{tier}")
            for parent, start, end in pick_regions(candidates.get((family, tier), {}), room, args.examples_target, rng):
                taxon, sequence = parents[parent]
                instance = f"{family}_{parent}_{start}_{end}"
                sequences[instance] = sequence[start - 1 : end]
                species[instance] = taxon
                family_rows.append(
                    dict(
                        instance_id=instance,
                        family=family,
                        clan=clans.get(family, f"CL_{family}"),
                        protein_id=parent,
                        start=start,
                        end=end,
                        taxon_id=taxon,
                        source_db=tier.split("_")[1],
                    )
                )
                counts[tier] += 1
        if family_rows:
            family_rows.sort(key=lambda row: row["instance_id"])
            rows.extend(family_rows)
            # The negative samplers run on families, so species.tsv also gets a row per family.
            species[family] = Counter(row["taxon_id"] for row in family_rows).most_common(1)[0][0]
        else:
            dropped.append((family, "no_eligible_instances" if family in seen else "not_in_pfam"))

    write_instances(rows, "instances.tsv")
    write_fasta(sequences, sequences, "sequences.fasta")
    write_species_tsv("species.tsv", sorted(species), species)
    with open("cooccurrence.tsv", "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["family1", "family2", "proteins"])
        writer.writerows((*pair, n) for pair, n in sorted(cooccurring.items()))
    with open("dropped_families.tsv", "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["family", "reason"])
        writer.writerows(dropped)
    print(", ".join(f"{tier}={counts[tier]}" for tier in TIERS) + f", dropped families={len(dropped)}", file=sys.stderr)


if __name__ == "__main__":
    main()
