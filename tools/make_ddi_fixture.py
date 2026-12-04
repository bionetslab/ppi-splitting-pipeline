#!/usr/bin/env python3
"""Generate data/test_ddis.csv, the DDI smoke-test input (-profile test_ddi).

Picks real Pfam families from Pfam's clan table:
  * 20 clans contributing 4 families each, evenly spaced down the size ranking;
  * 12 families with no clan (each its own singleton clan);
  * one nonexistent accession, to exercise the missing-family report.
Pairs are a mix of self, same-clan and random cross-family DDIs.

Usage:
    python tools/make_ddi_fixture.py --out data/test_ddis.csv
    python tools/make_ddi_fixture.py --clans /path/to/Pfam-A.clans.tsv.gz    # offline
"""

import argparse
import csv
import gzip
import io
import os
import random
import sys
import urllib.request

CLANS_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.clans.tsv.gz"

# Missing from the Pfam regions table.
MISSING_ACCESSION = "PF99999"


def load_clans(path):
    """Return (clanned {clan: [family]}, unclanned [family]) from Pfam-A.clans.tsv(.gz)."""
    if path:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as fh:
            text = fh.read()
    else:
        print(f"Downloading {CLANS_URL} ...", file=sys.stderr)
        with urllib.request.urlopen(CLANS_URL, timeout=300) as resp:
            raw = resp.read()
        text = gzip.GzipFile(fileobj=io.BytesIO(raw)).read().decode("utf-8", "replace")

    clanned, unclanned = {}, []
    for line in text.splitlines():
        cols = line.split("\t")
        if len(cols) < 2 or not cols[0].startswith("PF"):
            continue
        family, clan = cols[0].strip(), cols[1].strip()
        if clan:
            clanned.setdefault(clan, []).append(family)
        else:
            unclanned.append(family)
    return clanned, unclanned


def pick_families(clanned, unclanned, n_clans, per_clan, n_unclanned):
    """Return (families, {family: clan}), selected deterministically without an RNG."""
    eligible = sorted((c for c, fams in clanned.items() if len(fams) >= per_clan), key=lambda c: (-len(clanned[c]), c))
    if len(eligible) < n_clans:
        sys.exit(f"only {len(eligible)} clans have >= {per_clan} families")
    # Evenly spaced down the size ranking rather than the top N.
    step = len(eligible) / n_clans
    clans = [eligible[int(i * step)] for i in range(n_clans)]

    families, clan_of = [], {}
    for clan in clans:
        for family in sorted(clanned[clan])[:per_clan]:
            families.append(family)
            clan_of[family] = clan

    singles = sorted(unclanned)
    step = len(singles) / n_unclanned
    for i in range(n_unclanned):
        family = singles[int(i * step)]
        families.append(family)
        clan_of[family] = f"CL_{family}"  # what fetch_domains.py will synthesise
    return families, clan_of


def build_ddis(rng, families, clan_of, n_ddis, frac_same_clan, frac_self):
    """Return sorted, deduplicated (family1, family2) pairs."""
    by_clan = {}
    for family in families:
        by_clan.setdefault(clan_of[family], []).append(family)
    multi = [c for c, fams in by_clan.items() if len(fams) > 1]

    pairs, seen = [], set()
    guard = 0
    while len(pairs) < n_ddis and guard < n_ddis * 50:
        guard += 1
        roll = rng.random()
        if roll < frac_self:
            a = b = rng.choice(families)
        elif roll < frac_self + frac_same_clan and multi:
            # Same contracted node: survives cluster assignment unconditionally.
            a, b = rng.sample(by_clan[rng.choice(multi)], 2)
        else:
            a, b = rng.sample(families, 2)
        key = tuple(sorted((a, b)))
        if key in seen:
            continue
        seen.add(key)
        pairs.append(key)

    pairs.append(tuple(sorted((MISSING_ACCESSION, families[0]))))
    return sorted(pairs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="data/test_ddis.csv")
    ap.add_argument("--clans", help="local Pfam-A.clans.tsv(.gz); downloaded when omitted")
    args = ap.parse_args()

    clanned, unclanned = load_clans(args.clans)
    families, clan_of = pick_families(clanned, unclanned, n_clans=20, per_clan=4, n_unclanned=12)
    ddis = build_ddis(random.Random(42), families, clan_of, n_ddis=250, frac_same_clan=0.45, frac_self=0.06)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        # LF, not csv's default CRLF.
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["protein1", "protein2"])
        writer.writerows(ddis)

    same_clan = sum(1 for a, b in ddis if a != b and clan_of.get(a) and clan_of.get(a) == clan_of.get(b))
    print(
        f"{len(families)} families over {len(set(clan_of.values()))} clans " "(12 unclanned, i.e. singleton clans)",
        file=sys.stderr,
    )
    print(
        f"{len(ddis)} DDIs: {same_clan} same-clan, {sum(1 for a, b in ddis if a == b)} self, "
        "1 with a nonexistent family",
        file=sys.stderr,
    )
    print(f"Written {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
