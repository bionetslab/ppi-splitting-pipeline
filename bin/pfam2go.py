#!/usr/bin/env python3
"""DDI mode: GO annotations per Pfam family, from pfam2go split into BP/MF/CC by go-basic.obo."""

import argparse
import io
import re
import sys
from collections import defaultdict
from itertools import chain

from fetch_data import write_go_tsv
from fetch_domains import _open_url

PFAM2GO_URL = "https://current.geneontology.org/ontology/external2go/pfam2go"
GO_OBO_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"
ASPECTS = {"biological_process": "BP", "molecular_function": "MF", "cellular_component": "CC"}
MAPPING_RE = re.compile(r"^Pfam:(PF\d+) .* ; (GO:\d+)$")


def open_text(path, url):
    return open(path, encoding="utf-8") if path else io.TextIOWrapper(_open_url(url, timeout=600), encoding="utf-8")


def read_aspects(stream):
    """{GO id or alt_id: BP/MF/CC} from an OBO file's [Term] stanzas."""
    aspects, ids, aspect = {}, [], None
    for line in chain(stream, ["["]):
        if line.startswith("["):
            aspects.update(dict.fromkeys(ids, aspect) if aspect else {})
            ids, aspect = [], None
        elif line.startswith(("id: GO:", "alt_id: GO:")):
            ids.append(line.split(": ", 1)[1].strip())
        elif line.startswith("namespace: "):
            aspect = ASPECTS.get(line.split(": ", 1)[1].strip())
    return aspects


def read_pfam2go(stream, aspects):
    """{family: {BP/MF/CC: set of GO ids}}; a term missing from the ontology is skipped."""
    go = defaultdict(lambda: defaultdict(set))
    for line in stream:
        if (m := MAPPING_RE.match(line.strip())) and m[2] in aspects:
            go[m[1]][aspects[m[2]]].add(m[2])
    return go


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pfam2go", help="local pfam2go (default: download the current one)")
    ap.add_argument("--go-obo", help="local go-basic.obo (default: download the current one)")
    ap.add_argument("--output", default="go_annotations.tsv")
    args = ap.parse_args()

    with open_text(args.go_obo, GO_OBO_URL) as stream:
        aspects = read_aspects(stream)
    with open_text(args.pfam2go, PFAM2GO_URL) as stream:
        go = read_pfam2go(stream, aspects)
    write_go_tsv(args.output, sorted(go), go)
    print(f"GO terms for {len(go):,} Pfam families from {len(aspects):,} ontology ids", file=sys.stderr)


if __name__ == "__main__":
    main()
