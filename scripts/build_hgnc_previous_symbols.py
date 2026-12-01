"""Regenerate ``src/cfh/mapping/data/hgnc_previous_symbols.tsv.gz`` from HGNC.

    python -I scripts/build_hgnc_previous_symbols.py HGNC_COMPLETE_SET.txt DOWNLOAD_DATE

HGNC_COMPLETE_SET.txt is HGNC's complete set
(https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt).
Only protein-coding genes are kept, and only previous symbols that name exactly
one current gene and are not themselves a current approved symbol, so an entry
can never redirect a symbol that is still in use. Each entry carries the current
gene's Ensembl gene ID, which the transcript source requires the Genome Nexus
payload to match before it accepts the alias.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import sys
from collections import defaultdict
from pathlib import Path

URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
OUT = Path("src/cfh/mapping/data/hgnc_previous_symbols.tsv.gz")


def main() -> None:
    source, date = Path(sys.argv[1]), sys.argv[2]
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    with source.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    approved = {row["symbol"] for row in rows}
    previous: dict[str, set[tuple[str, str, str]]] = defaultdict(set)
    for row in rows:
        if row["status"] != "Approved" or row["locus_type"] != "gene with protein product":
            continue
        for symbol in filter(None, row["prev_symbol"].strip('"').split("|")):
            previous[symbol].add((row["symbol"], row["hgnc_id"], row["ensembl_gene_id"] or "-"))
    entries = sorted(
        (symbol, *next(iter(targets)))
        for symbol, targets in previous.items()
        if len(targets) == 1 and symbol not in approved
    )
    lines = [
        f"# HGNC complete set downloaded {date} from {URL}",
        f"# sha256 {digest}; {len(entries)} previous symbols of protein-coding genes",
        "# ensembl_gene_id '-' means HGNC lists none: such an alias is never accepted",
        "previous_symbol\tcurrent_symbol\thgnc_id\tensembl_gene_id",
        *("\t".join(entry) for entry in entries),
    ]
    with gzip.GzipFile(OUT, "wb", mtime=0) as raw:
        raw.write(("\n".join(lines) + "\n").encode())
    print(f"{OUT}: {len(entries)} entries")


if __name__ == "__main__":
    main()
