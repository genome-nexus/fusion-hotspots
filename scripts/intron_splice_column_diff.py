"""Compare every column of a committed TSV at an earlier commit with the working tree.

Usage: ``python scripts/intron_splice_column_diff.py <commit> <path.tsv.gz> [...]``

Prints, per file, the row count, columns before/after, columns that disappeared and
the number of rows whose value changed in each pre-existing column. Rows must be in
the same order (the intron-splice-model stages write them in screen order).
"""

from __future__ import annotations

import csv
import gzip
import io
import subprocess
import sys
from collections import Counter


def read_at(commit: str, path: str) -> list[dict[str, str]]:
    blob = subprocess.run(
        ["git", "show", f"{commit}:{path}"], capture_output=True, check=True
    ).stdout
    return list(csv.DictReader(io.StringIO(gzip.decompress(blob).decode()), delimiter="\t"))


def main() -> int:
    commit, paths = sys.argv[1], sys.argv[2:]
    for path in paths:
        old = read_at(commit, path)
        with gzip.open(path, "rt") as handle:
            new = list(csv.DictReader(handle, delimiter="\t"))
        if len(old) != len(new):
            print(f"{path}: row count {len(old)} -> {len(new)}")
            return 1
        columns = list(old[0]) if old else []
        missing = [c for c in columns if new and c not in new[0]]
        changed: Counter[str] = Counter()
        for before, after in zip(old, new, strict=True):
            for column in columns:
                if column in after and before[column] != after[column]:
                    changed[column] += 1
        print(
            f"{path}: rows={len(new)} columns {len(columns)} -> {len(new[0]) if new else 0}; "
            f"missing={missing}; changed={dict(changed)}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
