"""Before/after comparison of domain-screen outputs for the coverage fixes.

    python -I scripts/screen_coverage_before_after.py --out DIR \
        --cohort NAME=BEFORE_TSV=AFTER_TSV [--cohort ...]

Each TSV is a screen output (``domain_screen.tsv[.gz]``, optionally with
artefact-flag columns). Rows are matched on sample, gene pair, Pfam family and
reported breakpoints. A partner whose breakpoint the AFTER run assigned by name
(``named_site``) had no breakpoint BEFORE, so that side is matched blank. Rows
are paired within a key in a fixed order, so the class transitions are exact
whenever a key is unique and a multiset comparison otherwise.

Per-defect counts come from the AFTER run's own explanatory columns:
``*_breakpoint_assignment``, ``alternative_convention_class``,
``splice_site_snap``, ``junction_evidence``/``junction_mechanism`` and the
retired-symbol note in ``transcript_notes``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

csv.field_size_limit(sys.maxsize)
ABSENT = "(absent: no shared family)"
AMBIGUOUS = "ambiguous genomic breakpoints"
RETIRED = "retired HGNC symbol"


def read_rows(path: Path) -> list[dict[str, str]]:
    opener: Any = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def shared(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [row for row in rows if row.get("reconstitution_class") != "no_shared_family"]


def _key(row: dict[str, str], blank_five: bool, blank_three: bool) -> tuple[str, ...]:
    return (
        row.get("sample_id") or "",
        row.get("five_prime_gene") or "",
        row.get("three_prime_gene") or "",
        row.get("pfam_family") or "",
        "" if blank_five else row.get("five_prime_breakpoint") or "",
        "" if blank_three else row.get("three_prime_breakpoint") or "",
    )


def after_key(row: dict[str, str]) -> tuple[str, ...]:
    return _key(
        row,
        row.get("five_prime_breakpoint_assignment") == "named_site",
        row.get("three_prime_breakpoint_assignment") == "named_site",
    )


def transitions(
    before: list[dict[str, str]], after: list[dict[str, str]]
) -> tuple[Counter[tuple[str, str]], list[dict[str, str]]]:
    """``(Counter[(before_class, after_class)], changed_rows)``."""
    grouped: dict[tuple[str, ...], list[str]] = defaultdict(list)
    for row in before:
        grouped[_key(row, False, False)].append(row["reconstitution_class"])
    for classes in grouped.values():
        classes.sort()
    after_groups: dict[tuple[str, ...], list[dict[str, str]]] = defaultdict(list)
    for row in after:
        after_groups[after_key(row)].append(row)
    counts: Counter[tuple[str, str]] = Counter()
    changed: list[dict[str, str]] = []
    for key, rows in after_groups.items():
        old = grouped.pop(key, [])
        rows.sort(key=lambda row: row["reconstitution_class"])
        # Unchanged classes pair first, then the rest in order.
        remaining = list(old)
        unmatched = []
        for row in rows:
            if row["reconstitution_class"] in remaining:
                remaining.remove(row["reconstitution_class"])
                counts[(row["reconstitution_class"], row["reconstitution_class"])] += 1
            else:
                unmatched.append(row)
        for row in unmatched:
            previous = remaining.pop(0) if remaining else ABSENT
            counts[(previous, row["reconstitution_class"])] += 1
            changed.append({"before_class": previous, **row})
        for previous in remaining:
            counts[(previous, "(absent after)")] += 1
    for classes in grouped.values():
        for previous in classes:
            counts[(previous, "(absent after)")] += 1
    return counts, changed


def mechanism_relabels(before: list[dict[str, str]], after: list[dict[str, str]]) -> dict[str, Any]:
    """Junction-mechanism changes over rows whose match key is unique on both sides.

    For defect 4 the relabel must be label-only: ``class_changed`` counts
    ``mid_exon_dna -> splice_mediated`` rows whose class also changed.
    """
    old = Counter(_key(row, False, False) for row in before)
    new = Counter(after_key(row) for row in after)
    by_key = {_key(row, False, False): row for row in before if old[_key(row, False, False)] == 1}
    moves: Counter[str] = Counter()
    changed_class: Counter[str] = Counter()
    for row in after:
        k = after_key(row)
        if new[k] != 1 or k not in by_key:
            continue
        previous = by_key[k]
        move = f"{previous.get('junction_mechanism')} -> {row.get('junction_mechanism')}"
        if previous.get("junction_mechanism") != row.get("junction_mechanism"):
            moves[move] += 1
            if previous["reconstitution_class"] != row["reconstitution_class"]:
                changed_class[move] += 1
    return {
        "mechanism_moves": dict(moves.most_common()),
        "mechanism_moves_with_class_change": dict(changed_class.most_common()),
    }


def defect_counts(before: list[dict[str, str]], after: list[dict[str, str]]) -> dict[str, Any]:
    named = [
        row
        for row in after
        if "named_site"
        in (
            row.get("five_prime_breakpoint_assignment"),
            row.get("three_prime_breakpoint_assignment"),
        )
    ]
    snapped = [row for row in after if row.get("splice_site_snap") not in (None, "", "none")]
    retired = [row for row in after if RETIRED in (row.get("transcript_notes") or "")]
    rna_splice = [
        row
        for row in after
        if row.get("junction_evidence") == "rna_splice_junction"
        and row.get("junction_mechanism") == "splice_mediated"
    ]
    assignments = Counter(
        assignment
        for row in after
        for assignment in (
            row.get("five_prime_breakpoint_assignment"),
            row.get("three_prime_breakpoint_assignment"),
        )
        if assignment
    )
    return {
        "1_cluster": {
            "before_ambiguous_breakpoint_rows": sum(
                AMBIGUOUS in (row.get("class_reason") or "") for row in before
            ),
            "after_ambiguous_breakpoint_rows": sum(
                AMBIGUOUS in (row.get("class_reason") or "") for row in after
            ),
            "after_rows_with_a_named_site_breakpoint": len(named),
            "named_site_rows_by_class": dict(
                Counter(row["reconstitution_class"] for row in named).most_common()
            ),
            "partner_breakpoint_assignments": dict(sorted(assignments.items())),
        },
        "2_frame": {
            "before_out_of_frame_alt_in_frame": sum(
                row["reconstitution_class"] == "out_of_frame"
                and row.get("alternative_convention_frame_status") == "in_frame"
                for row in before
            ),
            "after_frame_convention_dependent": sum(
                row["reconstitution_class"] == "frame_convention_dependent" for row in after
            ),
            "after_frame_convention_dependent_by_alternative_class": dict(
                Counter(
                    row.get("alternative_convention_class")
                    for row in after
                    if row["reconstitution_class"] == "frame_convention_dependent"
                ).most_common()
            ),
            "after_out_of_frame": sum(
                row["reconstitution_class"] == "out_of_frame" for row in after
            ),
        },
        "3_snap": {
            "after_snapped_rows": len(snapped),
            "snapped_rows_by_class": dict(
                Counter(row["reconstitution_class"] for row in snapped).most_common()
            ),
            "snapped_rows_by_distance": dict(
                Counter(row["splice_site_snap"] for row in snapped).most_common()
            ),
        },
        "4_rna_mechanism": {
            "before_mid_exon_dna": sum(
                row.get("junction_mechanism") == "mid_exon_dna" for row in before
            ),
            "after_mid_exon_dna": sum(
                row.get("junction_mechanism") == "mid_exon_dna" for row in after
            ),
            "after_rna_rows_splice_mediated": len(rna_splice),
            **mechanism_relabels(before, after),
        },
        "5_aliases": {
            "after_rows_with_a_retired_symbol_partner": len(retired),
            "retired_symbols": dict(
                Counter(
                    gene
                    for row in retired
                    for gene, note in (
                        (row["five_prime_gene"], row.get("transcript_notes") or ""),
                        (row["three_prime_gene"], row.get("transcript_notes") or ""),
                    )
                    if f"{gene} is a {RETIRED}" in note
                ).most_common()
            ),
            "rows_by_class": dict(
                Counter(row["reconstitution_class"] for row in retired).most_common()
            ),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cohort", action="append", required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    result: dict[str, Any] = {}
    for spec in args.cohort:
        name, before_path, after_path = spec.split("=")
        before = shared(read_rows(Path(before_path)))
        after = shared(read_rows(Path(after_path)))
        counts, changed = transitions(before, after)
        moved = {f"{a} -> {b}": n for (a, b), n in sorted(counts.items()) if a != b}
        result[name] = {
            "before_rows": len(before),
            "after_rows": len(after),
            "class_counts_before": dict(
                sorted(Counter(r["reconstitution_class"] for r in before).items())
            ),
            "class_counts_after": dict(
                sorted(Counter(r["reconstitution_class"] for r in after).items())
            ),
            "class_transitions": moved,
            "unchanged_rows": sum(n for (a, b), n in counts.items() if a == b),
            "defects": defect_counts(before, after),
        }
        if changed:
            columns = list(dict.fromkeys(key for row in changed for key in row))
            with gzip.open(args.out / f"{name}.changed_rows.tsv.gz", "wt", newline="") as handle:
                writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(
                    sorted(changed, key=lambda r: tuple(r.get(c) or "" for c in columns[:8]))
                )
        print(name, json.dumps(result[name]["class_transitions"]), flush=True)
    (args.out / "before_after.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
