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

from cfh.mapping.junction_event import known_family

csv.field_size_limit(sys.maxsize)
ABSENT = "(absent: no shared family)"
AMBIGUOUS = "ambiguous genomic breakpoints"
RETIRED = "retired HGNC symbol"


def read_rows(path: Path) -> list[dict[str, str]]:
    opener: Any = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def retained(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Every exported row the screen does not call no_shared_family.

    This is NOT the shared-family set: it includes not_assessed rows (missing or
    rejected transcript models). The transition tables compare this retained set;
    :func:`validated_family_rows` counts the measured shared-family rows.
    """
    return [row for row in rows if row.get("reconstitution_class") != "no_shared_family"]


def validated_family_rows(rows: list[dict[str, str]]) -> int:
    """Rows with a measured shared-family label (the screen's known_family predicate)."""
    return sum(known_family(row) for row in rows)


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
    """Junction-mechanism changes, pairing rows by match key.

    A key seen once on each side pairs its two rows. A key seen ``n`` times on
    each side (``n > 1``, the same junction reported more than once) pairs its
    groups when the mechanism is the same within each side; class changes in
    such a group are the rows not matched by an equal class. Groups of unequal
    size or with mixed mechanisms are not paired and are counted in
    ``unpaired_rows`` rather than dropped silently.

    For defect 4 the relabel must be label-only: ``mechanism_moves_with_class_change``
    counts moved rows whose class also changed.
    """
    old: dict[tuple[str, ...], list[dict[str, str]]] = {}
    for row in before:
        old.setdefault(_key(row, False, False), []).append(row)
    new: dict[tuple[str, ...], list[dict[str, str]]] = {}
    for row in after:
        new.setdefault(after_key(row), []).append(row)
    moves: Counter[str] = Counter()
    changed_class: Counter[str] = Counter()
    paired = Counter()
    unpaired = 0
    for k, rows in new.items():
        previous = old.get(k, [])
        if not previous:
            continue
        mechanisms_before = {row.get("junction_mechanism") for row in previous}
        mechanisms_after = {row.get("junction_mechanism") for row in rows}
        if len(previous) != len(rows) or len(mechanisms_before) != 1 or len(mechanisms_after) != 1:
            unpaired += len(rows)
            continue
        paired["unique_key_rows" if len(rows) == 1 else "duplicate_key_rows"] += len(rows)
        (was,), (now,) = mechanisms_before, mechanisms_after
        if was == now:
            continue
        move = f"{was} -> {now}"
        moves[move] += len(rows)
        remaining = Counter(row["reconstitution_class"] for row in previous)
        for row in rows:
            if remaining[row["reconstitution_class"]]:
                remaining[row["reconstitution_class"]] -= 1
            else:
                changed_class[move] += 1
    return {
        "mechanism_moves": dict(moves.most_common()),
        "mechanism_moves_with_class_change": dict(changed_class.most_common()),
        "mechanism_paired_rows": dict(paired),
        "mechanism_unpaired_rows": unpaired,
    }


def _nt(row: dict[str, str], column: str) -> int:
    try:
        return int(float(row.get(column) or 0))
    except ValueError:
        return 0


def _named_site(row: dict[str, str]) -> bool:
    return "named_site" in (
        row.get("five_prime_breakpoint_assignment"),
        row.get("three_prime_breakpoint_assignment"),
    )


def _assignments(rows: list[dict[str, str]]) -> Counter[str]:
    return Counter(
        assignment
        for row in rows
        for side in ("five_prime", "three_prime")
        if (assignment := row.get(f"{side}_breakpoint_assignment"))
    )


def defect_counts(before: list[dict[str, str]], after: list[dict[str, str]]) -> dict[str, Any]:
    # Breakpoint resolution is a result only on validated rows; a rejected
    # transcript's assignment is reported apart, as a pre-validation audit count.
    validated = [row for row in after if known_family(row)]
    rejected = [row for row in after if row.get("annotation_problem")]
    named = [row for row in validated if _named_site(row)]
    snapped = [row for row in after if row.get("splice_site_snap") not in (None, "", "none")]
    retired = [row for row in after if RETIRED in (row.get("transcript_notes") or "")]
    rna_splice = [
        row
        for row in after
        if row.get("junction_evidence") == "rna_splice_junction"
        and row.get("junction_mechanism") == "splice_mediated"
    ]
    assignments = _assignments(validated)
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
            # Pre-validation audit: rows whose transcript was rejected.
            "rejected_rows_with_a_named_site_breakpoint": sum(map(_named_site, rejected)),
            "rejected_partner_breakpoint_assignments": dict(sorted(_assignments(rejected).items())),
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
            "after_snapped_rows_default": sum(
                bool(
                    _nt(row, "five_prime_splice_snap_nt") or _nt(row, "three_prime_splice_snap_nt")
                )
                for row in after
            ),
            "after_snapped_rows_alternative": sum(
                bool(
                    _nt(row, "alternative_convention_five_prime_splice_snap_nt")
                    or _nt(row, "alternative_convention_three_prime_splice_snap_nt")
                )
                for row in after
            ),
            "alternative_only_snapped_rows_by_alternative_class": dict(
                Counter(
                    row.get("alternative_convention_class")
                    for row in after
                    if not (
                        _nt(row, "five_prime_splice_snap_nt")
                        or _nt(row, "three_prime_splice_snap_nt")
                    )
                    and (
                        _nt(row, "alternative_convention_five_prime_splice_snap_nt")
                        or _nt(row, "alternative_convention_three_prime_splice_snap_nt")
                    )
                ).most_common()
            ),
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
        before = retained(read_rows(Path(before_path)))
        after = retained(read_rows(Path(after_path)))
        counts, changed = transitions(before, after)
        moved = {f"{a} -> {b}": n for (a, b), n in sorted(counts.items()) if a != b}
        result[name] = {
            "before_rows": len(before),
            "after_rows": len(after),
            "validated_family_rows_before": validated_family_rows(before),
            "validated_family_rows_after": validated_family_rows(after),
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
