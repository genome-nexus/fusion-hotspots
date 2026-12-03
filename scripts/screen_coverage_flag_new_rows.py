"""Artefact flags and the pilot's strict test for rows the coverage fixes added.

    python -I scripts/screen_coverage_flag_new_rows.py --out DIR \
        --tcga-gtex NORMALIZED_TCGA_GTEX.tsv \
        --repeats SUPERDUPS.txt.gz,RMSK.txt.gz --cache-dir DIR \
        --cohort NAME=AFTER_SCREEN_TSV=CHANGED_ROWS_TSV_GZ [--cohort ...]

``CHANGED_ROWS_TSV_GZ`` is ``scripts/screen_coverage_before_after.py`` output.
A row is assessed when a fix gave it a translated class (clean, ambiguous
register, gap, tandem) it did not have before, or made it
``frame_convention_dependent`` with a translated class under the alternative
convention. Every shared-family row of those rows' samples is passed to
:func:`cfh.cohort.artefact_flags.annotate_rows`, so the per-sample burden flag
counts the whole sample, exactly as the pilot flag pass did.

Reference windows and paralogue CDS come from Ensembl REST (GRCh38), cached in
``--cache-dir``; a failed lookup is ``not_assessed``, never a pass. The strict
test is :func:`domain_screen_pilot_clean_audit.audit_row`'s: not the same gene,
not read-through, both sides substantial, and paralog-sequence,
genomic-similarity and normal-recurrence flags all ``pass``. A
``frame_convention_dependent`` row is judged on its alternative-convention class.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

from domain_screen_pilot_clean_audit import audit_row

from cfh.cohort.artefact_flags import (
    FLAG_COLUMNS,
    EnsemblSequenceSource,
    RepeatTracks,
    annotate_rows,
)
from cfh.domain_function.record import TRANSLATED_CLASSES

csv.field_size_limit(sys.maxsize)
BUILD = "GRCh38"
ALTERNATIVE_FIELDS = {
    "reconstitution_class": "alternative_convention_class",
    "five_prime_domain_span": "alternative_convention_five_prime_domain_span",
    "three_prime_domain_span": "alternative_convention_three_prime_domain_span",
    "alignment_identity": "alternative_convention_alignment_identity",
    "junction_context_nt": "alternative_convention_junction_context_nt",
}
"""Row fields a judged-on-alternative row takes from the alternative convention."""


def judged_on_alternative(row: dict[str, Any]) -> dict[str, Any]:
    """``row`` with every judged field taken from the alternative convention."""
    out = dict(row)
    for field, source in ALTERNATIVE_FIELDS.items():
        out[f"screen_{field}"] = row.get(field)
        out[field] = row.get(source)
    return out


def read_tsv(path: Path) -> list[dict[str, str]]:
    opener: Any = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


KEY_COLUMNS = (
    "sample_id",
    "five_prime_gene",
    "three_prime_gene",
    "pfam_family",
    "five_prime_breakpoint",
    "three_prime_breakpoint",
    # Row identity and validation status: a rejected duplicate of a recovered
    # row (same sample, genes, breakpoints and family) must not inherit its reason.
    "reconstitution_class",
    "alternative_convention_class",
    "annotation_problem",
)
REASON = "_assessment_reason"
"""Per-row recovery reason, set before any convention rewrite changes the class."""


def key(row: dict[str, str]) -> tuple[str, ...]:
    return tuple(row.get(column) or "" for column in KEY_COLUMNS)


def recovered(row: dict[str, str]) -> str | None:
    """Why a changed row is assessed here, or ``None``.

    A rejected or model-less row is never assessed: it has no measured product.
    """
    if row.get("annotation_problem") or row["reconstitution_class"] == "no_transcript_model":
        return None
    before, after = row["before_class"], row["reconstitution_class"]
    if after in TRANSLATED_CLASSES and before not in TRANSLATED_CLASSES:
        return "new_translated_class"
    if (
        after == "frame_convention_dependent"
        and row.get("alternative_convention_class") in TRANSLATED_CLASSES
    ):
        return "translated_under_alternative_convention"
    return None


def select_rows(
    cohort: str, screen: list[dict[str, str]], changed: list[dict[str, str]]
) -> list[dict[str, Any]]:
    """Every retained row of each sample with a recovered row, for the flag pass.

    Burden needs whole samples, so all the sample's rows are selected; only rows
    matched one-for-one to a recovered changed row carry :data:`REASON`.
    """
    reasons: dict[tuple[str, ...], list[str]] = {}
    for row in changed:
        why = recovered(row)
        if why:
            reasons.setdefault(key(row), []).append(why)
    samples = {k[0] for k in reasons}
    selected = []
    for row in screen:
        if row["sample_id"] not in samples or row["reconstitution_class"] == "no_shared_family":
            continue
        pending = reasons.get(key(row))
        why = pending.pop(0) if pending else None
        if why == "translated_under_alternative_convention":
            row = judged_on_alternative(row)
        selected.append({**row, "cohort": cohort, REASON: why})
    return selected


def assessed_rows(annotated: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Flagged rows admitted to the assessed aggregate (recovered, validated only)."""
    assessed = []
    for row in annotated:
        row = dict(row)
        why = row.pop(REASON, None)
        if why is None:
            continue
        audit = audit_row(row, {}, {}, set())
        assessed.append(
            {
                "assessment_reason": why,
                "judged_class": row["reconstitution_class"],
                "readthrough": audit["readthrough"],
                "minor_side": audit["minor_side"],
                "flags_pass": audit["flags_pass"],
                "strict": audit["strict"],
                **row,
            }
        )
    return assessed


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--tcga-gtex", type=Path, required=True)
    parser.add_argument("--repeats", required=True)
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--cohort", action="append", required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    superdups, rmsk = (Path(part) for part in args.repeats.split(","))
    for path in (superdups, rmsk, args.tcga_gtex):
        if not path.is_file():
            raise FileNotFoundError(f"required input is missing: {path}")

    selected: list[dict[str, Any]] = []
    for spec in args.cohort:
        cohort, screen, changed = spec.split("=")
        own = select_rows(cohort, read_tsv(Path(screen)), read_tsv(Path(changed)))
        selected += own
        samples = {row["sample_id"] for row in own}
        print(f"{cohort}: {len(samples)} samples, {len(selected)} rows so far", flush=True)

    sequences = EnsemblSequenceSource(BUILD, args.cache_dir / f"flags_{BUILD}")
    annotated = annotate_rows(
        selected,
        sequences={BUILD: sequences},
        repeat_tracks={BUILD: RepeatTracks(BUILD, superdups, rmsk)},
        repeat_unavailable={},
        tcga_gtex_table=args.tcga_gtex,
        progress=lambda line: print(line, flush=True),
        prefetch_workers=args.workers,
    )
    assessed = assessed_rows(annotated)
    args.out.mkdir(parents=True, exist_ok=True)
    columns = list(dict.fromkeys(column for row in assessed for column in row))
    with gzip.open(args.out / "recovered_rows_flagged.tsv.gz", "wt", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(assessed)
    summary: dict[str, Any] = {}
    for cohort in sorted({row["cohort"] for row in assessed}):
        own = [row for row in assessed if row["cohort"] == cohort]
        summary[cohort] = {
            "rows": len(own),
            "by_reason_and_judged_class": dict(
                Counter(f"{r['assessment_reason']}|{r['judged_class']}" for r in own)
            ),
            "flag_counts": {
                flag: dict(Counter(str(r[flag]) for r in own))
                for flag in FLAG_COLUMNS
                if flag.endswith("_flag")
            },
            "strict_rows": sum(r["strict"] for r in own),
            "strict_clean_rows": sum(
                r["strict"] and r["judged_class"] == "clean_reconstitution" for r in own
            ),
            "strict_fusions": sorted({r["fusion_name"] for r in own if r["strict"]}),
        }
    (args.out / "recovered_rows_flag_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
