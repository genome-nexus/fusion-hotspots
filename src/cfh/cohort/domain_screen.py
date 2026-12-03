"""Screen every fusion in a cohort for domains rebuilt at the junction.

``any_domain`` evaluates every Pfam family the two partners share.
``key_domain`` restricts that to each gene's key domain family, the family the
per-gene pipeline checks. The two modes differ only in which families are
examined. Output is one row per event and family, plus a summary.

Breakpoint assignment
    Each partner's breakpoint is the one site position inside its transcript's
    locus (:func:`cfh.real_benchmark._target_breakpoint`). In a gene cluster
    (protocadherins, UGT1A) both positions fall inside a partner's locus, so
    position alone cannot assign them. When the row names the partner at exactly
    one site and the other partner at the other site, that named site's
    position is used, provided it lies inside the named gene's own transcript
    locus and the other site's position lies inside the other partner's locus
    (``*_breakpoint_assignment`` = ``named_site``). A row that does not name its
    partners that way keeps the ambiguous-breakpoint reason and is counted under
    ``ambiguous_unnamed`` in ``breakpoint_assignment_counts``; a row whose names
    contradict the positions (cBioPortal can pair a label with the other
    partner's coordinate) is counted under ``ambiguous_inconsistent_names``.

Near-splice-site snap
    RNA splice junctions (rows with ``Junction_Evidence`` =
    ``rna_splice_junction``) and DNA breakpoints labelled ``IMPRECISE`` are
    screened with ``splice_snap_nt`` = :data:`SPLICE_SNAP_MAX_NT`: an intronic
    break 1-3 nt from the splice site it relies on is moved onto it and the move
    is recorded in ``splice_site_snap``. Precise DNA breakpoints are never
    snapped.
"""

from __future__ import annotations

import copy
import csv
import json
from collections import Counter
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any, Callable

import pandas as pd

from cfh.cohort.auto_config import PfamDescriptionSource, select_key_domain
from cfh.genes.registry import load_gene_config
from cfh.ingestion.open_fusion_sv_adapter import reported_strand_problem
from cfh.mapping.domain_reconstitution import pfam_hit_for_interval
from cfh.mapping.genome_nexus_source import CanonicalTranscript
from cfh.mapping.junction_event import (
    COVERAGE_COLUMNS,
    JUNCTION_CALL_COLUMNS,
    JUNCTION_EVIDENCE_RNA,
    MODE_ANY_DOMAIN,
    MODE_KEY_DOMAIN,
    NO_SHARED_FAMILY,
    READ_SUPPORT_COLUMNS,
    REJECTION_COLUMN,
    SEQUENCE_CONTEXT_COLUMNS,
    SUPPORT_PASSTHROUGH_COLUMNS,
    assess_event,
    known_family,
    read_support_columns,
    void_junction_call,
)
from cfh.mapping.junction_translation import SPLICE_SNAP_MAX_NT
from cfh.mapping.transcript_models import TranscriptModelSource, source_annotated_transcripts
from cfh.model.fusion_event import FusionEvent
from cfh.normalization.event_normalizer import normalize
from cfh.real_benchmark import _target_breakpoint

SCREEN_COLUMNS = (
    "sample_id",
    "patient_id",
    "fusion_name",
    "five_prime_gene",
    "three_prime_gene",
    "five_prime_breakpoint",
    "three_prime_breakpoint",
    "five_prime_chromosome",
    "three_prime_chromosome",
    *JUNCTION_CALL_COLUMNS,
    *READ_SUPPORT_COLUMNS,
    "source_annotation",
    *SEQUENCE_CONTEXT_COLUMNS,
    "five_prime_breakpoint_assignment",
    "three_prime_breakpoint_assignment",
    *COVERAGE_COLUMNS,
    REJECTION_COLUMN,
)

ASSIGNED_POSITIONAL = "positional"
ASSIGNED_NAMED_SITE = "named_site"
AMBIGUOUS_UNNAMED = "ambiguous_unnamed"
AMBIGUOUS_INCONSISTENT_NAMES = "ambiguous_inconsistent_names"
UNASSIGNED = "unassigned"


def is_screenable_fusion(event: FusionEvent) -> bool:
    """A two-gene protein fusion with a known 5' and 3' partner."""
    five, three = event.Five_prime_gene, event.Three_prime_gene
    return bool(
        five
        and three
        and five != three
        and event.Is_protein_fusion
        and not event.Is_antisense
        and "fusion" in str(event.Event_info or "").lower()
    )


def key_domain_family(
    gene: str,
    canonical: CanonicalTranscript | None,
    description_source: PfamDescriptionSource | None = None,
) -> str | None:
    """The Pfam family of ``gene``'s key domain, curated first, then automatic."""
    if canonical is None:
        return None
    try:
        config = load_gene_config(gene)
    except FileNotFoundError:
        config = None
    if config is not None and config.key_domains:
        key = config.key_domains[0]
        if key.accession and key.accession.startswith("PF"):
            return key.accession
        hit = pfam_hit_for_interval(canonical.pfam_domains, key.start_aa, key.end_aa)
        if hit is not None:
            return hit.pfam_id
    auto = select_key_domain(canonical.pfam_domains, description_source)
    return auto.accession if auto is not None else None


def _site_position(row: dict[str, Any], site: str) -> int | None:
    value = row.get(f"{site}_Position")
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _named_site_breakpoint(
    row: dict[str, Any],
    gene: str,
    other_gene: str,
    span: tuple[int, int],
    other_span: tuple[int, int] | None,
) -> tuple[int | None, str]:
    """``(position, assignment)`` from the site naming ``gene``.

    Used only when both site positions lie in ``gene``'s locus. The row must
    name ``gene`` at exactly one site and ``other_gene`` at the other; the
    named position must lie inside ``span`` (``gene``'s own transcript locus)
    and the other site's inside ``other_span``, so a label paired with the
    other partner's coordinate is never trusted.
    """
    named = [site for site in ("Site1", "Site2") if row.get(f"{site}_Hugo_Symbol") == gene]
    if len(named) != 1:
        return None, AMBIGUOUS_UNNAMED
    other = "Site2" if named[0] == "Site1" else "Site1"
    if row.get(f"{other}_Hugo_Symbol") != other_gene:
        return None, AMBIGUOUS_UNNAMED
    position, other_position = _site_position(row, named[0]), _site_position(row, other)
    if (
        position is None
        or other_position is None
        or other_span is None
        or not span[0] <= position <= span[1]
        or not other_span[0] <= other_position <= other_span[1]
    ):
        return None, AMBIGUOUS_INCONSISTENT_NAMES
    return position, ASSIGNED_NAMED_SITE


def _partner_breakpoint(
    row: dict[str, Any],
    gene: str,
    other_gene: str,
    span: tuple[int, int] | None,
    other_span: tuple[int, int] | None,
) -> tuple[int | None, str | None, str]:
    """``(position, error, assignment)`` for ``gene``'s breakpoint."""
    if span is None:
        return None, f"{gene} transcript has no exon coordinates", UNASSIGNED
    try:
        return _target_breakpoint(row, gene, span), None, ASSIGNED_POSITIONAL
    except ValueError as exc:
        positions = [_site_position(row, site) for site in ("Site1", "Site2")]
        both_inside = all(p is not None and span[0] <= p <= span[1] for p in positions)
        if not both_inside:
            return None, str(exc), UNASSIGNED
        named, assignment = _named_site_breakpoint(row, gene, other_gene, span, other_span)
        return named, None if named is not None else str(exc), assignment


REPORTED_STRANDS = {"+": 1, "-": -1}
"""The only reported-strand values that can verify an alias-resolved partner."""


def _alias_problem(
    row: dict[str, Any], source: TranscriptModelSource, sides: tuple[tuple[str, Any, str], ...]
) -> str | None:
    """Why a partner reached through a retired symbol is not the row's gene, or ``None``.

    Every rejection takes the same path (the caller voids the call and its read
    support):

    - **gene ID**: a transcript was found under the current HGNC symbol but its
      Genome Nexus gene ID is not HGNC's (or cannot be checked);
    - **strand**: the row reports the partner's transcribed strand (open tables)
      and the accepted transcript's exons are on the other strand;
    - **malformed strand**: the row reports a strand that is neither ASCII ``+``
      nor ``-`` (e.g. a Unicode minus), so identity cannot be verified. This marks
      the row ``not_assessed`` rather than aborting the screen: one bad cell in a
      large public table should not stop it, and the row is counted, not passed.

    A blank strand is not a problem (the gene ID has already been checked), and a
    retired symbol with no transcript under either name is missing data, not a
    rejection.
    """
    for gene, resolved, strand_column in sides:
        identity = source.alias_identity_problems.get(gene)
        if identity:
            return (
                f"{gene} is a retired HGNC symbol for {source.unresolved_aliases.get(gene)}; "
                f"{identity} (alias identity not verified; not assessed)"
            )
        if source.current_symbol(gene) == gene or resolved.transcript is None:
            continue
        reported = str(row.get(strand_column) or "").strip()
        if not reported:
            continue
        current = source.current_symbol(gene)
        if reported not in REPORTED_STRANDS:
            return (
                f"{gene} resolved under its current symbol {current}, but the row's reported "
                f"strand {reported!r} is not '+' or '-' (alias identity not verified; "
                "not assessed)"
            )
        strands = {exon.strand for exon in resolved.transcript.exons}
        if strands != {REPORTED_STRANDS[reported]}:
            return (
                f"{gene} resolved under its current symbol {current}, but "
                f"the row reports strand {reported} and the transcript's exons are on "
                f"{sorted(strands)} (alias identity not verified; not assessed)"
            )
    return None


def _splice_snap_nt(row: dict[str, Any], rna_junction: bool) -> int:
    precision = str(row.get("Breakpoint_Type") or "").strip().upper()
    imprecise = precision.replace("IMPPRECISE", "IMPRECISE") == "IMPRECISE"
    return SPLICE_SNAP_MAX_NT if rna_junction or imprecise else 0


def _site_chromosome(row: dict[str, Any], gene: str, position: int | None) -> str | None:
    """Chromosome of the site reporting ``position``, preferring ``gene``'s site."""
    if position is None:
        return None
    matches = []
    for site in ("Site1", "Site2"):
        try:
            same_position = int(row.get(f"{site}_Position")) == position  # type: ignore[arg-type]
        except (TypeError, ValueError):
            continue
        chromosome = _clean(row.get(f"{site}_Chromosome"))
        if same_position and chromosome is not None:
            matches.append((row.get(f"{site}_Hugo_Symbol") == gene, str(chromosome)))
    if not matches:
        return None
    named = [chromosome for is_gene, chromosome in matches if is_gene]
    candidates = set(named) or {chromosome for _, chromosome in matches}
    return candidates.pop() if len(candidates) == 1 else None


def _clean(value: Any) -> Any:
    return None if value is None or (isinstance(value, float) and pd.isna(value)) else value


def screen_cohort(
    raw_rows: pd.DataFrame,
    source: TranscriptModelSource,
    *,
    cohort: str,
    mode: str = MODE_ANY_DOMAIN,
    key_family: Callable[[str], str | None] | None = None,
    progress: Callable[[str], None] | None = None,
    passthrough_columns: Sequence[str] = (),
    keep_unshared_rows: bool = True,
    finalize_row: Callable[[dict[str, Any]], None] | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Screen ``raw_rows`` (see ``sv_parser``); returns ``(rows, summary)``.

    ``key_family`` is required in key-domain mode and maps a gene to its key
    family (see :func:`key_domain_family`). ``passthrough_columns`` are copied
    from each input row onto its output rows. With ``keep_unshared_rows``
    false, ``no_shared_family`` rows are counted in the summary but not
    returned, which bounds memory on very large tables; rows with no transcript
    model for a partner are likewise counted (as ``no_transcript_model``, never
    the negative ``no_shared_family``) but not returned. Rejected rows are always
    returned.

    ``finalize_row`` is called on every output row, after the screen's own
    identity checks and before the row is counted, so a caller's validation (the
    PCAWG gene-ID/strand check) can void it. Every summary aggregate is tallied
    from the finalized row, so none is computed before validation.
    """
    if mode not in (MODE_ANY_DOMAIN, MODE_KEY_DOMAIN):
        raise ValueError(f"unknown screen mode {mode!r}")
    if mode == MODE_KEY_DOMAIN and key_family is None:
        raise ValueError("key-domain mode requires key_family")

    events = normalize(raw_rows, None, cohort)
    pairs: list[tuple[dict[str, Any], FusionEvent]] = [
        (row.where(pd.notnull(row), None).to_dict(), event)
        for (_, row), event in zip(raw_rows.iterrows(), events, strict=True)
        if is_screenable_fusion(event)
    ]
    source.prefetch_canonical(
        sorted({g for _, e in pairs for g in (e.Five_prime_gene, e.Three_prime_gene) if g})
    )

    clash = set(passthrough_columns) & set(SCREEN_COLUMNS)
    if clash:
        # A passthrough copied last would overwrite a computed (or voided) value.
        raise ValueError(f"passthrough_columns collide with screen columns: {sorted(clash)}")

    rows: list[dict[str, Any]] = []
    tally = ScreenTally()
    # assess_event is a pure function of these inputs; recurrent junctions (the
    # same readthrough or paralogue join in many samples) are assessed once.
    assessed: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    for index, (row, event) in enumerate(pairs, start=1):
        five_gene, three_gene = event.Five_prime_gene, event.Three_prime_gene
        assert five_gene is not None and three_gene is not None
        annotation = row.get("Annotation")
        five = source.resolve(five_gene, source_annotated_transcripts(annotation, five_gene))
        three = source.resolve(three_gene, source_annotated_transcripts(annotation, three_gene))
        five_breakpoint, five_error, five_assignment = _partner_breakpoint(
            row, five_gene, three_gene, five.span, three.span
        )
        three_breakpoint, three_error, three_assignment = _partner_breakpoint(
            row, three_gene, five_gene, three.span, five.span
        )
        named_site = ASSIGNED_NAMED_SITE in (five_assignment, three_assignment)
        rna_junction = row.get("Junction_Evidence") == JUNCTION_EVIDENCE_RNA
        snap_nt = _splice_snap_nt(row, rna_junction)

        family_filter = None
        if mode == MODE_KEY_DOMAIN:
            assert key_family is not None
            allowed = {
                family
                for family in (key_family(five_gene), key_family(three_gene))
                if family is not None
            }
            family_filter = allowed.intersection

        build = _clean(row.get("NCBI_Build"))
        five_chromosome = _site_chromosome(row, five_gene, five_breakpoint)
        three_chromosome = _site_chromosome(row, three_gene, three_breakpoint)
        memo_key = (
            five_gene,
            five_breakpoint,
            three_gene,
            three_breakpoint,
            annotation,
            build,
            rna_junction,
            snap_nt,
            named_site,
            five_chromosome,
            three_chromosome,
        )
        if memo_key not in assessed:
            assessed[memo_key] = assess_event(
                five_prime_gene=five_gene,
                five_prime_breakpoint=five_breakpoint,
                three_prime_gene=three_gene,
                three_prime_breakpoint=three_breakpoint,
                annotation=annotation,
                genome_build=build,
                source=source,
                family_filter=family_filter,
                rna_junction=rna_junction,
                splice_snap_nt=snap_nt,
                shared_exon_guard=named_site,
                five_prime_chromosome=five_chromosome,
                three_prime_chromosome=three_chromosome,
            )
        calls = copy.deepcopy(assessed[memo_key])
        locus_note = "; ".join(error for error in (five_error, three_error) if error)
        # Every rejection (malformed strand on any row; alias gene ID or strand)
        # takes the same path: both conventions voided, read support blanked.
        rejection = reported_strand_problem(row) or _alias_problem(
            row,
            source,
            ((five_gene, five, "Open_strand_5p"), (three_gene, three, "Open_strand_3p")),
        )
        # No transcript for a partner: not_assessed, never evidence of no shared family.
        missing_model = None
        if not rejection and (five.transcript is None or three.transcript is None):
            absent = five if five.transcript is None else three
            missing_model = absent.note or f"no transcript model for {absent.gene}"
        for call in calls:
            if rejection:
                void_junction_call(call, rejection)
            elif missing_model:
                void_junction_call(call, missing_model, rejection=False)
            elif locus_note:
                call["no_product_reason"] = locus_note
                if call["reconstitution_class"] != NO_SHARED_FAMILY:
                    call["class_reason"] = locus_note
            voided = bool(rejection or missing_model)
            out = {
                "sample_id": _clean(row.get("Sample_Id")),
                "patient_id": event.Patient_id,
                "fusion_name": f"{five_gene}::{three_gene}",
                "five_prime_gene": five_gene,
                "three_prime_gene": three_gene,
                "five_prime_breakpoint": five_breakpoint,
                "three_prime_breakpoint": three_breakpoint,
                "five_prime_chromosome": five_chromosome,
                "three_prime_chromosome": three_chromosome,
                **{key: value for key, value in call.items() if key != REJECTION_COLUMN},
                # A voided row leaves no measured evidence for the junction.
                **(dict.fromkeys(READ_SUPPORT_COLUMNS) if voided else read_support_columns(row)),
                "source_annotation": annotation,
                "five_prime_breakpoint_assignment": five_assignment,
                "three_prime_breakpoint_assignment": three_assignment,
                **{
                    column: (
                        None
                        if voided and column in SUPPORT_PASSTHROUGH_COLUMNS
                        else _clean(row.get(column))
                    )
                    for column in passthrough_columns
                },
            }
            if rejection:
                # Last, so a caller's own columns keep their order.
                out[REJECTION_COLUMN] = rejection
            if finalize_row is not None:
                finalize_row(out)
            tally.add(out, missing_model=bool(missing_model))
            if not keep_unshared_rows and not out.get(REJECTION_COLUMN):
                if out["reconstitution_class"] == NO_SHARED_FAMILY or missing_model:
                    continue
            rows.append(out)
        if progress is not None and index % 200 == 0:
            progress(f"screened {index}/{len(pairs)} fusions")

    summary = tally.summary(screened_events=len(pairs), mode=mode)
    summary["splice_snap_max_nt"] = SPLICE_SNAP_MAX_NT
    # Retired symbols neither of whose names resolves: listed, never silent.
    summary["unresolved_retired_symbols"] = dict(sorted(source.unresolved_aliases.items()))
    summary["events_with_unresolved_retired_symbol"] = sum(
        bool({event.Five_prime_gene, event.Three_prime_gene} & source.unresolved_aliases.keys())
        for _, event in pairs
    )
    return rows, summary


class ScreenTally:
    """Every screen aggregate, tallied from each row's FINAL (validated) state.

    Class counts cover every row, retained or not. Shared-family aggregates
    (family rows, events, mechanisms, breakpoint assignments, splice snaps) cover
    only :func:`~cfh.mapping.junction_event.known_family` rows, so a rejected or
    model-less row is never counted as a measured shared-family result.
    """

    def __init__(self) -> None:
        self.class_counts: Counter[str] = Counter()
        self.mechanisms: Counter[str] = Counter()
        self.assignments: Counter[str] = Counter()
        self.snaps: Counter[str] = Counter()
        self.events: set[tuple[Any, ...]] = set()
        self.family_rows = 0
        self.rejected_rows = 0
        self.missing_model_rows = 0

    def add(self, row: dict[str, Any], *, missing_model: bool = False) -> None:
        self.class_counts[row["reconstitution_class"]] += 1
        if row.get(REJECTION_COLUMN):
            self.rejected_rows += 1
        elif missing_model:
            self.missing_model_rows += 1
        if not known_family(row):
            return
        self.family_rows += 1
        self.events.add((row["sample_id"], row["five_prime_gene"], row["three_prime_gene"]))
        self.mechanisms[str(row["junction_mechanism"])] += 1
        for side in ("five_prime", "three_prime"):
            self.assignments[str(row.get(f"{side}_breakpoint_assignment"))] += 1
        if row.get("splice_site_snap") not in (None, "none"):
            self.snaps["either"] += 1
        if row.get("five_prime_splice_snap_nt") or row.get("three_prime_splice_snap_nt"):
            self.snaps["default"] += 1
        if row.get("alternative_convention_five_prime_splice_snap_nt") or row.get(
            "alternative_convention_three_prime_splice_snap_nt"
        ):
            self.snaps["alternative"] += 1

    def summary(self, *, screened_events: int, mode: str) -> dict[str, Any]:
        return {
            "mode": mode,
            "screened_fusion_events": screened_events,
            "events_with_a_shared_family": len(self.events),
            "family_rows": self.family_rows,
            "class_counts": dict(sorted(self.class_counts.items())),
            "mechanism_counts": dict(sorted(self.mechanisms.items())),
            # Per partner breakpoint of every shared-family row.
            "breakpoint_assignment_counts": dict(sorted(self.assignments.items())),
            # Shared-family rows with a snap under either convention, and under each.
            "splice_site_snapped_rows": self.snaps["either"],
            "splice_site_snapped_rows_default": self.snaps["default"],
            "splice_site_snapped_rows_alternative": self.snaps["alternative"],
            # Rows voided because a transcript is not the reported gene, or the
            # row's reported strand is malformed (all kinds; was alias_strand_mismatch_rows).
            "transcript_rejected_rows": self.rejected_rows,
            # Rows with no transcript model for a partner (not_assessed).
            "missing_model_rows": self.missing_model_rows,
        }


def summarize_screen(
    rows: Iterable[dict[str, Any]],
    *,
    screened_events: int,
    mode: str,
    class_counts: Counter[str] | None = None,
) -> dict[str, Any]:
    """Counts by class plus the shared-family aggregates of :class:`ScreenTally`.

    ``class_counts`` overrides the counts taken from ``rows``, for a screen
    that did not retain all of its rows.
    """
    tally = ScreenTally()
    for row in rows:
        tally.add(row)
    summary = tally.summary(screened_events=screened_events, mode=mode)
    if class_counts is not None:
        summary["class_counts"] = dict(sorted(class_counts.items()))
    return summary


def write_screen_outputs(
    rows: list[dict[str, Any]],
    summary: dict[str, Any],
    output_dir: str | Path,
    extra_columns: Sequence[str] = (),
) -> dict[str, Path]:
    """Write ``domain_screen.tsv`` and ``domain_screen_summary.json``.

    ``extra_columns`` (e.g. a screen's passthrough columns) follow
    :data:`SCREEN_COLUMNS`.
    """
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    table = destination / "domain_screen.tsv"
    with table.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[*SCREEN_COLUMNS, *extra_columns],
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)
    summary_path = destination / "domain_screen_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return {"domain_screen_tsv": table, "domain_screen_summary": summary_path}
