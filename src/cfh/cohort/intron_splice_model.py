"""Per-event breakpoint context: location, retained-intron product, splice evidence.

Reads rows a domain screen already wrote (one row per event and Pfam family,
or one ``no_shared_family`` row) and adds new columns. It never rewrites a
screen column: callers write the new columns to new files and keep every
pre-existing column verbatim.

Rules every column follows:

- A row whose transcript the screen rejected (``annotation_problem``) voids
  every derived column of its event: both ends are ``not_assessed`` with the
  rejection as the reason, and no retained product or splice evidence is
  computed under either coordinate convention.
- A gene with no transcript model is ``no_transcript_model``, never a
  negative; a missing breakpoint, a malformed coordinate, chromosome or
  transcript ID, or a transcript other than the one the screen used is
  ``not_assessed``.
- A failed or partial sequence fetch makes the retained product and the
  splice evidence ``not_assessed`` (:mod:`cfh.mapping.genomic_windows` never
  caches it).
- The spliced product the screen predicted is never replaced; it is labelled
  in ``spliced_product_basis`` and the retained product is reported beside it.
- Each product carries an NMD call (:mod:`cfh.mapping.nmd`); the spliced
  product is re-predicted with the screen's own parameters and must reproduce
  the screen row's junction, or its NMD call is ``not_assessed``.
- Each end carries a breakpoint resolution
  (:mod:`cfh.mapping.breakpoint_uncertainty`), and each product says whether
  it is determined given that resolution; a breakpoint is never assumed precise.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from cfh.mapping.breakpoint_context import (
    REGION_NO_TRANSCRIPT_MODEL,
    REGION_NOT_ASSESSED,
    EndLocation,
    locate_end,
    not_located,
    structure_model,
    valid_transcript_id,
)
from cfh.mapping.breakpoint_uncertainty import (
    RETAINED_DETERMINED,
    SPLICED_DETERMINED,
    EndResolution,
    classify_end,
    product_status,
)
from cfh.mapping.genomic_windows import valid_chromosome
from cfh.mapping.intron_retention import (
    DIRECT_JOIN_LABEL,
    SPLICED_PRODUCT_LABEL,
    STATUS_NOT_ASSESSED,
    RetainedProduct,
    WindowSource,
    retained_intron_product,
)
from cfh.mapping.junction_event import JUNCTION_EVIDENCE_RNA, REJECTION_COLUMN, known_family
from cfh.mapping.junction_translation import (
    MECHANISM_MID_EXON,
    MECHANISM_SPLICE,
    MECHANISM_SPLICE_SITE_UNRESOLVED,
    SPLICE_SNAP_MAX_NT,
    TranscriptModel,
    predict_junction,
)
from cfh.mapping.nmd import NmdCall, retained_nmd, spliced_nmd
from cfh.mapping.nmd import not_assessed as nmd_not_assessed
from cfh.mapping.splice_evidence import SpliceEvidence, splice_evidence
from cfh.mapping.transcript_models import (
    ResolvedTranscript,
    TranscriptModelSource,
    source_annotated_transcripts,
)

PROBLEM_MISSING = "missing"
PROBLEM_REJECTED = "rejected"


@dataclass(frozen=True)
class EndInput:
    """What a cohort knows about one end beyond the screen row.

    ``problem`` is the end's own transcript problem (``problem_kind``
    :data:`PROBLEM_MISSING` or :data:`PROBLEM_REJECTED`), from an identity and
    strand check run on this end alone. ``breakpoint`` replaces a blank screen
    breakpoint with the source's own coordinate for the gene's site, recorded
    as ``breakpoint_source``; ``breakpoint_problem`` says why there is none.
    """

    problem: str | None = None
    problem_kind: str | None = None
    breakpoint: int | None = None
    breakpoint_source: str = "screen"
    breakpoint_problem: str | None = None


OUT_OF_SCOPE_REASON = (
    "outside scope: the screen predicts a spliced product only for events whose "
    "partners share a Pfam family"
)


def _position(value: object) -> int | None:
    if isinstance(value, int) and not isinstance(value, bool):
        return value if value > 0 else None
    if isinstance(value, str) and value.isascii() and value.isdigit():
        number = int(value)
        return number if number > 0 else None
    return None


def spliced_product_basis(row: Mapping[str, Any]) -> str:
    """How the screen's own product for ``row`` was built (a label, never a call)."""
    mechanism = row.get("junction_mechanism") or ""
    if mechanism == MECHANISM_SPLICE:
        return SPLICED_PRODUCT_LABEL
    if mechanism == MECHANISM_MID_EXON:
        return DIRECT_JOIN_LABEL
    if mechanism == MECHANISM_SPLICE_SITE_UNRESOLVED:
        return "no spliced product: a break is inside the splice site it relies on"
    return "no product predicted by the screen"


class EventContext:
    """Resolve, locate and (optionally) build products for one event."""

    def __init__(
        self,
        source: TranscriptModelSource,
        windows: WindowSource | None,
        genome_build: str,
        precision_note: str = "",
    ):
        self.source = source
        self.windows = windows
        self.genome_build = genome_build
        self.precision_note = precision_note
        """Why the cohort's source has no precision field (empty when it has one)."""

    def _resolve(
        self, gene: str, annotation: str | None, screen_transcript: str
    ) -> tuple[ResolvedTranscript | None, EndLocation | None]:
        resolved = self.source.resolve(gene, source_annotated_transcripts(annotation, gene))
        if resolved.transcript is None:
            return None, not_located(
                REGION_NO_TRANSCRIPT_MODEL, resolved.note or f"no transcript for {gene}"
            )
        if screen_transcript and resolved.transcript_id != screen_transcript:
            return None, not_located(
                REGION_NOT_ASSESSED,
                f"{gene} resolves to {resolved.transcript_id}, the screen used {screen_transcript}",
            )
        if valid_transcript_id(resolved.transcript_id) is None:
            return None, not_located(
                REGION_NOT_ASSESSED, f"{gene}: malformed transcript ID {resolved.transcript_id!r}"
            )
        return resolved, None

    def locate(
        self, row: Mapping[str, Any], side: str, end: EndInput | None = None
    ) -> tuple[EndLocation, ResolvedTranscript | None]:
        """Location of one end (``side`` is ``five_prime`` or ``three_prime``).

        Without ``end``, a row the screen rejected voids both ends. With it, the
        end's own identity check decides: a missing transcript is
        ``no_transcript_model``, a rejected one ``not_assessed``, and an end that
        passed is located even when the partner's transcript failed.
        """
        gene = row.get(f"{side}_gene") or ""
        screen_transcript = row.get(f"{side}_ensembl_transcript") or ""
        if end is not None and end.problem:
            if end.problem_kind == PROBLEM_MISSING:
                return not_located(REGION_NO_TRANSCRIPT_MODEL, end.problem), None
            return (
                not_located(
                    REGION_NOT_ASSESSED, f"transcript rejected: {end.problem}", screen_transcript
                ),
                None,
            )
        rejection = row.get(REJECTION_COLUMN)
        if end is None and rejection:
            return (
                not_located(
                    REGION_NOT_ASSESSED, f"transcript rejected: {rejection}", screen_transcript
                ),
                None,
            )
        resolved, problem = self._resolve(gene, row.get("source_annotation"), screen_transcript)
        if problem is not None:
            return problem, None
        assert resolved is not None and resolved.transcript is not None
        raw = end.breakpoint if end is not None and end.breakpoint is not None else None
        position = _position(raw if raw is not None else row.get(f"{side}_breakpoint"))
        if position is None:
            return (
                not_located(
                    REGION_NOT_ASSESSED,
                    (end.breakpoint_problem if end is not None else None)
                    or f"no usable {side.replace('_', ' ')} breakpoint "
                    f"({row.get(f'{side}_breakpoint')!r})",
                    resolved.transcript_id,
                ),
                None,
            )
        model, model_problem = structure_model(gene, resolved.transcript, self.genome_build)
        if model is None:
            return (
                not_located(
                    REGION_NO_TRANSCRIPT_MODEL, model_problem or "no model", resolved.transcript_id
                ),
                None,
            )
        return locate_end(model, position), resolved

    def products(
        self,
        row: Mapping[str, Any],
        five: ResolvedTranscript | None,
        three: ResolvedTranscript | None,
    ) -> Products:
        """Retained products (both conventions), splice evidence and NMD calls."""

        def unassessed(reason: str) -> Products:
            return Products.unassessed(reason)

        if row.get(REJECTION_COLUMN):
            return unassessed(f"transcript rejected: {row[REJECTION_COLUMN]}")
        if five is None or three is None:
            return unassessed("a partner has no located transcript")
        if self.windows is None:
            return unassessed("no sequence source")
        five_model, five_problem = self.source.model(five)
        three_model, three_problem = self.source.model(three)
        if five_model is None or three_model is None:
            return unassessed(five_problem or three_problem or "no transcript model")
        five_chromosome = valid_chromosome(row.get("five_prime_chromosome"))
        three_chromosome = valid_chromosome(row.get("three_prime_chromosome"))
        five_position = _position(row.get("five_prime_breakpoint"))
        three_position = _position(row.get("three_prime_breakpoint"))
        if None in (five_chromosome, three_chromosome, five_position, three_position):
            return unassessed("missing or invalid chromosome or breakpoint")
        assert five_chromosome and three_chromosome and five_position and three_position
        default, alternative, evidence = self._build(
            five_model,
            five_position,
            five_chromosome,
            three_model,
            three_position,
            three_chromosome,
        )
        return Products(
            default,
            alternative,
            evidence,
            screen_spliced_nmd(row, five_model, five_position, three_model, three_position),
            retained_product_nmd(default, five_model, three_model),
        )

    def _build(
        self,
        five: TranscriptModel,
        five_position: int,
        five_chromosome: str,
        three: TranscriptModel,
        three_position: int,
        three_chromosome: str,
    ) -> tuple[RetainedProduct, RetainedProduct, SpliceEvidence]:
        assert self.windows is not None
        default = retained_intron_product(
            five,
            five_position,
            five_chromosome,
            three,
            three_position,
            three_chromosome,
            self.windows,
        )
        alternative = retained_intron_product(
            five,
            five_position,
            five_chromosome,
            three,
            three_position + three.strand,
            three_chromosome,
            self.windows,
        )
        evidence = splice_evidence(
            five,
            five_position,
            five_chromosome,
            three,
            three_position,
            three_chromosome,
            self.windows,
        )
        return default, alternative, evidence


@dataclass(frozen=True)
class Products:
    retained: RetainedProduct
    alternative: RetainedProduct
    evidence: SpliceEvidence
    spliced_nmd: NmdCall
    retained_nmd: NmdCall

    @classmethod
    def unassessed(cls, reason: str) -> Products:
        return cls(
            RetainedProduct(STATUS_NOT_ASSESSED, reason),
            RetainedProduct(STATUS_NOT_ASSESSED, reason),
            SpliceEvidence(STATUS_NOT_ASSESSED, reason),
            nmd_not_assessed(reason),
            nmd_not_assessed(reason),
        )


def screen_spliced_nmd(
    row: Mapping[str, Any],
    five: TranscriptModel,
    five_position: int,
    three: TranscriptModel,
    three_position: int,
) -> NmdCall:
    """NMD call for the screen's own product, re-predicted with the screen's parameters.

    The re-prediction must reproduce the screen row (transcripts, mechanism, 5'
    bases kept and 3' CDS start); any difference is ``not_assessed``.
    """
    mechanism = row.get("junction_mechanism") or ""
    if mechanism not in (MECHANISM_SPLICE, MECHANISM_MID_EXON):
        return nmd_not_assessed(f"the screen predicts no product ({mechanism or 'none'})")
    rna = row.get("junction_evidence") == JUNCTION_EVIDENCE_RNA
    imprecise = str(row.get("breakpoint_precision") or "").upper() == "IMPRECISE"
    prediction = predict_junction(
        str(row.get("five_prime_gene") or ""),
        five_position,
        five,
        str(row.get("three_prime_gene") or ""),
        three_position,
        three,
        five.genome_build,
        rna_junction=rna,
        splice_snap_nt=SPLICE_SNAP_MAX_NT if rna or imprecise else 0,
    )
    expected = {
        "five_prime_ensembl_transcript": five.transcript_id,
        "three_prime_ensembl_transcript": three.transcript_id,
        "junction_mechanism": prediction.mechanism,
        "five_prime_cds_retained": str(prediction.five_prime_cds_retained),
        "three_prime_cds_start": str(prediction.three_prime_cds_start),
    }
    differs = [
        f"{key} {row.get(key)!r} != {value!r}"
        for key, value in expected.items()
        if str(row.get(key) or "") != value
    ]
    if differs:
        return nmd_not_assessed("re-prediction differs from the screen row: " + "; ".join(differs))
    return spliced_nmd(prediction, five, three)


def retained_product_nmd(
    product: RetainedProduct, five: TranscriptModel, three: TranscriptModel
) -> NmdCall:
    """NMD call for an assessed retained-intron product."""
    if product.status != "assessed":
        return nmd_not_assessed(f"retained product {product.status}: {product.reason}")
    if None in (product.prefix_nt, product.before_suffix_nt, product.suffix_cds_start):
        return nmd_not_assessed("retained product layout missing")
    assert product.prefix_nt is not None and product.before_suffix_nt is not None
    assert product.suffix_cds_start is not None
    return retained_nmd(
        five,
        three,
        prefix_nt=product.prefix_nt,
        before_suffix_nt=product.before_suffix_nt,
        suffix_cds_start=product.suffix_cds_start,
        stop_offset=product.stop_offset_nt,
    )


ALTERNATIVE_RETAINED_COLUMNS = (
    "alternative_convention_retained_status",
    "alternative_convention_retained_reason",
    "alternative_convention_retained_first_stop_region",
    "alternative_convention_retained_protein_length_aa",
    "alternative_convention_retained_three_prime_frame",
    "alternative_convention_retained_any_domain_survives",
)


def event_columns(
    context: EventContext,
    rows: Sequence[Mapping[str, Any]],
    *,
    build_products: bool,
    ends: Mapping[str, EndInput] | None = None,
) -> dict[str, Any]:
    """New columns for one event, from its screen rows (all of one event).

    ``build_products`` is set for events in the product scope (a shared Pfam
    family); other events get location only, and their product columns say
    they are out of scope.
    """
    first = dict(rows[0])
    rejection = next((r.get(REJECTION_COLUMN) for r in rows if r.get(REJECTION_COLUMN)), None)
    if rejection:
        first[REJECTION_COLUMN] = rejection
    ends = ends or {}
    five_location, five = context.locate(first, "five_prime", ends.get("five_prime"))
    three_location, three = context.locate(first, "three_prime", ends.get("three_prime"))
    columns: dict[str, Any] = {}
    resolutions: list[EndResolution] = []
    for side, location, resolved in (
        ("five_prime", five_location, five),
        ("three_prime", three_location, three),
    ):
        end = ends.get(side)
        located = location.location_status == "assessed"
        columns.update(location.columns(side))
        model = None
        if located and resolved is not None:
            model, _ = structure_model(
                str(first.get(f"{side}_gene") or ""), resolved.transcript, context.genome_build
            )
        resolution = classify_end(
            model if not rejection else None,
            precision=first.get("breakpoint_precision"),
            source_note=context.precision_note,
        )
        resolutions.append(resolution)
        columns.update(resolution.columns(side))
        columns[f"{side}_location_breakpoint"] = (
            (
                end.breakpoint
                if end and end.breakpoint is not None
                else first.get(f"{side}_breakpoint")
            )
            if located
            else None
        )
        columns[f"{side}_location_breakpoint_source"] = (
            (end.breakpoint_source if end else "screen") if located else None
        )
    if rejection:
        # Products are event-level: a rejected transcript voids them even when
        # one end could be located on its own.
        five = three = None
    if build_products or rejection:
        products = context.products(first, five, three)
    else:
        products = Products.unassessed(OUT_OF_SCOPE_REASON)
    columns.update(products.retained.columns())
    alt = products.alternative.columns("alternative_convention_retained")
    columns.update({key: alt[key] for key in ALTERNATIVE_RETAINED_COLUMNS})
    columns.update(products.evidence.columns())
    columns.update(products.spliced_nmd.columns("spliced"))
    columns.update(products.retained_nmd.columns("retained"))
    for label, determined in (("spliced", SPLICED_DETERMINED), ("retained", RETAINED_DETERMINED)):
        status, reason = product_status(resolutions, determined)
        columns[f"{label}_breakpoint_status"] = status
        columns[f"{label}_breakpoint_reason"] = reason
    return columns


def family_retained_status(retained_domains: str | None, family: str, partner: str) -> str | None:
    """Status(es) of ``family``'s copies on ``partner`` in a retained product's domain list."""
    if not retained_domains or not family:
        return None
    found = [
        item.rsplit(":", 1)[1]
        for item in retained_domains.split(";")
        if item.startswith(f"{family}:{partner}:")
    ]
    return ",".join(found) or "no_copy"


def in_product_scope(rows: Sequence[Mapping[str, Any]]) -> bool:
    """An event the screen predicted a product for: some row has a known shared family."""
    return any(known_family(row) for row in rows)


def contested_identity(rows: Sequence[Mapping[str, Any]]) -> str | None:
    """Why an event's screen rows disagree on transcript acceptance, else ``None``.

    Two screen rows can share an event key (same sample, genes and breakpoints)
    yet carry different gene identities, so one is rejected and the other is
    not. The event then has a rejected transcript, and every derived column is
    void, including the ends' locations.
    """
    verdicts = {bool(row.get(REJECTION_COLUMN)) for row in rows}
    if len(verdicts) < 2:
        return None
    problem = next(str(r[REJECTION_COLUMN]) for r in rows if r.get(REJECTION_COLUMN))
    return f"screen rows for this event disagree on transcript identity ({problem})"


def void_contested_ends(
    rows: Sequence[Mapping[str, Any]], ends: Mapping[str, EndInput]
) -> dict[str, EndInput]:
    """``ends`` unchanged, or both replaced by a rejection when the rows are contested."""
    problem = contested_identity(rows)
    if problem is None:
        return dict(ends)
    return {side: EndInput(problem, PROBLEM_REJECTED) for side in ends}


def counts_as_domain_survival(event: Mapping[str, Any]) -> bool:
    """Whether an event's retained product may count as evidence of a surviving domain.

    Only an assessed retained product with a domain left (intact or truncated)
    whose NMD call is ``no`` counts: a product predicted to trigger NMD
    (``likely_not_translated``) or whose NMD call is ``not_assessed`` never does.
    """
    survives = event.get("retained_any_domain_survives")
    return (
        event.get("retained_status") == "assessed"
        and event.get("retained_nmd_predicted") == "no"
        and (survives is True or survives == "True")
    )
