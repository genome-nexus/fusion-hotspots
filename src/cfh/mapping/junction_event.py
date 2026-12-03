"""Assess one structural-variant event's junction, one row per Pfam family.

This is the adapter between a cohort's rows and the pure core in
:mod:`cfh.mapping.junction_translation`. Row fields that vary by cohort stay
here, so the core takes only genes, breakpoints, transcripts and a build.
"""

from __future__ import annotations

from typing import Any, Callable, Mapping, MutableMapping

from cfh.mapping.junction_domain_classifier import (
    FRAME_CONVENTION_DEPENDENT,
    NO_TRANSCRIPT_MODEL,
    OUT_OF_FRAME,
    ReconstitutionCall,
    classify_family,
)
from cfh.mapping.junction_translation import (
    CONVENTION_BOTH_BASES_RETAINED,
    CONVENTION_THREE_PRIME_BASE_DROPPED,
    FRAME_IN,
    MECHANISM_NONE,
    JunctionPrediction,
    TranscriptModel,
    _coding_segments,
    predict_junction,
)
from cfh.mapping.transcript_models import (
    ResolvedTranscript,
    TranscriptModelSource,
    source_annotated_transcripts,
)

NO_SHARED_FAMILY = "no_shared_family"
"""Screen-level outcome: the two transcripts share no (selected) Pfam family,
so there is nothing to classify."""

MODE_ANY_DOMAIN = "any_domain"
MODE_KEY_DOMAIN = "key_domain"

READ_SUPPORT_COLUMNS = (
    "tumor_split_reads",
    "tumor_paired_end_reads",
    "tumor_variant_count",
    "normal_variant_count",
    "breakpoint_precision",
)

SUPPORT_PASSTHROUGH_COLUMNS = frozenset(
    {
        # Open tables: normalized read support and read-level validation.
        "Open_ffpm",
        "Open_fi_validated",
        # PCAWG consensus SV: paired-end read support and supporting-caller count.
        "pe_support",
        "caller_support",
    }
)
"""Caller-specific support columns a screen carries through as passthrough.

Like :data:`READ_SUPPORT_COLUMNS`, they are blanked on every voided row: a row
with no assessed junction keeps no measured support. Provenance passthroughs
(source table, tissue, caller, splice type, reported strands, SV identity and
coordinates) are kept; they say what was reported, not what supports it."""

JUNCTION_CALL_COLUMNS = (
    "pfam_family",
    "reconstitution_class",
    "class_reason",
    "genome_build",
    "five_prime_transcript",
    "three_prime_transcript",
    "five_prime_transcript_source",
    "three_prime_transcript_source",
    "five_prime_transcript_differs_from_canonical",
    "three_prime_transcript_differs_from_canonical",
    "five_prime_canonical_transcript",
    "three_prime_canonical_transcript",
    "junction_mechanism",
    "translated_frame_status",
    "alternative_convention_frame_status",
    "coordinate_convention",
    "five_prime_break_location",
    "three_prime_break_location",
    "junction_notes",
    "no_product_reason",
    "five_prime_cds_retained",
    "three_prime_cds_start",
    "junction_peptide",
    "junction_cds",
    "five_prime_domain_span",
    "three_prime_domain_span",
    "alignment_parent",
    "alignment_identity",
    "junction_indel_residues",
    "junction_indel_sequence",
    "transcript_notes",
)

JUNCTION_CONTEXT_NT = 50
"""Fused-CDS bases kept on each side of the junction in ``junction_context_nt``."""

SEQUENCE_CONTEXT_COLUMNS = (
    "five_prime_ensembl_transcript",
    "three_prime_ensembl_transcript",
    "junction_context_nt",
)
"""Screen-only columns for downstream artefact checks; not part of the
``reconstitution_*`` event columns, so cohort-scan outputs are unchanged."""

JUNCTION_EVIDENCE_RNA = "rna_splice_junction"
JUNCTION_EVIDENCE_DNA = "dna_breakpoint"

COVERAGE_COLUMNS = (
    "junction_evidence",
    "alternative_convention_class",
    "alternative_convention_class_reason",
    "five_prime_splice_snap_nt",
    "three_prime_splice_snap_nt",
    "alternative_convention_three_prime_position",
    "alternative_convention_five_prime_splice_snap_nt",
    "alternative_convention_three_prime_splice_snap_nt",
    "splice_site_snap",
    "alternative_convention_five_prime_domain_span",
    "alternative_convention_three_prime_domain_span",
    "alternative_convention_alignment_identity",
    "alternative_convention_junction_context_nt",
)
"""Screen-only columns that say how a row was assessed: the evidence type, the
class under the alternative coordinate convention with the domain spans,
identity and junction sequence it was judged on, the alternative convention's
3' coordinate, and any near-splice-site snap under either convention
(``splice_site_snap`` is ``none`` only when no break was moved under either)."""

KEPT_ON_VOID = frozenset(
    {
        "pfam_family",
        "genome_build",
        "five_prime_transcript",
        "three_prime_transcript",
        "five_prime_transcript_source",
        "three_prime_transcript_source",
        "five_prime_transcript_differs_from_canonical",
        "three_prime_transcript_differs_from_canonical",
        "five_prime_canonical_transcript",
        "three_prime_canonical_transcript",
        "transcript_notes",
        "five_prime_ensembl_transcript",
        "three_prime_ensembl_transcript",
        "junction_evidence",
    }
)
"""Columns that say which transcripts and evidence were looked at, not what was found."""


REJECTION_COLUMN = "annotation_problem"
"""Why a row's transcript was rejected as not the reported gene (blank when not).

Set by :func:`void_junction_call` for a rejection; read by :func:`known_family`.
A missing model (no transcript at all) is not a rejection and leaves it blank."""


def known_family(row: Mapping[str, Any]) -> bool:
    """A measured shared-family result: a Pfam label from transcripts that were accepted.

    The one predicate for every aggregate that counts shared-family rows, events,
    mechanisms, breakpoint assignments, snaps or sample/donor burden. A row whose
    transcript was rejected keeps its Pfam label for traceability, but that label
    is the rejected transcript's and is never counted; a row with no model has no
    label. A shared-cluster-exon isoform row is counted: both transcripts were
    accepted and the family is shared, only the product is one gene's isoform.
    """
    return bool(row.get("pfam_family")) and not row.get(REJECTION_COLUMN)


def void_junction_call(
    call: MutableMapping[str, Any], reason: str, *, rejection: bool = True
) -> None:
    """Void a call in place: ``no_transcript_model`` under BOTH conventions.

    With ``rejection`` (the default), the transcripts turned out not to be the
    reported genes and ``reason`` is recorded in :data:`REJECTION_COLUMN`; without
    it, no model exists for a partner (a missing model is not_assessed, never the
    negative ``no_shared_family``).

    Used when the transcripts turn out not to be the reported genes (wrong
    strand, wrong gene ID). Both classes become ``no_transcript_model`` with
    ``reason``, and every other result column of both coordinate conventions
    is blanked: frame, splice snaps, domain spans, alignment
    identity, junction sequence and context. A rejected row cannot leave an
    alternative-convention ``clean_reconstitution`` standing. Only the
    transcript-identity and evidence columns in :data:`KEPT_ON_VOID` survive,
    as they would on a row that never had a model; :data:`READ_SUPPORT_COLUMNS`
    and :data:`SUPPORT_PASSTHROUGH_COLUMNS` already on the row are blanked (the
    screen blanks them for rows it voids).
    """
    for name in (*JUNCTION_CALL_COLUMNS, *SEQUENCE_CONTEXT_COLUMNS, *COVERAGE_COLUMNS):
        if name not in KEPT_ON_VOID:
            call[name] = None
    # A row that already carries read support must not present it as measured
    # evidence for a junction that was never assessed.
    for name in (*READ_SUPPORT_COLUMNS, *SUPPORT_PASSTHROUGH_COLUMNS):
        if name in call:
            call[name] = None
    call["reconstitution_class"] = NO_TRANSCRIPT_MODEL
    call["class_reason"] = call["no_product_reason"] = reason
    call["alternative_convention_class"] = NO_TRANSCRIPT_MODEL
    call["alternative_convention_class_reason"] = f"alternative convention: {reason}"
    call["junction_mechanism"] = MECHANISM_NONE
    if rejection:
        call[REJECTION_COLUMN] = reason


def junction_call_columns(
    call: Mapping[str, Any] | None, row: Mapping[str, Any] | None = None
) -> dict[str, Any]:
    """Flat event-row columns, present (blank) on every row so TSV output keeps
    one column set. ``reconstitution_class`` keeps its name; the rest are
    prefixed ``reconstitution_``.
    """
    columns: dict[str, Any] = {}
    for name in JUNCTION_CALL_COLUMNS:
        key = name if name == "reconstitution_class" else f"reconstitution_{name}"
        columns[key] = call.get(name) if call else None
    support = read_support_columns(row) if row is not None else {}
    for name in READ_SUPPORT_COLUMNS:
        columns[f"reconstitution_{name}"] = support.get(name)
    return columns


def read_support_columns(row: Mapping[str, Any]) -> dict[str, Any]:
    """Read support and precision. Negative or absent counts become blank."""

    def count(column: str) -> int | None:
        value = row.get(column)
        try:
            number = int(value)  # type: ignore[arg-type]
        except (TypeError, ValueError):
            return None
        return number if number >= 0 else None

    precision = str(row.get("Breakpoint_Type") or "").strip().upper()
    return {
        "tumor_split_reads": count("Tumor_Split_Read_Count"),
        "tumor_paired_end_reads": count("Tumor_Paired_End_Read_Count"),
        "tumor_variant_count": count("Tumor_Variant_Count"),
        "normal_variant_count": count("Normal_Variant_Count"),
        # MSK's archive spells the imprecise class both ways.
        "breakpoint_precision": precision.replace("IMPPRECISE", "IMPRECISE") or None,
    }


def _span_text(span) -> str | None:
    if span is None:
        return None
    return f"{span.start_aa}-{span.end_aa} kept {span.retained_start_aa}-{span.retained_end_aa}"


def _flat_row(
    family: str | None,
    classification: str,
    reason: str,
    genome_build: str | None,
    five: ResolvedTranscript,
    three: ResolvedTranscript,
    prediction: JunctionPrediction | None = None,
    alternative_frame: str | None = None,
    call: ReconstitutionCall | None = None,
    alternative_call: ReconstitutionCall | None = None,
    evidence: str = JUNCTION_EVIDENCE_DNA,
    alternative: JunctionPrediction | None = None,
) -> dict[str, Any]:
    notes = list(prediction.notes) if prediction else []
    five_location = prediction.five_prime_location if prediction else None
    three_location = prediction.three_prime_location if prediction else None
    indel = call.junction_indel if call else None
    return {
        "pfam_family": family,
        "reconstitution_class": classification,
        "class_reason": reason,
        "genome_build": genome_build,
        "five_prime_transcript": five.refseq_id or five.transcript_id,
        "three_prime_transcript": three.refseq_id or three.transcript_id,
        "five_prime_transcript_source": five.source,
        "three_prime_transcript_source": three.source,
        "five_prime_transcript_differs_from_canonical": five.differs_from_canonical,
        "three_prime_transcript_differs_from_canonical": three.differs_from_canonical,
        "five_prime_canonical_transcript": five.canonical_transcript_id,
        "three_prime_canonical_transcript": three.canonical_transcript_id,
        "junction_mechanism": prediction.mechanism if prediction else MECHANISM_NONE,
        "translated_frame_status": prediction.frame_status if prediction else None,
        "alternative_convention_frame_status": alternative_frame,
        "coordinate_convention": prediction.coordinate_convention if prediction else None,
        "five_prime_break_location": five_location.describes if five_location else None,
        "three_prime_break_location": three_location.describes if three_location else None,
        "junction_notes": "; ".join(notes) or None,
        "no_product_reason": prediction.no_product_reason if prediction else reason,
        "five_prime_cds_retained": prediction.five_prime_cds_retained if prediction else None,
        "three_prime_cds_start": prediction.three_prime_cds_start if prediction else None,
        "junction_peptide": prediction.junction_peptide if prediction else None,
        "junction_cds": prediction.junction_cds if prediction else None,
        "five_prime_domain_span": _span_text(call.five_prime_domain) if call else None,
        "three_prime_domain_span": _span_text(call.three_prime_domain) if call else None,
        "alignment_parent": call.alignment_parent if call else None,
        "alignment_identity": call.alignment_identity if call else None,
        "junction_indel_residues": indel.length if indel else None,
        "junction_indel_sequence": indel.residues if indel else None,
        "transcript_notes": "; ".join(n for n in (five.note, three.note) if n) or None,
        "five_prime_ensembl_transcript": five.transcript_id,
        "three_prime_ensembl_transcript": three.transcript_id,
        "junction_context_nt": _junction_context(prediction),
        "junction_evidence": evidence,
        "alternative_convention_class": alternative_call.classification
        if alternative_call
        else None,
        "alternative_convention_class_reason": alternative_call.reason
        if alternative_call
        else None,
        "five_prime_splice_snap_nt": prediction.five_prime_splice_snap_nt if prediction else None,
        "three_prime_splice_snap_nt": prediction.three_prime_splice_snap_nt if prediction else None,
        "alternative_convention_three_prime_position": alternative.three_prime_convention_position
        if alternative
        else None,
        "alternative_convention_five_prime_splice_snap_nt": alternative.five_prime_splice_snap_nt
        if alternative
        else None,
        "alternative_convention_three_prime_splice_snap_nt": alternative.three_prime_splice_snap_nt
        if alternative
        else None,
        "splice_site_snap": _snap_text(prediction, alternative),
        "alternative_convention_five_prime_domain_span": _span_text(
            alternative_call.five_prime_domain
        )
        if alternative_call
        else None,
        "alternative_convention_three_prime_domain_span": _span_text(
            alternative_call.three_prime_domain
        )
        if alternative_call
        else None,
        "alternative_convention_alignment_identity": alternative_call.alignment_identity
        if alternative_call
        else None,
        "alternative_convention_junction_context_nt": _junction_context(alternative),
    }


def _kept_pieces(
    prediction: JunctionPrediction, model: TranscriptModel, partner: str
) -> list[tuple[int, int, int]]:
    """``(exon rank, low, high)`` genomic pieces of ``partner``'s coding sequence the product keeps.

    The 5' partner keeps c.1 through ``five_prime_cds_retained``; the 3' partner
    keeps ``three_prime_cds_start`` through its stop codon.
    """
    first: int | None
    last: int | None
    if partner == "five_prime":
        last = prediction.five_prime_cds_retained
        first = 1
    else:
        first = prediction.three_prime_cds_start
        last = len(model.cds_sequence)
    if first is None or last is None or last < first:
        return []
    pieces = []
    for segment in _coding_segments(model):
        lo_cds, hi_cds = max(first, segment.cds_first), min(last, segment.cds_last)
        if lo_cds > hi_cds:
            continue
        # CDS offsets to genomic coordinates, strand-aware.
        if model.strand == 1:
            low = segment.start + (lo_cds - segment.cds_first)
            high = segment.start + (hi_cds - segment.cds_first)
        else:
            high = segment.end - (lo_cds - segment.cds_first)
            low = segment.end - (hi_cds - segment.cds_first)
        pieces.append((segment.rank, low, high))
    return pieces


def _inside(
    pieces: list[tuple[int, int, int]], model: TranscriptModel
) -> list[tuple[int, int]] | None:
    """``(piece rank, model exon rank)`` pairs when ``model``'s coding exons cover every piece.

    Full coverage, not overlap: each kept coding base must lie in a coding exon of
    ``model``, measured on the union of the segments (overlapping or duplicate
    segments never count a base twice). A piece that merely touches ``model``'s
    exon (a one-base overlap) has coding sequence of its own, so the product is
    not ``model``'s isoform.
    """
    segments = _coding_segments(model)
    matched = []
    for rank, low, high in pieces:
        hits = [s for s in segments if s.start <= high and low <= s.end]
        # Union, not sum: overlapping or duplicate segments must not count a base twice.
        covered, reached = 0, low - 1
        for start, end in sorted((max(low, s.start), min(high, s.end)) for s in hits):
            if end > reached:
                covered += end - max(start, reached + 1) + 1
                reached = end
        if covered < high - low + 1:
            return None
        matched += [(rank, hit.rank) for hit in hits]
    return matched


def shared_three_prime_exon(
    prediction: JunctionPrediction,
    five: TranscriptModel,
    three: TranscriptModel,
    five_chromosome: str | None,
    three_chromosome: str | None,
) -> str | None:
    """Why the product is one partner's own isoform, or ``None`` when it is not.

    In a gene cluster (UGT1A, protocadherins) or with a read-through gene,
    partners share exons. Only the coding sequence the product actually keeps
    is examined: the 5' partner's c.1 through the junction and the 3' partner's
    from the junction to the stop codon. The product is a single gene's isoform
    when the partners are on the same chromosome and strand and either every
    kept 3' coding base lies in a coding exon of the 5' transcript (the 5'
    gene's own isoform, e.g. a cluster's shared constant exons) or every kept 5'
    coding base lies in a coding exon of the 3' transcript (the 3' gene's own
    isoform, e.g. a read-through whose first exons are the partner's). Partial
    overlap is not enough: a kept piece with any coding base of its own makes a
    two-gene product. A path
    that leaves the other gene's exons on both sides is a two-gene product and
    is not suppressed. Exon ends can differ in their UTRs, so coding overlap is
    compared, not exon coordinates. When full coverage holds but a chromosome is
    unknown, sharing can be neither confirmed nor ruled out, so the reason says
    not assessed.
    """
    if five.strand != three.strand:
        return None
    if five_chromosome and three_chromosome and five_chromosome != three_chromosome:
        return None
    three_pieces = _kept_pieces(prediction, three, "three_prime")
    five_pieces = _kept_pieces(prediction, five, "five_prime")
    if not three_pieces or not five_pieces:
        return None
    three_in_five = _inside(three_pieces, five)
    five_in_three = _inside(five_pieces, three)
    if three_in_five is not None:
        owner, other, matched = five, three, three_in_five
    elif five_in_three is not None:
        owner, other, matched = three, five, five_in_three
    else:
        return None
    pairs = "; ".join(f"{other.gene} exon {a} ~ {owner.gene} exon {b}" for a, b in matched)
    if not (five_chromosome and three_chromosome):
        return (
            f"the kept {other.gene} coding sequence lies in {owner.gene}'s coding exons "
            f"({pairs}) but a partner's chromosome is unknown, so whether the product is a "
            f"{owner.gene} isoform cannot be checked (shared cluster exon; not assessed)"
        )
    return (
        f"every kept {other.gene} coding piece is also a {owner.gene} {owner.transcript_id} "
        f"coding exon ({pairs}): the product is a {owner.gene} isoform, not a two-gene "
        "junction (shared cluster exon; not assessed)"
    )


def _snap_text(
    prediction: JunctionPrediction | None, alternative: JunctionPrediction | None = None
) -> str | None:
    """``none`` when no break moved under either convention, else what moved under which."""
    if prediction is None:
        return None
    parts = []
    for name, found in (("default", prediction), ("alternative", alternative)):
        if found is None:
            continue
        moved = [
            f"{label} {nt} nt"
            for label, nt in (
                ("5'", found.five_prime_splice_snap_nt),
                ("3'", found.three_prime_splice_snap_nt),
            )
            if nt
        ]
        if moved:
            parts.append(f"{name}: {', '.join(moved)}")
    return "; ".join(parts) if parts else "none"


def _junction_context(prediction: JunctionPrediction | None) -> str | None:
    """Fused CDS, ``JUNCTION_CONTEXT_NT`` bases either side of the junction."""
    if prediction is None or prediction.chimeric_cds is None:
        return None
    kept = prediction.five_prime_cds_retained
    if kept is None:
        return None
    cds = prediction.chimeric_cds
    return cds[max(0, kept - JUNCTION_CONTEXT_NT) : kept + JUNCTION_CONTEXT_NT]


def assess_event(
    *,
    five_prime_gene: str,
    five_prime_breakpoint: int | None,
    three_prime_gene: str,
    three_prime_breakpoint: int | None,
    annotation: str | None,
    genome_build: str | None,
    source: TranscriptModelSource,
    family_filter: Callable[[set[str]], set[str]] | None = None,
    rna_junction: bool = False,
    splice_snap_nt: int = 0,
    shared_exon_guard: bool = False,
    five_prime_chromosome: str | None = None,
    three_prime_chromosome: str | None = None,
) -> list[dict[str, Any]]:
    """One flat row per selected Pfam family shared by the two transcripts.

    Every product is predicted under both coordinate conventions. A family
    that is ``out_of_frame`` under the default convention but in frame under
    the alternative one is not called out of frame: it becomes
    ``frame_convention_dependent``, with the alternative convention's class in
    ``alternative_convention_class``. Every other class stays the default
    convention's call, with the alternative's class reported beside it.

    ``rna_junction`` and ``splice_snap_nt`` are passed to
    :func:`~cfh.mapping.junction_translation.predict_junction` for both
    conventions.

    With ``shared_exon_guard`` (set by the screen for breakpoints assigned by
    gene name in a cluster), :func:`shared_three_prime_exon` is applied to the
    product of each convention, using the partners' chromosomes. When the
    default product is a 5' gene isoform every family is ``no_transcript_model``
    with that reason. When only the alternative product is, the alternative
    convention's class is ``no_transcript_model`` (so it never reports a domain
    call and never makes the row ``frame_convention_dependent``).

    Pfam families come from the transcripts actually used, so a family present
    only on another isoform is not shared here. With no shared family this
    returns one :data:`NO_SHARED_FAMILY` row. CDS sequence is only fetched when
    a family is shared.

    Network failures propagate, so a flaky lookup is retried rather than
    recorded as a biological result.
    """
    evidence = JUNCTION_EVIDENCE_RNA if rna_junction else JUNCTION_EVIDENCE_DNA
    five = source.resolve(
        five_prime_gene, source_annotated_transcripts(annotation, five_prime_gene)
    )
    three = source.resolve(
        three_prime_gene, source_annotated_transcripts(annotation, three_prime_gene)
    )
    shared = five.families & three.families
    if family_filter is not None:
        shared = family_filter(shared)
    if not shared:
        reason = (
            f"{five_prime_gene} ({five.refseq_id or five.transcript_id}) and {three_prime_gene} "
            f"({three.refseq_id or three.transcript_id}) share no selected Pfam family"
        )
        if five.transcript is None or three.transcript is None:
            reason = five.note or three.note or reason
        return [
            _flat_row(None, NO_SHARED_FAMILY, reason, genome_build, five, three, evidence=evidence)
        ]

    five_model: TranscriptModel | None = None
    three_model: TranscriptModel | None = None
    five_problem: str | None = None
    three_problem: str | None = None
    if five_prime_breakpoint is None or three_prime_breakpoint is None:
        missing = five_prime_gene if five_prime_breakpoint is None else three_prime_gene
        reason = f"no breakpoint within the {missing} transcript's locus"
        return [
            _flat_row(
                family, NO_TRANSCRIPT_MODEL, reason, genome_build, five, three, evidence=evidence
            )
            for family in sorted(shared)
        ]
    five_model, five_problem = source.model(five)
    three_model, three_problem = source.model(three)
    problem = five_problem or three_problem
    if problem:
        return [
            _flat_row(
                family, NO_TRANSCRIPT_MODEL, problem, genome_build, five, three, evidence=evidence
            )
            for family in sorted(shared)
        ]
    prediction = predict_junction(
        five_prime_gene,
        five_prime_breakpoint,
        five_model,
        three_prime_gene,
        three_prime_breakpoint,
        three_model,
        genome_build,
        coordinate_convention=CONVENTION_BOTH_BASES_RETAINED,
        rna_junction=rna_junction,
        splice_snap_nt=splice_snap_nt,
    )
    alternative = predict_junction(
        five_prime_gene,
        five_prime_breakpoint,
        five_model,
        three_prime_gene,
        three_prime_breakpoint,
        three_model,
        genome_build,
        coordinate_convention=CONVENTION_THREE_PRIME_BASE_DROPPED,
        rna_junction=rna_junction,
        splice_snap_nt=splice_snap_nt,
    )
    alternative_frame = alternative.frame_status if alternative.has_product else None
    assert five_model is not None and three_model is not None

    def isoform(found: JunctionPrediction) -> str | None:
        if not (shared_exon_guard and found.has_product):
            return None
        assert five_model is not None and three_model is not None
        return shared_three_prime_exon(
            found, five_model, three_model, five_prime_chromosome, three_prime_chromosome
        )

    shared_exon, alternative_shared_exon = isoform(prediction), isoform(alternative)
    if shared_exon:
        return [
            _flat_row(
                family,
                NO_TRANSCRIPT_MODEL,
                shared_exon,
                genome_build,
                five,
                three,
                prediction,
                alternative_frame,
                evidence=evidence,
                alternative=alternative,
            )
            for family in sorted(shared)
        ]
    rows = []
    for family in sorted(shared):
        call = classify_family(prediction, five_model, three_model, family)
        alternative_call = (
            classify_family(alternative, five_model, three_model, family)
            if alternative.has_product
            else None
        )
        if alternative_shared_exon:
            alternative_call = ReconstitutionCall(
                NO_TRANSCRIPT_MODEL, family, f"alternative convention: {alternative_shared_exon}"
            )
        classification, reason = call.classification, call.reason
        if (
            classification == OUT_OF_FRAME
            and alternative_call is not None
            and alternative_call.classification != NO_TRANSCRIPT_MODEL
            and alternative_frame == FRAME_IN
        ):
            classification = FRAME_CONVENTION_DEPENDENT
            reason = (
                f"out of frame under {CONVENTION_BOTH_BASES_RETAINED} but in frame under "
                f"{CONVENTION_THREE_PRIME_BASE_DROPPED}, where the call is "
                f"{alternative_call.classification} ({alternative_call.reason}); "
                "frame not called"
            )
        rows.append(
            _flat_row(
                family,
                classification,
                reason,
                genome_build,
                five,
                three,
                prediction,
                alternative_frame,
                call,
                alternative_call,
                evidence,
                alternative,
            )
        )
    return rows
