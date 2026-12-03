"""Nonsense-mediated decay (NMD) prediction for a predicted fusion transcript.

Rule (the "50-55 nt rule"; Nagy & Maquat, Trends Biochem Sci 1998;
Lewis, Green & Brenner, PNAS 2003): a termination codon that lies more than
50-55 nt upstream of the last exon-exon junction of the mRNA marks it for NMD,
because an exon junction complex remains downstream of the terminating
ribosome. Here the call uses :data:`NMD_THRESHOLD_NT` = 50 nt, and
:data:`NMD_SENSITIVITY_NT` = 55 nt is reported alongside as a sensitivity check.

Distance. ``stop_to_last_junction_nt`` is the number of bases from the last
base of the stop codon to the last base before the last exon-exon junction
(both counted along the predicted mRNA from c.1 of the 5' partner). A stop in
or past the last exon gives a distance <= 0. NMD is predicted when the distance
is greater than the threshold.

Only what the transcript models place is used: every exon end is converted to
a CDS coordinate of its own transcript (UTR exons included, so junctions in
the 3' UTR count). A product whose stop or whose last junction cannot be
placed (no stop within the modelled sequence, an exon structure that does not
reproduce the CDS, a 5' side that does not end where the product says) is
``not_assessed`` -- never "escapes NMD". A predicted-NMD product stays in the
output with the label :data:`NMD_LABEL`, and it is never counted as evidence
of a surviving domain.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from cfh.mapping.intron_retention import stop_scan
from cfh.mapping.junction_translation import (
    MECHANISM_MID_EXON,
    MECHANISM_SPLICE,
    JunctionPrediction,
    TranscriptModel,
    transcript_model_problem,
)

NMD_THRESHOLD_NT = 50
NMD_SENSITIVITY_NT = 55
NMD_RULE = (
    "stop codon more than 50 nt upstream of the last exon-exon junction "
    "(50-55 nt rule: Nagy & Maquat 1998, Trends Biochem Sci 23:198; "
    "Lewis, Green & Brenner 2003, PNAS 100:189)"
)
NMD_LABEL = "likely_not_translated"
NOT_NMD_LABEL = "not_excluded_by_nmd_rule"

STATUS_ASSESSED = "assessed"
STATUS_NOT_ASSESSED = "not_assessed"
YES = "yes"
NO = "no"


@dataclass(frozen=True)
class NmdCall:
    status: str
    reason: str | None = None
    nmd_predicted: str | None = None
    """``yes`` / ``no`` at :data:`NMD_THRESHOLD_NT`; ``None`` when not assessed."""
    label: str | None = None
    stop_to_last_junction_nt: int | None = None
    nmd_predicted_at_55_nt: str | None = None
    stop_end_offset_nt: int | None = None
    """0-based offset of the stop codon's last base from c.1."""
    last_junction_offset_nt: int | None = None
    """0-based offset of the last base before the last exon-exon junction (None: none)."""

    def columns(self, prefix: str) -> dict[str, object]:
        return {
            f"{prefix}_nmd_status": self.status,
            f"{prefix}_nmd_reason": self.reason,
            f"{prefix}_nmd_predicted": self.nmd_predicted,
            f"{prefix}_nmd_label": self.label,
            f"{prefix}_stop_to_last_junction_nt": self.stop_to_last_junction_nt,
            f"{prefix}_nmd_predicted_at_55_nt": self.nmd_predicted_at_55_nt,
        }


def not_assessed(reason: str) -> NmdCall:
    return NmdCall(STATUS_NOT_ASSESSED, reason)


def exon_cds_bounds(model: TranscriptModel) -> tuple[list[tuple[int, int]] | None, str | None]:
    """``(c_first, c_last)`` of every exon in transcript order, in CDS coordinates.

    c.1 is the first CDS base; 5' UTR bases are <= 0 and 3' UTR bases are past
    the CDS length. The exon structure must reproduce the CDS sequence length.
    """
    problem = transcript_model_problem(model)
    if problem:
        return None, problem
    first_cds = model.cds_start if model.strand == 1 else model.cds_end
    cursor = 0
    c1_offset: int | None = None
    lengths = []
    for exon in model.ordered_exons:
        if exon.end < exon.start:
            return None, f"{model.transcript_id} exon {exon.rank} has negative length"
        if exon.start <= first_cds <= exon.end:
            within = first_cds - exon.start if model.strand == 1 else exon.end - first_cds
            c1_offset = cursor + within
        length = exon.end - exon.start + 1
        lengths.append(length)
        cursor += length
    if c1_offset is None:
        return None, f"{model.transcript_id}: the CDS start is not inside an exon"
    bounds = []
    cursor = 0
    for length in lengths:
        first = cursor - c1_offset + 1
        bounds.append((first, first + length - 1))
        cursor += length
    return bounds, None


def nmd_call(stop_end_offset: int, junction_offsets: Sequence[int]) -> NmdCall:
    """Apply the rule to a placed stop and the product's junction offsets."""
    last = max(junction_offsets) if junction_offsets else None
    distance = (last - stop_end_offset) if last is not None else None
    if distance is None or distance <= 0:
        reason = (
            "the product has no exon-exon junction"
            if last is None
            else "the stop codon is at or past the last exon-exon junction"
        )
        return NmdCall(
            STATUS_ASSESSED,
            reason,
            NO,
            NOT_NMD_LABEL,
            distance,
            NO,
            stop_end_offset,
            last,
        )
    predicted = distance > NMD_THRESHOLD_NT
    return NmdCall(
        STATUS_ASSESSED,
        None,
        YES if predicted else NO,
        NMD_LABEL if predicted else NOT_NMD_LABEL,
        distance,
        YES if distance > NMD_SENSITIVITY_NT else NO,
        stop_end_offset,
        last,
    )


def spliced_nmd(
    prediction: JunctionPrediction, five: TranscriptModel, three: TranscriptModel
) -> NmdCall:
    """NMD call for the screen's spliced (or direct-join) product."""
    if not prediction.has_product or prediction.chimeric_cds is None:
        return not_assessed("no predicted product")
    five_kept = prediction.five_prime_cds_retained
    three_first = prediction.three_prime_cds_start
    if five_kept is None or three_first is None:
        return not_assessed("the product's junction coordinates are missing")
    if prediction.mechanism not in (MECHANISM_SPLICE, MECHANISM_MID_EXON):
        return not_assessed(f"mechanism {prediction.mechanism} has no modelled transcript")
    five_bounds, problem = exon_cds_bounds(five)
    three_bounds, three_problem = exon_cds_bounds(three)
    if five_bounds is None or three_bounds is None:
        return not_assessed(problem or three_problem or "no exon structure")
    splice = prediction.mechanism == MECHANISM_SPLICE
    if splice and not any(last == five_kept for _, last in five_bounds):
        return not_assessed("the spliced 5' side does not end at an exon boundary")
    if splice and not any(first == three_first for first, _ in three_bounds):
        return not_assessed("the spliced 3' side does not start at an exon boundary")
    junctions = [
        last - 1
        for first, last in five_bounds
        if last >= 1 and (last < five_kept or (splice and last == five_kept))
    ]
    junctions += [
        five_kept + last - three_first
        for index, (first, last) in enumerate(three_bounds)
        if index < len(three_bounds) - 1 and last >= three_first
    ]
    stop, ambiguous = stop_scan(prediction.chimeric_cds)
    if ambiguous is not None:
        return not_assessed(
            f"codon {ambiguous + 1} of the fused coding sequence has a base outside ACGT and "
            "could be a stop: the first stop cannot be placed"
        )
    if stop is None:
        return not_assessed(
            "no stop codon within the fused coding sequence; the 3' UTR sequence it would "
            "read into is not modelled"
        )
    return nmd_call(3 * stop + 2, junctions)


def retained_nmd(
    five: TranscriptModel,
    three: TranscriptModel,
    *,
    prefix_nt: int,
    before_suffix_nt: int,
    suffix_cds_start: int,
    stop_offset: int | None,
) -> NmdCall:
    """NMD call for a retained-intron product.

    The junction intron is kept, so the 5' exon before the break, the retained
    intron and the 3' exon after the break form one exon: the junctions left
    are the 5' partner's upstream of that exon and the 3' partner's downstream.
    """
    if stop_offset is None:
        return not_assessed("no stop codon within the modelled retained product")
    five_bounds, problem = exon_cds_bounds(five)
    three_bounds, three_problem = exon_cds_bounds(three)
    if five_bounds is None or three_bounds is None:
        return not_assessed(problem or three_problem or "no exon structure")
    junctions = [last - 1 for _, last in five_bounds if 1 <= last < prefix_nt]
    junctions += [
        before_suffix_nt + last - suffix_cds_start
        for index, (_, last) in enumerate(three_bounds)
        if index < len(three_bounds) - 1 and last >= suffix_cds_start
    ]
    return nmd_call(stop_offset + 2, junctions)
