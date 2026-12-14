"""MaxEntScan evidence about the splice sites a DNA fusion junction relies on.

Evidence only: nothing here changes a reconstitution class, a tier, a flag or
the 6/20 nt splice-site rule of
:mod:`cfh.mapping.junction_translation`. MaxEntScan was trained on
annotated human splice sites; scoring a site whose bases come from two genes
joined by a rearrangement has no published validation, so every score here is
unvalidated evidence.

For one event (default coordinate convention):

Canonical sites
    The 5' partner's *nearest canonical donor* is the donor of the last exon
    the 5' side starts (the exon holding the break, or the exon before an
    intronic break). Its wild-type 9-mer (3 exon + 6 intron bases) is scored
    from the reference, and so is the *as-joined* 9-mer: the 5' bases up to the
    break, then the 3' partner's bases from its break. A break 6 or more
    intronic bases past the donor leaves it unchanged; a break upstream of the
    9-mer leaves no donor at the junction (``absent``). The 3' partner's
    *nearest canonical acceptor* (the acceptor of the first exon the 3' side
    ends, holding the break or after an intronic break) is treated the same
    way with its 23-mer (20 intron + 3 exon bases).
Cryptic sites
    Every GT donor 9-mer and AG acceptor 23-mer lying wholly inside the joined
    sequence :data:`CRYPTIC_WINDOW_NT` bases either side of the junction is
    scored; annotated exon boundaries of either partner are excluded. For a 3'
    break inside a coding exon the 3' side extends to the end of that exon so
    every acceptor that could keep part of it is seen. The count at or above
    :data:`CRYPTIC_MIN_SCORE` (a reporting cut-off, not a validated threshold)
    and the best donor and acceptor are reported, with their offset from the
    junction (negative: 5' side; 0: the first 3' base) and whether the join
    created them (the site spans the junction).
Cryptic-acceptor rescue
    For each cryptic acceptor at or above :data:`CRYPTIC_MIN_SCORE` whose new
    exon starts on the 3' side, the product of splicing the 5' partner's
    spliced donor to it is checked: in frame with the 3' partner's CDS, no
    stop before it, and which 3' domains it keeps. Inserted 3' intronic
    sequence longer than :data:`RESCUE_MAX_INSERT_NT` is not assessed.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from cfh.mapping.intron_retention import WindowSource, stop_scan
from cfh.mapping.junction_translation import (
    DOMAIN_INTACT,
    DOMAIN_TRUNCATED,
    REGION_CODING_EXON,
    REGION_INTRON,
    TranscriptModel,
    _coding_segments,
    locate_breakpoint,
    transcript_model_problem,
)
from cfh.mapping.maxentscan import score3, score5

CRYPTIC_WINDOW_NT = 100
CRYPTIC_MIN_SCORE = 3.0
RESCUE_MAX_INSERT_NT = 2_000
MAX_EXON_EXTENSION_NT = 5_000

STATUS_ASSESSED = "assessed"
STATUS_NOT_ASSESSED = "not_assessed"


class _Missing(Exception):
    pass


@dataclass(frozen=True)
class SiteScore:
    status: str
    """``assessed``, ``absent`` (the site is not at the junction) or ``not_assessed``."""
    wild_type: str | None = None
    as_joined: str | None = None
    wild_type_score: float | None = None
    as_joined_score: float | None = None
    note: str | None = None


@dataclass(frozen=True)
class SpliceEvidence:
    status: str
    reason: str | None = None
    donor: SiteScore | None = None
    acceptor: SiteScore | None = None
    cryptic_donors_at_or_above: int | None = None
    cryptic_acceptors_at_or_above: int | None = None
    best_cryptic_donor: str | None = None
    best_cryptic_acceptor: str | None = None
    rescue: str | None = None
    """``rescuing_acceptor_found``, ``no_rescuing_acceptor`` or ``not_assessed``."""
    rescue_detail: tuple[str, ...] = field(default=())

    def columns(self) -> dict[str, object]:
        def site(prefix: str, value: SiteScore | None) -> dict[str, object]:
            return {
                f"{prefix}_status": value.status if value else None,
                f"{prefix}_wild_type": value.wild_type if value else None,
                f"{prefix}_as_joined": value.as_joined if value else None,
                f"{prefix}_wild_type_maxent": _round(value.wild_type_score) if value else None,
                f"{prefix}_as_joined_maxent": _round(value.as_joined_score) if value else None,
                f"{prefix}_note": value.note if value else None,
            }

        return {
            "splice_evidence_status": self.status,
            "splice_evidence_reason": self.reason,
            **site("five_prime_donor", self.donor),
            **site("three_prime_acceptor", self.acceptor),
            "cryptic_window_nt": CRYPTIC_WINDOW_NT,
            "cryptic_min_maxent": CRYPTIC_MIN_SCORE,
            "cryptic_donors_at_or_above": self.cryptic_donors_at_or_above,
            "cryptic_acceptors_at_or_above": self.cryptic_acceptors_at_or_above,
            "best_cryptic_donor": self.best_cryptic_donor,
            "best_cryptic_acceptor": self.best_cryptic_acceptor,
            "cryptic_acceptor_rescue": self.rescue or STATUS_NOT_ASSESSED,
            "cryptic_acceptor_rescue_detail": "; ".join(self.rescue_detail) or None,
        }


SPLICE_EVIDENCE_COLUMNS = tuple(SpliceEvidence(STATUS_NOT_ASSESSED).columns())


def _round(value: float | None) -> float | None:
    return None if value is None else round(value, 2)


def _o(model: TranscriptModel, position: int) -> int:
    """Position in transcript order (increasing 5' to 3')."""
    return position * model.strand


def _read(
    windows: WindowSource, chromosome: str, model: TranscriptModel, first: int, length: int
) -> str:
    """``length`` bases from ``first`` in transcript order; raises when unavailable."""
    if length <= 0:
        return ""
    low, high = (first, first + length - 1) if model.strand == 1 else (first - length + 1, first)
    window = windows.oriented(chromosome, low, high, model.strand)
    if window.sequence is None:
        raise _Missing(f"sequence fetch failed: {window.problem}")
    return window.sequence


def _donor_exon(model: TranscriptModel, position: int):
    location = locate_breakpoint(model, position)
    rank = location.upstream_exon_rank if location.region == REGION_INTRON else location.exon_rank
    exons = {e.rank: e for e in model.exons}
    return exons.get(rank) if rank is not None else None


def _acceptor_exon(model: TranscriptModel, position: int):
    location = locate_breakpoint(model, position)
    rank = location.downstream_exon_rank if location.region == REGION_INTRON else location.exon_rank
    exons = {e.rank: e for e in model.exons}
    return exons.get(rank) if rank is not None else None


def _boundaries(model: TranscriptModel) -> tuple[set[int], set[int]]:
    """Transcript-order positions of every annotated donor +1 and acceptor exon start."""
    ordered = model.ordered_exons
    donors, acceptors = set(), set()
    for exon in ordered[:-1]:
        last = exon.end if model.strand == 1 else exon.start
        donors.add(_o(model, last) + 1)
    for exon in ordered[1:]:
        first = exon.start if model.strand == 1 else exon.end
        acceptors.add(_o(model, first))
    return donors, acceptors


def _five_spliced_kept(model: TranscriptModel, position: int) -> int | None:
    """CDS bases the spliced product keeps from the 5' partner (its donor), else ``None``."""
    location = locate_breakpoint(model, position)
    segments = _coding_segments(model)
    if location.region == REGION_INTRON:
        found = [s for s in segments if s.rank == location.upstream_exon_rank]
        return found[0].cds_last if found else None
    if location.region == REGION_CODING_EXON:
        if location.at_exon_edge == "last_base":
            return location.cds_position
        before = [s for s in segments if s.rank < (location.exon_rank or 0)]
        return before[-1].cds_last if before else None
    return None


def splice_evidence(
    five: TranscriptModel,
    five_breakpoint: int,
    five_chromosome: str,
    three: TranscriptModel,
    three_position: int,
    three_chromosome: str,
    windows: WindowSource,
) -> SpliceEvidence:
    """Score the junction's canonical and cryptic sites (see the module notes)."""
    for model in (five, three):
        problem = transcript_model_problem(model)
        if problem:
            return SpliceEvidence(STATUS_NOT_ASSESSED, problem)
    try:
        return _evidence(
            five,
            five_breakpoint,
            five_chromosome,
            three,
            three_position,
            three_chromosome,
            windows,
        )
    except _Missing as missing:
        return SpliceEvidence(STATUS_NOT_ASSESSED, str(missing))


def _evidence(
    five: TranscriptModel,
    five_breakpoint: int,
    five_chromosome: str,
    three: TranscriptModel,
    three_position: int,
    three_chromosome: str,
    windows: WindowSource,
) -> SpliceEvidence:
    flank = CRYPTIC_WINDOW_NT
    three_location = locate_breakpoint(three, three_position)
    three_length = flank
    exonic_segment = None
    if three_location.region == REGION_CODING_EXON:
        exonic_segment = next(
            s for s in _coding_segments(three) if s.rank == three_location.exon_rank
        )
        assert three_location.cds_position is not None
        remaining = exonic_segment.cds_last - three_location.cds_position + 1
        three_length = max(flank, min(remaining + 3, MAX_EXON_EXTENSION_NT))
    # Joined sequence: ``flank`` 5' bases ending at the break, then the 3' side.
    five_side = _read(
        windows, five_chromosome, five, five_breakpoint - (flank - 1) * five.strand, flank
    )
    three_side = _read(windows, three_chromosome, three, three_position, three_length)
    joined = five_side + three_side
    junction = len(five_side)
    ambiguous = _ambiguous_bases(joined)
    if ambiguous:
        raise _Missing(
            f"the joined window has {ambiguous} base(s) outside ACGT: sites overlapping them "
            "cannot be scored, so no site count or rescue call is made"
        )

    donor = _donor_score(windows, five_chromosome, five, five_breakpoint, three_side)
    acceptor = _acceptor_score(windows, three_chromosome, three, three_position, five_side)

    # Annotated boundaries inside the joined window, as joined-sequence offsets.
    five_donors, five_acceptors = _boundaries(five)
    three_donors, three_acceptors = _boundaries(three)
    five_end = _o(five, five_breakpoint)
    three_start = _o(three, three_position)
    annotated_donors = {d - five_end - 1 for d in five_donors} | {
        d - three_start for d in three_donors
    }
    annotated_acceptors = {a - five_end - 1 for a in five_acceptors} | {
        a - three_start for a in three_acceptors
    }

    donors: list[tuple[float, int, bool]] = []
    for i in range(len(joined) - 8):
        if joined[i + 3 : i + 5] != "GT":
            continue
        offset = i + 3 - junction
        if offset in annotated_donors:
            continue
        value = score5(joined[i : i + 9])
        if value is not None:
            donors.append((value, offset, i < junction < i + 9))
    acceptors: list[tuple[float, int, bool]] = []
    for i in range(len(joined) - 22):
        if joined[i + 18 : i + 20] != "AG":
            continue
        offset = i + 20 - junction
        if offset in annotated_acceptors:
            continue
        value = score3(joined[i : i + 23])
        if value is not None:
            acceptors.append((value, offset, i < junction < i + 23))

    def best(found: list[tuple[float, int, bool]]) -> str | None:
        if not found:
            return None
        value, offset, created = max(found)
        return f"{value:.2f} at {offset:+d}{' (created by the join)' if created else ''}"

    rescue, detail = _rescue(
        five,
        five_breakpoint,
        three,
        three_position,
        three_chromosome,
        windows,
        three_side,
        exonic_segment,
        [a for a in acceptors if a[0] >= CRYPTIC_MIN_SCORE and a[1] >= 0],
    )
    return SpliceEvidence(
        STATUS_ASSESSED,
        None,
        donor,
        acceptor,
        sum(value >= CRYPTIC_MIN_SCORE for value, _, _ in donors),
        sum(value >= CRYPTIC_MIN_SCORE for value, _, _ in acceptors),
        best(donors),
        best(acceptors),
        rescue,
        detail,
    )


def _donor_score(
    windows: WindowSource,
    chromosome: str,
    five: TranscriptModel,
    breakpoint: int,
    three_side: str,
) -> SiteScore:
    exon = _donor_exon(five, breakpoint)
    if exon is None:
        return SiteScore("absent", note="the 5' break is outside the transcript")
    if exon.rank == five.ordered_exons[-1].rank:
        return SiteScore("absent", note=f"exon {exon.rank} is the last exon (no donor)")
    last = exon.end if five.strand == 1 else exon.start
    wild = _read(windows, chromosome, five, last - 2 * five.strand, 9)
    kept = _o(five, breakpoint) - (_o(five, last) - 2) + 1
    if kept <= 0:
        return SiteScore(
            "absent",
            wild,
            None,
            score5(wild),
            None,
            f"the break is upstream of the exon {exon.rank} donor, which is not in the junction",
        )
    joined = wild if kept >= 9 else wild[:kept] + three_side[: 9 - kept]
    note = (
        f"exon {exon.rank} donor unchanged"
        if kept >= 9
        else f"exon {exon.rank} donor keeps {kept} of 9 bases"
    )
    return _site(wild, joined, score5(wild), score5(joined), note)


def _acceptor_score(
    windows: WindowSource,
    chromosome: str,
    three: TranscriptModel,
    position: int,
    five_side: str,
) -> SiteScore:
    exon = _acceptor_exon(three, position)
    if exon is None:
        return SiteScore("absent", note="the 3' break is outside the transcript")
    if exon.rank == three.ordered_exons[0].rank:
        return SiteScore("absent", note=f"exon {exon.rank} is the first exon (no acceptor)")
    first = exon.start if three.strand == 1 else exon.end
    wild = _read(windows, chromosome, three, first - 20 * three.strand, 23)
    replaced = _o(three, position) - (_o(three, first) - 20)
    if replaced >= 23:
        return SiteScore(
            "absent",
            wild,
            None,
            score3(wild),
            None,
            f"the break is downstream of the exon {exon.rank} acceptor, "
            "which is not in the junction",
        )
    joined = wild if replaced <= 0 else five_side[-replaced:] + wild[replaced:]
    note = (
        f"exon {exon.rank} acceptor unchanged"
        if replaced <= 0
        else f"exon {exon.rank} acceptor: {replaced} of 23 bases from the 5' partner"
    )
    return _site(wild, joined, score3(wild), score3(joined), note)


def _ambiguous_bases(sequence: str) -> int:
    return sum(base not in "ACGT" for base in sequence.upper())


def _site(
    wild: str, joined: str, wild_score: float | None, joined_score: float | None, note: str
) -> SiteScore:
    """An assessed site only when both sequences are fully known and both were scored."""
    if wild_score is None or joined_score is None or _ambiguous_bases(wild + joined):
        return SiteScore(
            STATUS_NOT_ASSESSED,
            wild,
            joined,
            wild_score,
            joined_score,
            f"{note}; no MaxEntScan score (ambiguous or non-ACGT base, or unscorable site)",
        )
    return SiteScore(STATUS_ASSESSED, wild, joined, wild_score, joined_score, note)


def _past_last_coding(segment, segments) -> bool:
    """Whether ``segment`` is the transcript's last coding segment (past it: 3' UTR)."""
    return bool(segments) and segment.rank == max(s.rank for s in segments)


def _rescue(
    five: TranscriptModel,
    five_breakpoint: int,
    three: TranscriptModel,
    three_position: int,
    three_chromosome: str,
    windows: WindowSource,
    three_side: str,
    exonic_segment,
    candidates: list[tuple[float, int, bool]],
) -> tuple[str, tuple[str, ...]]:
    kept = _five_spliced_kept(five, five_breakpoint)
    if kept is None:
        return STATUS_NOT_ASSESSED, ("the 5' partner has no usable splice donor",)
    if not candidates:
        return "no_rescuing_acceptor", ()
    prefix = five.cds_sequence[:kept]
    location = locate_breakpoint(three, three_position)
    segments = _coding_segments(three)
    details: list[str] = []
    rescued = False
    unassessed = 0
    for value, offset, _ in sorted(candidates, reverse=True):
        if exonic_segment is not None:
            assert location.cds_position is not None
            start = location.cds_position + offset
            if start > exonic_segment.cds_last:
                if _past_last_coding(exonic_segment, segments):
                    details.append(f"{value:.2f} at {offset:+d}: past the 3' CDS end")
                else:
                    details.append(
                        f"{value:.2f} at {offset:+d}: past exon {exonic_segment.rank}'s coding "
                        "bases; the product would need an exon that is not modelled "
                        "(not assessed)"
                    )
                    unassessed += 1
                continue
            inserted = ""
        elif location.region == REGION_INTRON:
            segment = next((s for s in segments if s.rank == location.downstream_exon_rank), None)
            if segment is None:
                downstream = location.downstream_exon_rank or 0
                if segments and downstream > max(s.rank for s in segments):
                    details.append(f"{value:.2f} at {offset:+d}: 3' side is past the CDS")
                else:
                    details.append(
                        f"{value:.2f} at {offset:+d}: 3' side is in a non-coding exon before "
                        "the CDS, which the rescue check does not model (not assessed)"
                    )
                    unassessed += 1
                continue
            exons = {e.rank: e for e in three.exons}
            exon = exons[segment.rank]
            utr = segment.start - exon.start if three.strand == 1 else exon.end - segment.end
            bridge = (location.distance_to_downstream_exon_nt or 0) + utr
            length = bridge - offset
            if length <= 0:
                # The new exon starts inside the downstream coding exon itself.
                start = segment.cds_first - length
                if start > segment.cds_last:
                    if _past_last_coding(segment, segments):
                        details.append(f"{value:.2f} at {offset:+d}: past the 3' CDS end")
                    else:
                        details.append(
                            f"{value:.2f} at {offset:+d}: past exon {segment.rank}'s coding "
                            "bases; the product would need an exon that is not modelled "
                            "(not assessed)"
                        )
                        unassessed += 1
                    continue
                inserted = ""
            elif length > RESCUE_MAX_INSERT_NT:
                details.append(
                    f"{value:.2f} at {offset:+d}: would insert {length} nt (not assessed)"
                )
                unassessed += 1
                continue
            elif offset + length <= len(three_side):
                inserted = three_side[offset : offset + length]
            else:
                try:
                    inserted = _read(
                        windows,
                        three_chromosome,
                        three,
                        three_position + offset * three.strand,
                        length,
                    )
                except _Missing as missing:
                    details.append(f"{value:.2f} at {offset:+d}: {missing} (not assessed)")
                    unassessed += 1
                    continue
            if length > 0:
                start = segment.cds_first
        else:
            details.append(
                f"{value:.2f} at {offset:+d}: 3' break in {location.region} is not modelled "
                "(not assessed)"
            )
            unassessed += 1
            continue
        if _ambiguous_bases(inserted):
            details.append(
                f"{value:.2f} at {offset:+d}: inserted sequence has bases outside ACGT "
                "(not assessed)"
            )
            unassessed += 1
            continue
        phase = (start - 1) % 3
        frame_ok = (len(prefix) + len(inserted)) % 3 == phase
        joined = prefix + inserted + three.cds_sequence[start - 1 :]
        boundary = len(prefix) + len(inserted)
        stop, ambiguous = stop_scan(joined)
        if frame_ok and ambiguous is not None and ambiguous * 3 < boundary:
            # A codon of the kept 5' CDS or the inserted bases could be a stop.
            details.append(
                f"{value:.2f} at {offset:+d}: codon {ambiguous + 1} has a base outside ACGT "
                "and could be a stop before the 3' CDS (not assessed)"
            )
            unassessed += 1
            continue
        stop_free = stop is None or stop * 3 >= boundary
        if not frame_ok or not stop_free:
            problem = "out of frame" if not frame_ok else "stop codon before the 3' CDS"
            details.append(f"{value:.2f} at {offset:+d}: {problem}")
            continue
        first = (start - 1) // 3 + (1 if phase == 0 else 2)
        kept_domains = []
        for domain in three.domains:
            if domain.end_aa < first:
                continue
            state = DOMAIN_INTACT if domain.start_aa >= first else DOMAIN_TRUNCATED
            kept_domains.append(f"{domain.family}:{state}")
        rescued = True
        details.append(
            f"{value:.2f} at {offset:+d}: in frame from {three.gene} c.{start}, "
            f"{len(inserted)} nt inserted; 3' domains {', '.join(kept_domains) or 'none'}"
        )
    if rescued:
        return "rescuing_acceptor_found", tuple(details)
    if unassessed:
        # A negative call needs every candidate assessed.
        return STATUS_NOT_ASSESSED, (
            f"{unassessed} of {len(candidates)} candidate acceptor(s) not assessed",
            *details,
        )
    return "no_rescuing_acceptor", tuple(details)
