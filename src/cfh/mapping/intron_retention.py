"""The retained-intron alternative to a spliced fusion product.

:func:`cfh.mapping.junction_translation.predict_junction` builds a fusion from
parental coding sequence only. For an intronic break it assumes canonical
splicing from the 5' partner's last donor before the break to the 3'
partner's first acceptor after it, so a stop codon that retained intronic
sequence would introduce can never be seen. This module builds the other
product the same DNA can make, without splicing out the junction intron:

    5' coding sequence through the last exon before the break (or through the
    break, for a break inside a coding exon)
    + 5' intronic genomic sequence from that exon's donor (+1) to the break
    + 3' intronic genomic sequence from the break to the next coding base
      (for a 3' break in an intron; it includes the 5' UTR part of the
      downstream exon when that exon is where the CDS starts)
    + 3' coding sequence from there (or from the break, for a coding-exon break)

It is translated from the 5' start codon to the first stop. The spliced
product is never replaced: callers report both, and the spliced one is labelled
:data:`SPLICED_PRODUCT_LABEL`.

Genomic sequence is streamed in :data:`RETENTION_CHUNK_NT` windows from the
donor outwards and translation stops at the first stop codon, so usually a
few hundred bases are fetched, never the whole intron unless it has no stop.
At most :data:`MAX_RETAINED_FETCH_NT` intronic bases are read; a product with
no stop by then is ``not_assessed``. Every fetched intron piece is anchored by
checking the reference bases next to it against the transcript's own CDS (the
3 exon bases before a 5' intron piece, the 3 coding bases after a 3' one); a
mismatch, a failed fetch or a partial window makes the product
``not_assessed``, never a measured stop.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import Protocol

from cfh.mapping.genomic_windows import Window
from cfh.mapping.junction_translation import (
    DOMAIN_INTACT,
    DOMAIN_LOST,
    DOMAIN_TRUNCATED,
    REGION_CODING_EXON,
    REGION_INTRON,
    TranscriptModel,
    _coding_segments,
    locate_breakpoint,
    transcript_model_problem,
)

SPLICED_PRODUCT_LABEL = "predicted, assumes canonical splicing"
DIRECT_JOIN_LABEL = "direct DNA join of two coding exons (no splicing assumed)"

RETENTION_CHUNK_NT = 600
MAX_RETAINED_FETCH_NT = 30_000

STATUS_ASSESSED = "assessed"
STATUS_NOT_ASSESSED = "not_assessed"
STATUS_NOT_APPLICABLE = "not_applicable"

STOP_FIVE_PRIME_CDS = "five_prime_cds"
STOP_FIVE_PRIME_INTRON = "five_prime_intron"
STOP_THREE_PRIME_INTRON = "three_prime_intron"
STOP_THREE_PRIME_CDS = "three_prime_cds"
STOP_NONE = "no_stop_before_three_prime_cds_end"

_STOPS = frozenset({"TAA", "TAG", "TGA"})
_CODE = {
    a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[i]
    for i, (a, b, c) in enumerate((a, b, c) for a in "TCAG" for b in "TCAG" for c in "TCAG")
}


class WindowSource(Protocol):
    def oriented(self, chromosome: str, start: int, end: int, strand: int) -> Window: ...


@dataclass(frozen=True)
class RetainedProduct:
    status: str
    reason: str | None = None
    five_prime_intron_nt: int | None = None
    """Intronic bases the 5' side keeps (donor +1 to the break); 0 for an exonic break."""
    three_prime_intron_nt: int | None = None
    """Bases between the 3' break and the next coding base; 0 for an exonic break."""
    first_stop_region: str | None = None
    stop_offset_nt: int | None = None
    """Offset of the stop codon's first base in the retained product, from c.1."""
    protein_length_aa: int | None = None
    three_prime_frame: str | None = None
    """``in_frame``/``out_of_frame``: whether the 3' CDS is read in its own frame."""
    domains: tuple[str, ...] = field(default=())
    """``family:partner:status`` for each domain of either partner."""
    any_domain_survives: bool | None = None
    """Some domain of either partner is intact or truncated (not lost)."""
    intronic_nt_fetched: int = 0
    intronic_n_bases: int = 0
    protein: str | None = None
    """Translation from the 5' start codon to the first stop (exclusive); ``X`` for N codons."""
    prefix_nt: int | None = None
    """5' coding bases before the retained sequence (c.1 through the last 5' coding base)."""
    before_suffix_nt: int | None = None
    """Bases before the 3' coding suffix (5' coding + 5' intron + 3' bridge)."""
    suffix_cds_start: int | None = None
    """3' CDS coordinate of the suffix's first base."""

    def columns(self, prefix: str = "retained") -> dict[str, object]:
        return {
            f"{prefix}_status": self.status,
            f"{prefix}_reason": self.reason,
            f"{prefix}_five_prime_intron_nt": self.five_prime_intron_nt,
            f"{prefix}_three_prime_intron_nt": self.three_prime_intron_nt,
            f"{prefix}_first_stop_region": self.first_stop_region,
            f"{prefix}_stop_offset_nt": self.stop_offset_nt,
            f"{prefix}_protein_length_aa": self.protein_length_aa,
            f"{prefix}_three_prime_frame": self.three_prime_frame,
            f"{prefix}_domains": ";".join(self.domains) or None,
            f"{prefix}_any_domain_survives": self.any_domain_survives,
            f"{prefix}_intronic_nt_fetched": self.intronic_nt_fetched,
            f"{prefix}_intronic_n_bases": self.intronic_n_bases,
            f"{prefix}_protein": self.protein,
            f"{prefix}_five_prime_cds_nt": self.prefix_nt,
        }


RETAINED_COLUMN_SUFFIXES = tuple(
    key.removeprefix("retained_") for key in RetainedProduct(STATUS_NOT_APPLICABLE).columns()
)


class _FetchFailed(Exception):
    pass


def _orientation_positions(model: TranscriptModel, first: int, length: int) -> tuple[int, int]:
    """Genomic ``(low, high)`` of ``length`` bases starting at ``first`` in transcript order."""
    if model.strand == 1:
        return first, first + length - 1
    return first - length + 1, first


def _stream(
    windows: WindowSource,
    chromosome: str,
    model: TranscriptModel,
    first: int,
    length: int,
    budget: list[int],
) -> Iterator[str]:
    """``length`` bases from ``first`` in ``model``'s orientation, chunk by chunk."""
    done = 0
    while done < length:
        size = min(RETENTION_CHUNK_NT, length - done)
        if budget[0] + size > MAX_RETAINED_FETCH_NT:
            raise _FetchFailed(
                f"no stop codon within the first {MAX_RETAINED_FETCH_NT} retained intronic nt; "
                "the rest was not fetched"
            )
        start = first + done if model.strand == 1 else first - done
        low, high = _orientation_positions(model, start, size)
        window = windows.oriented(chromosome, low, high, model.strand)
        if window.sequence is None:
            raise _FetchFailed(f"sequence fetch failed: {window.problem}")
        budget[0] += size
        done += size
        yield window.sequence


def _anchor(
    windows: WindowSource,
    chromosome: str,
    model: TranscriptModel,
    first: int,
    expected: str,
    what: str,
) -> None:
    """Check that the reference at ``first`` (transcript order) reads ``expected``."""
    low, high = _orientation_positions(model, first, len(expected))
    window = windows.oriented(chromosome, low, high, model.strand)
    if window.sequence is None:
        raise _FetchFailed(f"sequence fetch failed: {window.problem}")
    if window.sequence != expected.upper():
        raise _FetchFailed(
            f"reference {window.sequence} at {chromosome}:{low}-{high} does not match "
            f"{model.transcript_id} CDS {expected.upper()} ({what})"
        )


def _domain_states(
    model: TranscriptModel, partner: str, first_residue: int | None, last_residue: int
) -> list[tuple[str, str]]:
    states = []
    for domain in model.domains:
        if first_residue is None:
            status = DOMAIN_LOST
        else:
            low = max(domain.start_aa, first_residue)
            high = min(domain.end_aa, last_residue)
            if high < low:
                status = DOMAIN_LOST
            elif low == domain.start_aa and high == domain.end_aa:
                status = DOMAIN_INTACT
            else:
                status = DOMAIN_TRUNCATED
        states.append((f"{domain.family}:{partner}", status))
    return states


def retained_intron_product(
    five: TranscriptModel,
    five_breakpoint: int,
    five_chromosome: str,
    three: TranscriptModel,
    three_position: int,
    three_chromosome: str,
    windows: WindowSource,
) -> RetainedProduct:
    """The product with the junction intron retained (see the module notes).

    ``three_position`` is the first 3' base kept after the coordinate
    convention. ``not_applicable`` when neither end is intronic or a partner
    has no coding sequence on its side of the break; ``not_assessed`` when the
    sequence could not be fetched or anchored.
    """
    for model in (five, three):
        problem = transcript_model_problem(model)
        if problem:
            return RetainedProduct(STATUS_NOT_ASSESSED, problem)
    five_location = locate_breakpoint(five, five_breakpoint)
    three_location = locate_breakpoint(three, three_position)
    if REGION_INTRON not in (five_location.region, three_location.region):
        return RetainedProduct(STATUS_NOT_APPLICABLE, "neither break is intronic")

    five_segments = {s.rank: s for s in _coding_segments(five)}
    three_segments = {s.rank: s for s in _coding_segments(three)}
    five_exons = {e.rank: e for e in five.exons}
    three_exons = {e.rank: e for e in three.exons}

    # The 5' side: coding prefix, then the 5' intron piece.
    if five_location.region == REGION_INTRON:
        assert five_location.upstream_exon_rank is not None
        segment = five_segments.get(five_location.upstream_exon_rank)
        if segment is None:
            return RetainedProduct(
                STATUS_NOT_APPLICABLE, f"5' break in {five.gene} is outside its coding region"
            )
        prefix = five.cds_sequence[: segment.cds_last]
        five_intron = five_location.distance_from_upstream_exon_nt or 0
        exon = five_exons[five_location.upstream_exon_rank]
        five_intron_first = exon.end + 1 if five.strand == 1 else exon.start - 1
        five_exon_ends_cds = segment.cds_last < len(five.cds_sequence)
    elif five_location.region == REGION_CODING_EXON:
        assert five_location.cds_position is not None
        prefix = five.cds_sequence[: five_location.cds_position]
        five_intron, five_intron_first, five_exon_ends_cds = 0, 0, True
    else:
        return RetainedProduct(
            STATUS_NOT_APPLICABLE, f"5' break in {five.gene} is not in a coding exon or intron"
        )

    # The 3' side: bridge from the break to the next coding base, then the CDS.
    if three_location.region == REGION_INTRON:
        assert three_location.downstream_exon_rank is not None
        segment = three_segments.get(three_location.downstream_exon_rank)
        if segment is None:
            return RetainedProduct(
                STATUS_NOT_APPLICABLE, f"3' break in {three.gene} is outside its coding region"
            )
        exon = three_exons[three_location.downstream_exon_rank]
        utr_part = segment.start - exon.start if three.strand == 1 else exon.end - segment.end
        bridge = (three_location.distance_to_downstream_exon_nt or 0) + utr_part
        suffix_start = segment.cds_first
    elif three_location.region == REGION_CODING_EXON:
        assert three_location.cds_position is not None
        bridge, suffix_start = 0, three_location.cds_position
    else:
        return RetainedProduct(
            STATUS_NOT_APPLICABLE, f"3' break in {three.gene} is not in a coding exon or intron"
        )
    suffix = three.cds_sequence[suffix_start - 1 :]

    before_suffix = len(prefix) + five_intron + bridge
    frame = "in_frame" if before_suffix % 3 == (suffix_start - 1) % 3 else "out_of_frame"
    bounds = {
        STOP_FIVE_PRIME_CDS: len(prefix),
        STOP_FIVE_PRIME_INTRON: len(prefix) + five_intron,
        STOP_THREE_PRIME_INTRON: before_suffix,
        STOP_THREE_PRIME_CDS: before_suffix + len(suffix),
    }
    budget = [0]
    n_bases = 0

    def pieces() -> Iterator[str]:
        nonlocal n_bases
        yield prefix
        if five_intron:
            if five_exon_ends_cds:
                _anchor(
                    windows,
                    five_chromosome,
                    five,
                    five_intron_first - 3 * five.strand,
                    prefix[-3:],
                    f"last 3 bases before the {five.gene} donor",
                )
            for chunk in _stream(
                windows, five_chromosome, five, five_intron_first, five_intron, budget
            ):
                n_bases += chunk.count("N")
                yield chunk
        if bridge:
            for chunk in _stream(windows, three_chromosome, three, three_position, bridge, budget):
                n_bases += chunk.count("N")
                yield chunk
            anchor_first = three_position + bridge * three.strand
            _anchor(
                windows,
                three_chromosome,
                three,
                anchor_first,
                suffix[:3],
                f"first 3 coding bases after the {three.gene} break",
            )
        yield suffix

    stop_offset: int | None = None
    pending, consumed = "", 0
    residues: list[str] = []
    try:
        for chunk in pieces():
            buffer = pending + chunk
            whole = len(buffer) - len(buffer) % 3
            for i in range(0, whole, 3):
                codon = buffer[i : i + 3].upper()
                if codon in _STOPS:
                    stop_offset = consumed + i
                    break
                if could_be_stop(codon):
                    raise _Ambiguous(
                        f"ambiguous codon {codon} at product offset {consumed + i} could be a "
                        "stop: the first stop cannot be placed"
                    )
                residues.append(_CODE.get(codon, "X"))
            if stop_offset is not None:
                break
            pending, consumed = buffer[whole:], consumed + whole
    except (_FetchFailed, _Ambiguous) as failure:
        return RetainedProduct(
            STATUS_NOT_ASSESSED,
            str(failure),
            five_prime_intron_nt=five_intron,
            three_prime_intron_nt=bridge,
            three_prime_frame=frame,
            intronic_nt_fetched=budget[0],
        )

    if stop_offset is None:
        region, length = STOP_NONE, bounds[STOP_THREE_PRIME_CDS] // 3
    else:
        region = next(name for name, end in bounds.items() if stop_offset < end)
        length = stop_offset // 3
    # Residues each partner contributes, before the stop.
    five_last = min(len(prefix) // 3, length)
    states = _domain_states(five, "five_prime", 1, five_last)
    three_first: int | None = None
    three_last = 0
    if frame == "in_frame" and length * 3 > before_suffix:
        phase = (suffix_start - 1) % 3
        three_first = (suffix_start - 1) // 3 + (1 if phase == 0 else 2)
        three_last = (suffix_start - 1) // 3 + (length * 3 - before_suffix + phase) // 3
    states += _domain_states(three, "three_prime", three_first, three_last)
    domains = tuple(f"{name}:{status}" for name, status in states)
    return RetainedProduct(
        STATUS_ASSESSED,
        None,
        five_prime_intron_nt=five_intron,
        three_prime_intron_nt=bridge,
        first_stop_region=region,
        stop_offset_nt=stop_offset,
        protein_length_aa=length,
        three_prime_frame=frame,
        domains=domains,
        any_domain_survives=any(status != DOMAIN_LOST for _, status in states),
        intronic_nt_fetched=budget[0],
        intronic_n_bases=n_bases,
        protein="".join(residues[:length]),
        prefix_nt=len(prefix),
        before_suffix_nt=before_suffix,
        suffix_cds_start=suffix_start,
    )


class _Ambiguous(Exception):
    pass


def could_be_stop(codon: str) -> bool:
    """Whether an incompletely known codon (bases outside ACGT) could be a stop codon.

    A fully known codon returns ``False`` here (it is or is not a stop already).
    """
    codon = codon.upper()
    if len(codon) != 3 or all(base in "ACGT" for base in codon):
        return False
    options = ["ACGT" if base not in "ACGT" else base for base in codon]
    return any(a + b + c in _STOPS for a in options[0] for b in options[1] for c in options[2])


def stop_scan(cds: str) -> tuple[int | None, int | None]:
    """``(first stop codon index, None)``, ``(None, first ambiguous codon index)`` or
    ``(None, None)``.

    Codons are scanned in frame from the first base. A codon with a base outside
    ACGT that could be a stop (:func:`could_be_stop`) ends the scan as ambiguous:
    the first stop cannot then be placed, and nothing read after it is known to be
    stop-free.
    """
    for index in range(0, len(cds) - 2, 3):
        codon = cds[index : index + 3].upper()
        if codon in _STOPS:
            return index // 3, None
        if could_be_stop(codon):
            return None, index // 3
    return None, None


def translate_through_stop(cds: str) -> str:
    """Translation to the first stop (exclusive); unknown codons are ``X``."""
    protein = []
    for i in range(0, len(cds) - 2, 3):
        residue = _CODE.get(cds[i : i + 3].upper(), "X")
        if residue == "*":
            break
        protein.append(residue)
    return "".join(protein)
