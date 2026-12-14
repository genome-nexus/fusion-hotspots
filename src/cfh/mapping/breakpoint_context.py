"""Where each gene end of an event falls on its transcript, for every event.

The junction screen only locates breakpoints for partners that share a Pfam
family. This module locates any end that has a transcript model, independent
of domains, and says why when it cannot.

Regions (``region``):

``coding_exon``, ``five_prime_utr``, ``three_prime_utr``
    Inside an exon of the chosen transcript; the exon number is its rank.
``intron``
    Between two exons; ``intron_number`` is the upstream exon's position in
    transcript order (intron 1 follows exon 1), and ``intron_context`` says
    whether the intron is inside the coding region or in a UTR.
``intergenic``
    Outside the chosen transcript's first-to-last exon span. The gene was
    assigned to the end by the source (GENCODE locus or the caller's gene
    label), so this means "outside this transcript", not necessarily outside
    every annotated gene.
``no_transcript_model``
    The gene has no usable protein-coding transcript model; ``location_reason``
    says why. Never a guessed region.
``not_assessed``
    The end could not be located for another reason (no breakpoint, a rejected
    transcript, a malformed coordinate); ``location_reason`` says which.

Distances (``distance_to_donor_nt``, ``distance_to_acceptor_nt``), in
transcript orientation:

- In an intron: bases past the upstream exon's last base (``1`` is the +1 of
  its donor), and bases before the downstream exon's first base (``1`` is the
  -1 of its acceptor).
- In an exon: bases from the exon's first base (its acceptor; ``0`` at the
  first base) and to its last base (its donor; ``0`` at the last base). The
  first exon has no acceptor and the last exon no donor, so those are blank.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass

from cfh.mapping.genome_nexus_source import CanonicalTranscript, cds_bounds_from_utrs
from cfh.mapping.junction_translation import (
    REGION_CODING_EXON,
    REGION_FIVE_PRIME_UTR,
    REGION_INTRON,
    REGION_OUTSIDE,
    REGION_THREE_PRIME_UTR,
    TranscriptExon,
    TranscriptModel,
    locate_breakpoint,
)

REGION_INTERGENIC = "intergenic"
REGION_NO_TRANSCRIPT_MODEL = "no_transcript_model"
REGION_NOT_ASSESSED = "not_assessed"
LOCATION_REGIONS = (
    REGION_CODING_EXON,
    REGION_FIVE_PRIME_UTR,
    REGION_THREE_PRIME_UTR,
    REGION_INTRON,
    REGION_INTERGENIC,
    REGION_NO_TRANSCRIPT_MODEL,
    REGION_NOT_ASSESSED,
)
STATUS_ASSESSED = "assessed"
STATUS_NOT_ASSESSED = "not_assessed"

_ENSEMBL_TRANSCRIPT = re.compile(r"^ENST\d{11}$")
_ENSEMBL_GENE = re.compile(r"^ENSG\d{11}(?:\.\d+)?$")


def parse_strand(value: object) -> int | None:
    """``1`` for exactly ``"+"``, ``-1`` for exactly ``"-"``; anything else is ``None``.

    Only the ASCII characters are accepted: no whitespace, no Unicode minus or
    dash, no ``"1"``/``"-1"`` spellings, so a malformed value is never read as
    a strand.
    """
    if value == "+":
        return 1
    if value == "-":
        return -1
    return None


def valid_transcript_id(value: object) -> str | None:
    """An unversioned Ensembl transcript ID (``ENST`` + 11 digits), else ``None``."""
    return value if isinstance(value, str) and _ENSEMBL_TRANSCRIPT.match(value) else None


def valid_gene_id(value: object) -> str | None:
    """An Ensembl gene ID, optionally versioned, without the version; else ``None``."""
    if isinstance(value, str) and _ENSEMBL_GENE.match(value):
        return value.split(".")[0]
    return None


def structure_model(
    gene: str, transcript: CanonicalTranscript | None, genome_build: str
) -> tuple[TranscriptModel | None, str | None]:
    """An exon/CDS-bounds model of ``transcript`` (no sequence), or why there is none.

    The exons must all be on one strand, ``1`` or ``-1``, have distinct ranks,
    positive lengths and not overlap, and the transcript must be protein coding.
    """
    if transcript is None:
        return None, f"no transcript for {gene}"
    if valid_transcript_id(transcript.transcript_id) is None:
        return None, f"{gene}: malformed transcript ID {transcript.transcript_id!r}"
    if not transcript.exons:
        return None, f"{transcript.transcript_id} has no exon coordinates"
    if not transcript.protein_length:
        return None, f"{transcript.transcript_id} is not protein coding"
    strands = {exon.strand for exon in transcript.exons}
    if len(strands) != 1 or next(iter(strands)) not in (1, -1):
        return None, f"{transcript.transcript_id} exon strands {sorted(map(str, strands))} invalid"
    ranks = [exon.rank for exon in transcript.exons]
    if len(set(ranks)) != len(ranks):
        return None, f"{transcript.transcript_id} has duplicate exon ranks"
    exons = sorted(transcript.exons, key=lambda exon: exon.start)
    for exon in exons:
        if exon.end < exon.start:
            return None, f"{transcript.transcript_id} exon {exon.rank} has negative length"
    for left, right in zip(exons, exons[1:]):
        if right.start <= left.end:
            return None, f"{transcript.transcript_id} exons {left.rank} and {right.rank} overlap"
    strand = next(iter(strands))
    by_rank = sorted(transcript.exons, key=lambda exon: exon.rank)
    expected = exons if strand == 1 else list(reversed(exons))
    if [e.rank for e in by_rank] != [e.rank for e in expected]:
        return None, f"{transcript.transcript_id} exon ranks are not in transcript order"
    cds_min, cds_max = cds_bounds_from_utrs(transcript.utrs)
    return (
        TranscriptModel(
            gene=gene,
            transcript_id=transcript.transcript_id,
            genome_build=genome_build,
            strand=strand,
            exons=tuple(TranscriptExon(e.rank, e.start, e.end) for e in transcript.exons),
            cds_start=cds_min if cds_min is not None else exons[0].start,
            cds_end=cds_max if cds_max is not None else exons[-1].end,
            cds_sequence="",
        ),
        None,
    )


@dataclass(frozen=True)
class EndLocation:
    region: str
    location_status: str
    location_reason: str | None = None
    location_transcript: str | None = None
    exon_number: int | None = None
    intron_number: int | None = None
    intron_context: str | None = None
    """``coding``, ``five_prime_utr`` or ``three_prime_utr`` for an intronic end."""
    distance_to_donor_nt: int | None = None
    distance_to_acceptor_nt: int | None = None
    nearest_splice_boundary: str | None = None
    """``donor`` or ``acceptor``: whichever is closer (``donor`` on a tie)."""
    nearest_splice_boundary_nt: int | None = None
    cds_position: int | None = None

    def columns(self, prefix: str) -> dict[str, object]:
        return {f"{prefix}_{key}": value for key, value in asdict(self).items()}


LOCATION_FIELDS = tuple(EndLocation.__dataclass_fields__)


def not_located(region: str, reason: str, transcript: str | None = None) -> EndLocation:
    """An end with no location: ``region`` is ``no_transcript_model`` or ``not_assessed``."""
    if region not in (REGION_NO_TRANSCRIPT_MODEL, REGION_NOT_ASSESSED):
        raise ValueError(f"{region!r} is a located region")
    return EndLocation(region, STATUS_NOT_ASSESSED, reason, transcript)


def _nearest(donor: int | None, acceptor: int | None) -> tuple[str | None, int | None]:
    if donor is None and acceptor is None:
        return None, None
    if acceptor is None or (donor is not None and donor <= acceptor):
        return "donor", donor
    return "acceptor", acceptor


def locate_end(model: TranscriptModel, position: object) -> EndLocation:
    """Locate one genomic ``position`` on ``model`` (strand-aware)."""
    if isinstance(position, bool) or not isinstance(position, int) or position < 1:
        return not_located(
            REGION_NOT_ASSESSED, f"invalid breakpoint {position!r}", model.transcript_id
        )
    found = locate_breakpoint(model, position)
    ordered = model.ordered_exons
    index = {exon.rank: number for number, exon in enumerate(ordered, 1)}
    if found.region == REGION_OUTSIDE:
        return EndLocation(
            REGION_INTERGENIC,
            STATUS_ASSESSED,
            f"outside {model.transcript_id} ({found.describes})",
            model.transcript_id,
        )
    if found.region == REGION_INTRON:
        assert found.upstream_exon_rank is not None
        donor = found.distance_from_upstream_exon_nt
        acceptor = found.distance_to_downstream_exon_nt
        upstream_of_cds = (position < model.cds_start) == (model.strand == 1)
        downstream_of_cds = (position > model.cds_end) == (model.strand == 1)
        if model.cds_start <= position <= model.cds_end:
            context = "coding"
        elif upstream_of_cds:
            context = "five_prime_utr"
        else:
            assert downstream_of_cds
            context = "three_prime_utr"
        boundary, distance = _nearest(donor, acceptor)
        return EndLocation(
            REGION_INTRON,
            STATUS_ASSESSED,
            None,
            model.transcript_id,
            intron_number=index[found.upstream_exon_rank],
            intron_context=context,
            distance_to_donor_nt=donor,
            distance_to_acceptor_nt=acceptor,
            nearest_splice_boundary=boundary,
            nearest_splice_boundary_nt=distance,
        )
    assert found.exon_rank is not None
    number = index[found.exon_rank]
    exon = ordered[number - 1]
    first, last = (exon.start, exon.end) if model.strand == 1 else (exon.end, exon.start)
    from_first = abs(position - first)
    to_last = abs(last - position)
    acceptor = from_first if number > 1 else None
    donor = to_last if number < len(ordered) else None
    boundary, distance = _nearest(donor, acceptor)
    return EndLocation(
        found.region,
        STATUS_ASSESSED,
        None,
        model.transcript_id,
        exon_number=number,
        distance_to_donor_nt=donor,
        distance_to_acceptor_nt=acceptor,
        nearest_splice_boundary=boundary,
        nearest_splice_boundary_nt=distance,
        cds_position=found.cds_position,
    )
