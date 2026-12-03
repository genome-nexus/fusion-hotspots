"""Does a coding-exon boundary fall strictly inside a Pfam domain?

A domain whose coding bases span an exon-exon boundary can be cut by
splicing: an RNA junction at that boundary splits it. A domain coded inside a
single exon can only be split by a DNA break inside that exon. This module
projects each Pfam domain of a transcript onto its CDS and lists the coding
exon boundaries inside it.

A domain of residues ``s..e`` covers CDS bases ``3(s-1)+1 .. 3e``. A boundary
after CDS base ``b`` (the last coding base of one exon, the next exon starting
at ``b+1``) is strictly inside the domain when both ``b`` and ``b+1`` are
domain bases: ``3(s-1)+1 <= b < 3e``.

The projection is only trusted when the transcript's coding exons add up to
``3 * protein_length + 3`` bases (CDS with the stop codon); otherwise the
domain is ``not_assessed``.
"""

from __future__ import annotations

from dataclasses import dataclass

from cfh.mapping.breakpoint_context import structure_model
from cfh.mapping.genome_nexus_source import CanonicalTranscript
from cfh.mapping.junction_translation import _coding_segments

STATUS_ASSESSED = "assessed"
STATUS_NOT_ASSESSED = "not_assessed"


@dataclass(frozen=True)
class DomainBoundaries:
    gene: str
    transcript_id: str | None
    family: str
    start_aa: int | None
    end_aa: int | None
    status: str
    reason: str | None
    internal_boundaries: tuple[int, ...] = ()
    """CDS base ``b`` of every coding-exon boundary inside the domain."""

    @property
    def has_internal_intron(self) -> bool | None:
        if self.status != STATUS_ASSESSED:
            return None
        return bool(self.internal_boundaries)


CENSUS_EVERY_GENE = "every_gene_has_one_all_assessed"
CENSUS_MIXED = "mixed_all_assessed"
CENSUS_NO_GENE = "no_gene_has_one_all_assessed"
CENSUS_PARTIAL = "partially_assessed"
CENSUS_NONE_ASSESSED = "no_gene_assessed"
CENSUS_CATEGORIES = (
    CENSUS_EVERY_GENE,
    CENSUS_MIXED,
    CENSUS_NO_GENE,
    CENSUS_PARTIAL,
    CENSUS_NONE_ASSESSED,
)


def census_category(with_intron: int, without: int, not_assessed: int) -> str:
    """A family's census category from its gene counts.

    "Every gene" and "no gene" are claims about all of the family's genes, so they
    are made only when every gene was assessed; a family with an unassessed gene is
    :data:`CENSUS_PARTIAL` whatever its assessed genes show (an absence is never
    inferred from an incomplete family).
    """
    if min(with_intron, without, not_assessed) < 0:
        raise ValueError("gene counts must not be negative")
    if not_assessed:
        return CENSUS_PARTIAL if with_intron or without else CENSUS_NONE_ASSESSED
    if with_intron and without:
        return CENSUS_MIXED
    if with_intron:
        return CENSUS_EVERY_GENE
    if without:
        return CENSUS_NO_GENE
    return CENSUS_NONE_ASSESSED


def domain_boundaries(
    gene: str, transcript: CanonicalTranscript | None, genome_build: str
) -> list[DomainBoundaries]:
    """One record per Pfam domain of ``transcript`` (or one ``not_assessed`` record)."""
    model, problem = structure_model(gene, transcript, genome_build)
    if model is None or transcript is None:
        return [
            DomainBoundaries(
                gene,
                transcript.transcript_id if transcript else None,
                "",
                None,
                None,
                STATUS_NOT_ASSESSED,
                problem,
            )
        ]
    segments = _coding_segments(model)
    coding = segments[-1].cds_last if segments else 0
    expected = 3 * (transcript.protein_length or 0) + 3
    trusted = coding == expected
    boundaries = [segment.cds_last for segment in segments[:-1]]
    records = []
    for domain in transcript.pfam_domains:
        if not trusted:
            records.append(
                DomainBoundaries(
                    gene,
                    model.transcript_id,
                    domain.pfam_id,
                    domain.start_aa,
                    domain.end_aa,
                    STATUS_NOT_ASSESSED,
                    f"coding exons give {coding} nt, protein length implies {expected} nt",
                )
            )
            continue
        if not 1 <= domain.start_aa <= domain.end_aa <= (transcript.protein_length or 0):
            records.append(
                DomainBoundaries(
                    gene,
                    model.transcript_id,
                    domain.pfam_id,
                    domain.start_aa,
                    domain.end_aa,
                    STATUS_NOT_ASSESSED,
                    f"domain {domain.start_aa}-{domain.end_aa} is outside the protein",
                )
            )
            continue
        low, high = 3 * (domain.start_aa - 1) + 1, 3 * domain.end_aa
        records.append(
            DomainBoundaries(
                gene,
                model.transcript_id,
                domain.pfam_id,
                domain.start_aa,
                domain.end_aa,
                STATUS_ASSESSED,
                None,
                tuple(b for b in boundaries if low <= b < high),
            )
        )
    return records
