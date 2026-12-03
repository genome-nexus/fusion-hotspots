"""Standard fusion QC flags for DNA events: orientation, read-through, partner SVs.

Flags only. Nothing here changes a reconstitution class, a tier or an
existing flag. Each flag is ``pass``, ``flagged`` or ``not_assessed`` with a
reason; missing or malformed input (a strand that is not exactly ``+`` or
``-``, an unknown connection type, a gene not uniquely in the annotation) is
``not_assessed``, never ``pass``.

Orientation (``orientation_flag``)
    A DNA junction keeps one side of each breakend. With ``+`` meaning the
    lower-coordinate side is kept and ``-`` the higher one (PCAWG BEDPE
    convention), a gene contributes its 5' part when its strand equals the
    kept side's sign and its 3' part otherwise. Only one 5' and one 3' part
    make a sense-sense transcript; two 5' parts (``five_to_five``) or two 3'
    parts (``three_to_three``) cannot, and are flagged. A sense join whose 5'
    gene is the screen's 3' partner (``sense_sense_reversed_partners``) makes
    the opposite fusion, not the one screened, and is flagged too.
Read-through (``readthrough_flag``)
    Flagged when either partner is an annotated read-through gene (every one
    of its GENCODE v19 transcripts is tagged ``readthrough_transcript``), or
    when the partners are on the same chromosome and strand, the 5' gene lies
    upstream of the 3' gene in transcription order, no other protein-coding
    gene on that strand lies between them, and the gap between the two gene
    bodies is at most :data:`READTHROUGH_MAX_GAP_NT`.
Reciprocal / partner SV (``partner_sv_flag``)
    ``flagged`` when the same donor (tumour sample) carries another SV linking the
    same two genes: ``reciprocal`` when that SV joins them in the opposite
    5'/3' order, ``same_order`` when it repeats this order, ``other`` when the
    other SV's orientation is not sense-sense or cannot be derived. ``pass``
    when the donor's full SV list was read and has no such SV.
"""

from __future__ import annotations

import gzip
from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from cfh.mapping.breakpoint_context import parse_strand, valid_gene_id

READTHROUGH_MAX_GAP_NT = 200_000
"""Largest gap between two adjacent same-strand gene bodies called read-through."""

FLAG_PASS = "pass"
FLAG_FLAGGED = "flagged"
FLAG_NOT_ASSESSED = "not_assessed"

SENSE_SENSE = "sense_sense"
SENSE_REVERSED = "sense_join_opposite_to_named_order"
FIVE_TO_FIVE = "five_to_five"
THREE_TO_THREE = "three_to_three"

QC_COLUMNS = (
    "orientation_flag",
    "orientation_class",
    "orientation_reason",
    "readthrough_flag",
    "readthrough_reason",
    "partner_sv_flag",
    "partner_sv_kind",
    "partner_sv_reason",
)


def void_qc(columns: Mapping[str, Any], rejection: str | None) -> dict[str, Any]:
    """``columns`` (the :data:`QC_COLUMNS`), or every flag ``not_assessed`` for a rejected event.

    A rejected event's genes are not the ones the flags were computed for, so no
    flag may read ``pass`` (or ``flagged``) for it.
    """
    if not rejection:
        return dict(columns)
    reason = (
        rejection
        if rejection.startswith(("event rejected", "transcript missing"))
        else f"event rejected: {rejection}"
    )
    void: dict[str, Any] = {}
    for flag in ("orientation", "readthrough", "partner_sv"):
        void[f"{flag}_flag"] = FLAG_NOT_ASSESSED
        void[f"{flag}_reason"] = reason
    void["orientation_class"] = None
    void["partner_sv_kind"] = None
    return {column: void[column] for column in QC_COLUMNS}


@dataclass(frozen=True)
class Flag:
    value: str
    reason: str
    kind: str | None = None


def kept_sign_from_connection(connection: object) -> tuple[str, str] | None:
    """The kept-side signs of site 1 and site 2 from an MSK/Delly ``Connection_Type``.

    ``3to5`` keeps site 1's lower side (its 3' end, ``+``) and site 2's higher
    side (``-``); ``5to3`` the reverse; ``3to3`` both lower; ``5to5`` both
    higher. Spaces are ignored (``"3 to 3"``); anything else is ``None``.
    """
    if not isinstance(connection, str):
        return None
    text = connection.replace(" ", "").lower()
    if text not in {"3to5", "5to3", "3to3", "5to5"}:
        return None
    sign = {"3": "+", "5": "-"}
    return sign[text[0]], sign[text[-1]]


def orientation(
    gene_a: str,
    strand_a: object,
    kept_a: object,
    gene_b: str,
    strand_b: object,
    kept_b: object,
    five_prime_gene: str,
) -> Flag:
    """Sense check of one junction between gene ``a`` (site a) and gene ``b`` (site b)."""
    values = {
        "gene strand a": parse_strand(strand_a),
        "gene strand b": parse_strand(strand_b),
        "kept side a": parse_strand(kept_a),
        "kept side b": parse_strand(kept_b),
    }
    bad = [name for name, value in values.items() if value is None]
    if bad:
        return Flag(FLAG_NOT_ASSESSED, f"missing or invalid {', '.join(bad)}")
    a_five = values["gene strand a"] == values["kept side a"]
    b_five = values["gene strand b"] == values["kept side b"]
    if a_five and b_five:
        return Flag(
            FLAG_FLAGGED,
            f"5'-5' join: both {gene_a} and {gene_b} keep their 5' ends",
            FIVE_TO_FIVE,
        )
    if not a_five and not b_five:
        return Flag(
            FLAG_FLAGGED,
            f"3'-3' join: both {gene_a} and {gene_b} keep their 3' ends",
            THREE_TO_THREE,
        )
    derived = gene_a if a_five else gene_b
    if derived != five_prime_gene:
        return Flag(
            FLAG_FLAGGED,
            f"sense join, but its 5' partner is {derived}, not the screen's {five_prime_gene}",
            SENSE_REVERSED,
        )
    return Flag(
        FLAG_PASS, f"sense-sense: {derived} 5', {gene_b if a_five else gene_a} 3'", SENSE_SENSE
    )


@dataclass(frozen=True)
class AnnotatedGene:
    identifier: str
    symbol: str
    chromosome: str
    start: int
    end: int
    strand: str
    biotype: str


class GeneAnnotation:
    """GENCODE v19 gene bodies and read-through genes, from UCSC hg19 tables."""

    def __init__(self, genes: Iterable[AnnotatedGene], readthrough_ids: set[str]):
        self.genes = list(genes)
        self.by_id = {g.identifier.split(".")[0]: g for g in self.genes}
        by_symbol: dict[str, list[AnnotatedGene]] = defaultdict(list)
        for gene in self.genes:
            by_symbol[gene.symbol].append(gene)
        self.by_symbol = dict(by_symbol)
        self.readthrough_ids = {i.split(".")[0] for i in readthrough_ids}
        self._coding: dict[tuple[str, str], list[AnnotatedGene]] = defaultdict(list)
        for gene in self.genes:
            if gene.biotype == "protein_coding":
                self._coding[gene.chromosome, gene.strand].append(gene)

    @classmethod
    def from_ucsc(cls, comp: Path, attrs: Path, tags: Path) -> GeneAnnotation:
        transcript_gene: dict[str, tuple[str, str, str]] = {}
        with gzip.open(attrs, "rt") as handle:
            for line in handle:
                row = line.rstrip("\n").split("\t")
                if len(row) < 5:
                    raise ValueError("malformed GENCODE attrs row")
                transcript_gene[row[4]] = (row[0], row[1], row[2])
        readthrough: set[str] = set()
        with gzip.open(tags, "rt") as handle:
            for line in handle:
                row = line.rstrip("\n").split("\t")
                if len(row) < 2:
                    raise ValueError("malformed GENCODE tag row")
                if row[1] == "readthrough_transcript":
                    readthrough.add(row[0])
        spans: dict[tuple[str, str, str, str, str], tuple[int, int]] = {}
        transcripts: dict[str, list[str]] = defaultdict(list)
        with gzip.open(comp, "rt") as handle:
            for line in handle:
                row = line.rstrip("\n").split("\t")
                if len(row) != 16 or row[1] not in transcript_gene:
                    raise ValueError("malformed/unmatched GENCODE genePred row")
                identifier, symbol, biotype = transcript_gene[row[1]]
                strand = row[3]
                if parse_strand(strand) is None:
                    raise ValueError(f"invalid strand {strand!r} in GENCODE genePred")
                key = (identifier, symbol, row[2].removeprefix("chr"), strand, biotype)
                start, end = int(row[4]) + 1, int(row[5])  # 1-based inclusive
                old = spans.get(key, (start, end))
                spans[key] = min(start, old[0]), max(end, old[1])
                transcripts[identifier].append(row[1])
        genes = [
            AnnotatedGene(gid, sym, chrom, s, e, strand, bio)
            for (gid, sym, chrom, strand, bio), (s, e) in spans.items()
        ]
        readthrough_genes = {
            gid for gid, ids in transcripts.items() if ids and all(t in readthrough for t in ids)
        }
        return cls(genes, readthrough_genes)

    def gene(self, symbol: str, gene_id: str | None = None) -> tuple[AnnotatedGene | None, str]:
        """The one annotated gene for ``gene_id`` (preferred) or ``symbol``, or why not."""
        if gene_id is not None:
            identifier = valid_gene_id(gene_id)
            if identifier is None:
                return None, f"malformed gene ID {gene_id!r}"
            found = self.by_id.get(identifier)
            return (found, "") if found else (None, f"{identifier} not in GENCODE v19")
        hits = self.by_symbol.get(symbol, [])
        if len(hits) != 1:
            return None, f"{symbol} matches {len(hits)} GENCODE v19 genes"
        return hits[0], ""

    def between(self, first: AnnotatedGene, second: AnnotatedGene) -> list[AnnotatedGene]:
        """Protein-coding genes on the same strand lying entirely between two genes."""
        low = min(first.end, second.end)
        high = max(first.start, second.start)
        return [
            g
            for g in self._coding.get((first.chromosome, first.strand), [])
            if g.identifier not in (first.identifier, second.identifier)
            and g.start > low
            and g.end < high
        ]


def place_on_sites(
    first: AnnotatedGene, second: AnnotatedGene, sites: Mapping[str, tuple[str, str]]
) -> tuple[tuple[str, str] | None, str]:
    """``(site of first, site of second)`` by GENCODE gene body, or why not.

    ``sites`` maps a site label to its raw ``(chromosome, position)``. Each gene
    is paired with the site its own body contains, never with a column label,
    so a source whose symbol columns are ordered differently from its
    coordinate columns is still read correctly. Anything but exactly one
    placement is ``None``.
    """

    def holds(gene: AnnotatedGene, site: str) -> bool:
        chromosome, position = sites[site]
        return (
            chromosome.removeprefix("chr") == gene.chromosome
            and position.isascii()
            and position.isdigit()
            and gene.start <= int(position) <= gene.end
        )

    options = [
        (a, b) for a in sites for b in sites if a != b and holds(first, a) and holds(second, b)
    ]
    if len(options) != 1:
        return None, (
            f"{len(options)} ways to place {first.symbol} and {second.symbol} on the two sites "
            "by gene body"
        )
    return options[0], ""


def readthrough(
    annotation: GeneAnnotation,
    five_gene: str,
    three_gene: str,
    five_gene_id: str | None = None,
    three_gene_id: str | None = None,
) -> Flag:
    five, five_problem = annotation.gene(five_gene, five_gene_id)
    three, three_problem = annotation.gene(three_gene, three_gene_id)
    annotated = [
        gene.symbol
        for gene in (five, three)
        if gene is not None and gene.identifier.split(".")[0] in annotation.readthrough_ids
    ]
    if annotated:
        return Flag(
            FLAG_FLAGGED, f"annotated read-through gene (GENCODE v19): {', '.join(annotated)}"
        )
    if five is None or three is None:
        return Flag(FLAG_NOT_ASSESSED, "; ".join(p for p in (five_problem, three_problem) if p))
    if five.chromosome != three.chromosome or five.strand != three.strand:
        return Flag(FLAG_PASS, "different chromosome or strand")
    upstream = five.start < three.start if five.strand == "+" else five.end > three.end
    if not upstream:
        return Flag(FLAG_PASS, f"{five.symbol} is not upstream of {three.symbol}")
    gap = max(0, max(five.start, three.start) - min(five.end, three.end) - 1)
    if gap > READTHROUGH_MAX_GAP_NT:
        return Flag(FLAG_PASS, f"gene bodies {gap} nt apart (> {READTHROUGH_MAX_GAP_NT})")
    between = annotation.between(five, three)
    if between:
        return Flag(
            FLAG_PASS,
            f"{len(between)} protein-coding gene(s) on the same strand between them "
            f"({', '.join(sorted(g.symbol for g in between)[:3])})",
        )
    return Flag(
        FLAG_FLAGGED,
        f"adjacent same-strand genes, {five.symbol} upstream of {three.symbol}, "
        f"gene bodies {gap} nt apart (<= {READTHROUGH_MAX_GAP_NT})",
    )


@dataclass(frozen=True)
class LinkedSv:
    """Another SV of the same donor touching both genes."""

    sv_id: str
    five_prime_gene: str | None
    """The 5' gene when the SV is a sense-sense join of the two genes, else ``None``."""


def partner_sv(
    five_gene: str,
    three_gene: str,
    own_sv: str,
    donor_svs: Mapping[str, list[LinkedSv]] | None,
) -> Flag:
    """Whether the donor carries another SV linking the two genes.

    ``donor_svs`` maps an unordered gene pair key (see :func:`pair_key`) to the
    donor's SVs touching both genes; ``None`` means the donor's SV list was not
    available (``not_assessed``).
    """
    if donor_svs is None:
        return Flag(FLAG_NOT_ASSESSED, "the donor's SV list is unavailable")
    others = [sv for sv in donor_svs.get(pair_key(five_gene, three_gene), []) if sv.sv_id != own_sv]
    if not others:
        return Flag(FLAG_PASS, "no other SV of this donor links the two genes")
    kinds = []
    for sv in others:
        if sv.five_prime_gene == three_gene:
            kinds.append("reciprocal")
        elif sv.five_prime_gene == five_gene:
            kinds.append("same_order")
        else:
            kinds.append("other")
    kind = (
        "reciprocal"
        if "reciprocal" in kinds
        else "same_order"
        if "same_order" in kinds
        else "other"
    )
    return Flag(
        FLAG_FLAGGED,
        f"{len(others)} other SV(s) link {five_gene} and {three_gene}: "
        + ", ".join(f"{sv.sv_id} ({k})" for sv, k in zip(others, kinds)),
        kind,
    )


def pair_key(first: str, second: str) -> str:
    return "|".join(sorted((first, second)))
