"""Location, retained-intron product, splice evidence, census and QC flags.

Synthetic genes on a synthetic genome, so every expected value is derived by
hand: a plus-strand 5' gene on chromosome 1 and a minus-strand 3' gene on
chromosome 2.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import requests

from cfh.cohort import fusion_qc
from cfh.cohort.domain_screen import SCREEN_COLUMNS
from cfh.cohort.intron_splice_model import (
    PROBLEM_REJECTED,
    EndInput,
    EventContext,
    contested_identity,
    event_columns,
    family_retained_status,
    spliced_product_basis,
    void_contested_ends,
)
from cfh.mapping import maxentscan
from cfh.mapping.breakpoint_context import (
    REGION_INTERGENIC,
    locate_end,
    parse_strand,
    structure_model,
    valid_gene_id,
    valid_transcript_id,
)
from cfh.mapping.domain_intron_census import domain_boundaries
from cfh.mapping.genome_nexus_source import (
    CanonicalTranscript,
    ExonRecord,
    PfamDomain,
    UtrRecord,
)
from cfh.mapping.genomic_windows import GenomicWindowSource, Window, reverse_complement
from cfh.mapping.intron_retention import (
    SPLICED_PRODUCT_LABEL,
    STOP_FIVE_PRIME_INTRON,
    STOP_THREE_PRIME_CDS,
    retained_intron_product,
)
from cfh.mapping.junction_domain_classifier import RECONSTITUTION_CLASSES
from cfh.mapping.junction_translation import TranscriptDomain, TranscriptExon, TranscriptModel
from cfh.mapping.splice_evidence import splice_evidence

# ----------------------------------------------------------------------------- genome

FIVE_EXON1 = "ATG" + "GCT" * 9  # 30 nt, c.1-30
FIVE_EXON2 = "GCT" * 9 + "TAA"  # 30 nt, c.31-60
FIVE_INTRON_STOP = "GTAAGT" + "TAG" + "C" * 61  # stop codon at intron +7..+9
FIVE_INTRON_OPEN = "GTAAGT" + "GCT" * 21 + "C"  # 70 nt, no stop in frame 0

THREE_EXON1 = "ATG" + "GCA" * 9  # transcript order, c.1-30
THREE_EXON2 = "GCA" * 9 + "TGA"  # c.31-60
THREE_INTRON = "GTAAGT" + "C" * 44 + "TTTTTTTTTTTTTTTTCAG"  # 69 nt, ends in an acceptor


def five_genome(intron: str) -> str:
    # 1-based: exon 1 at 101-130, intron 131-200, exon 2 at 201-230.
    return "N" + "A" * 100 + FIVE_EXON1 + intron + FIVE_EXON2 + "A" * 170


def three_genome() -> str:
    # Minus strand: transcript index i sits at genomic 230 - i.
    transcript = THREE_EXON1 + THREE_INTRON + "C" + THREE_EXON2  # intron padded to 70
    assert len(transcript) == 130
    return "N" + "T" * 100 + reverse_complement(transcript) + "T" * 170


class FakeWindows:
    def __init__(self, genomes: dict[str, str], fail: bool = False):
        self.genomes = genomes
        self.fail = fail
        self.calls = 0

    def oriented(self, chromosome: str, start: int, end: int, strand: int) -> Window:
        self.calls += 1
        if self.fail:
            return Window(None, "HTTP 503")
        sequence = self.genomes[chromosome][start : end + 1]
        return Window(sequence if strand == 1 else reverse_complement(sequence))


def five_model() -> TranscriptModel:
    return TranscriptModel(
        gene="FIVE",
        transcript_id="ENST00000000001",
        genome_build="GRCh37",
        strand=1,
        exons=(TranscriptExon(1, 101, 130), TranscriptExon(2, 201, 230)),
        cds_start=101,
        cds_end=230,
        cds_sequence=FIVE_EXON1 + FIVE_EXON2,
        domains=(TranscriptDomain("PF00001", 2, 8),),
    )


def three_model() -> TranscriptModel:
    return TranscriptModel(
        gene="THREE",
        transcript_id="ENST00000000002",
        genome_build="GRCh37",
        strand=-1,
        exons=(TranscriptExon(1, 201, 230), TranscriptExon(2, 101, 130)),
        cds_start=101,
        cds_end=230,
        cds_sequence=THREE_EXON1 + THREE_EXON2,
        domains=(TranscriptDomain("PF00002", 12, 18),),
    )


# ----------------------------------------------------------------------------- MaxEntScan


def test_maxentscan_matches_published_examples():
    assert maxentscan.score5("cagGTAAGT") == pytest.approx(10.86, abs=0.005)
    assert maxentscan.score3("ttccaaacgaacttttgtAGgga") == pytest.approx(2.89, abs=0.005)
    assert maxentscan.score3("tgtctttttctgtgtggcAGtgg") == pytest.approx(8.19, abs=0.005)


def test_maxentscan_never_scores_unknown_bases_and_checks_length():
    assert maxentscan.score5("CAGGTANGT") is None
    assert maxentscan.score3("ttccaaacgaacttttgtAGgNa") is None
    with pytest.raises(ValueError):
        maxentscan.score5("CAGGTAAG")


# ----------------------------------------------------------------------------- validation


@pytest.mark.parametrize("value", ["+", "-"])
def test_strand_accepts_only_ascii_plus_or_minus(value):
    assert parse_strand(value) == (1 if value == "+" else -1)


@pytest.mark.parametrize("value", ["−", "–", " +", "+ ", "1", "-1", "", None, "+-", 1])
def test_strand_rejects_anything_else(value):
    assert parse_strand(value) is None


def test_identifier_validation():
    assert valid_transcript_id("ENST00000263735") == "ENST00000263735"
    assert valid_transcript_id("ENST00000263735.4") is None
    assert valid_transcript_id("ENST0000026373X") is None
    assert valid_gene_id("ENSG00000119888.6") == "ENSG00000119888"
    assert valid_gene_id("ENSG0000011988") is None


def test_orientation_rejects_non_ascii_strand():
    flag = fusion_qc.orientation("A", "−", "+", "B", "+", "-", "A")
    assert flag.value == "not_assessed"


# ----------------------------------------------------------------------------- location


def test_location_plus_strand_intron_exon_and_intergenic():
    model = five_model()
    intron = locate_end(model, 160)
    assert (intron.region, intron.intron_number, intron.intron_context) == ("intron", 1, "coding")
    assert (intron.distance_to_donor_nt, intron.distance_to_acceptor_nt) == (30, 41)
    assert (intron.nearest_splice_boundary, intron.nearest_splice_boundary_nt) == ("donor", 30)
    exon = locate_end(model, 205)
    assert (exon.region, exon.exon_number, exon.cds_position) == ("coding_exon", 2, 35)
    assert (exon.distance_to_acceptor_nt, exon.distance_to_donor_nt) == (4, None)
    outside = locate_end(model, 50)
    assert outside.region == REGION_INTERGENIC and outside.exon_number is None


def test_location_minus_strand_counts_in_transcript_order():
    model = three_model()
    # Genomic 151 is transcript index 79: intron 1, 50 nt past exon 1, 21 before exon 2.
    end = locate_end(model, 151)
    assert (end.region, end.intron_number) == ("intron", 1)
    assert (end.distance_to_donor_nt, end.distance_to_acceptor_nt) == (50, 21)
    first_exon = locate_end(model, 229)
    assert (first_exon.exon_number, first_exon.distance_to_acceptor_nt) == (1, None)
    assert first_exon.distance_to_donor_nt == 28


def test_location_rejects_malformed_breakpoint():
    end = locate_end(five_model(), "160")  # type: ignore[arg-type]
    assert end.region == "not_assessed" and end.location_status == "not_assessed"


def _canonical(strands=(1, 1), protein_length=19, domains=()) -> CanonicalTranscript:
    return CanonicalTranscript(
        transcript_id="ENST00000000001",
        refseq_mrna_id=None,
        protein_id=None,
        protein_length=protein_length,
        uniprot_id=None,
        pfam_domains=list(domains),
        exons=[
            ExonRecord("ENSE1", 101, 130, 1, strands[0]),
            ExonRecord("ENSE2", 201, 230, 2, strands[1]),
        ],
        utrs=[],
    )


def test_structure_model_rejects_mixed_strands_and_noncoding():
    model, problem = structure_model("FIVE", _canonical(strands=(1, -1)), "GRCh37")
    assert model is None and "strand" in (problem or "")
    model, problem = structure_model("FIVE", _canonical(protein_length=0), "GRCh37")
    assert model is None and "not protein coding" in (problem or "")
    model, problem = structure_model("FIVE", _canonical(), "GRCh37")
    assert model is not None and problem is None


# ----------------------------------------------------------------------------- windows


class _Response:
    def __init__(self, status: int, payload: object):
        self.status_code = status
        self._payload = payload
        self.headers: dict[str, str] = {}

    def json(self):
        return self._payload


class _Session:
    def __init__(self, responses):
        self.responses = list(responses)
        self.calls = 0

    def get(self, *args, **kwargs):
        self.calls += 1
        item = self.responses.pop(0)
        if isinstance(item, Exception):
            raise item
        return item


def test_failed_sequence_fetch_is_not_assessed_and_never_cached(tmp_path: Path):
    session = _Session([requests.ConnectionError("down")] * 2)
    source = GenomicWindowSource(
        "GRCh37", tmp_path, session=session, max_retries=1, backoff_seconds=0
    )
    window = source.forward("1", 100, 109)
    assert window.sequence is None and "request failed" in (window.problem or "")
    cached = [p for p in source.cache_dir.iterdir() if p.name != "_provenance.json"]
    assert cached == []
    # The next call asks the network again: no negative was stored.
    session.responses = [_Response(200, {"seq": "ACGTACGTAC"})]
    assert source.forward("1", 100, 109).sequence == "ACGTACGTAC"
    stored = json.loads((source.cache_dir / "1_100_109.json").read_text())
    assert stored["genome_build"] == "GRCh37"


@pytest.mark.parametrize(
    "response",
    [
        _Response(200, {"seq": "ACGT"}),  # partial
        _Response(200, {"seq": "ACGTXCGTAC"}),  # not ACGTN
        _Response(404, {"error": "no"}),
        _Response(200, {"nothing": 1}),
    ],
)
def test_bad_windows_are_never_cached(tmp_path: Path, response):
    source = GenomicWindowSource(
        "GRCh37", tmp_path, session=_Session([response]), max_retries=0, backoff_seconds=0
    )
    assert source.forward("1", 100, 109).sequence is None
    assert [p.name for p in source.cache_dir.iterdir()] == ["_provenance.json"]


def test_window_cache_requires_a_build_label(tmp_path: Path):
    with pytest.raises(ValueError):
        GenomicWindowSource(None, tmp_path)
    unlabelled = tmp_path / "ensembl_region" / "GRCh37"
    unlabelled.mkdir(parents=True)
    (unlabelled / "1_1_10.json").write_text("{}")
    with pytest.raises(ValueError, match="genome build is unknown"):
        GenomicWindowSource("GRCh37", tmp_path)


def test_window_cache_of_another_build_raises(tmp_path: Path):
    GenomicWindowSource("GRCh37", tmp_path)
    marker = tmp_path / "ensembl_region" / "GRCh37" / "_provenance.json"
    marker.write_text(json.dumps({"genome_build": "GRCh38"}))
    with pytest.raises(ValueError):
        GenomicWindowSource("GRCh37", tmp_path)


def test_window_rejects_invalid_chromosome(tmp_path: Path):
    source = GenomicWindowSource("GRCh37", tmp_path, session=_Session([]))
    assert source.forward("chrUn_gl000220", 1, 10).sequence is None


# ----------------------------------------------------------------------------- retention


def test_retained_intron_stop_in_five_prime_intron():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_STOP), "2": three_genome()})
    product = retained_intron_product(five_model(), 160, "1", three_model(), 151, "2", windows)
    assert product.status == "assessed"
    assert product.first_stop_region == STOP_FIVE_PRIME_INTRON
    assert (product.stop_offset_nt, product.protein_length_aa) == (36, 12)
    assert product.five_prime_intron_nt == 30
    # The 5' domain (residues 2-8) is kept whole; the 3' one is never reached.
    assert product.domains == ("PF00001:five_prime:intact", "PF00002:three_prime:lost")
    assert product.any_domain_survives is True


def test_retained_intron_reads_through_into_three_prime_cds_in_frame():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_OPEN), "2": three_genome()})
    product = retained_intron_product(five_model(), 160, "1", three_model(), 151, "2", windows)
    assert product.status == "assessed"
    # 30 coding + 30 intronic + 21 bridge = 81 nt before the 3' CDS from c.31: in frame.
    assert product.three_prime_frame == "in_frame"
    assert product.first_stop_region == STOP_THREE_PRIME_CDS
    assert product.protein_length_aa == (81 + 27) // 3
    assert "PF00002:three_prime:intact" in product.domains


def test_failed_fetch_gives_not_assessed_retained_product():
    windows = FakeWindows({}, fail=True)
    product = retained_intron_product(five_model(), 160, "1", three_model(), 151, "2", windows)
    assert product.status == "not_assessed"
    assert "fetch failed" in (product.reason or "")
    assert product.first_stop_region is None and product.protein_length_aa is None


def test_reference_mismatch_gives_not_assessed():
    genome = five_genome(FIVE_INTRON_STOP)
    broken = genome[:128] + "CCC" + genome[131:]  # last exon-1 bases disagree with the CDS
    windows = FakeWindows({"1": broken, "2": three_genome()})
    product = retained_intron_product(five_model(), 160, "1", three_model(), 151, "2", windows)
    assert product.status == "not_assessed" and "does not match" in (product.reason or "")


def test_retention_not_applicable_without_an_intronic_end():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_STOP), "2": three_genome()})
    product = retained_intron_product(five_model(), 110, "1", three_model(), 120, "2", windows)
    assert product.status == "not_applicable"
    assert windows.calls == 0


# ----------------------------------------------------------------------------- splice evidence


def test_splice_evidence_scores_wild_type_and_as_joined_sites():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_STOP), "2": three_genome()})
    # 5' break 3 nt past the donor: the as-joined 9-mer takes 3 bases from the 3' side.
    evidence = splice_evidence(five_model(), 133, "1", three_model(), 151, "2", windows)
    assert evidence.status == "assessed"
    donor = evidence.donor
    assert donor is not None and donor.wild_type == "GCTGTAAGT"
    assert donor.as_joined is not None and donor.as_joined[:6] == "GCTGTA"
    assert donor.as_joined[6:] == reverse_complement(three_genome()[149:152])
    assert donor.wild_type_score == pytest.approx(maxentscan.score5("GCTGTAAGT"))
    acceptor = evidence.acceptor
    assert acceptor is not None and acceptor.as_joined == acceptor.wild_type  # 21 nt kept
    # A cryptic acceptor inside exon 2 (4 nt past its start) maps to c.35, out of frame.
    assert any("+25: out of frame" in item for item in evidence.rescue_detail)


def test_splice_evidence_failed_fetch_is_not_assessed():
    evidence = splice_evidence(
        five_model(), 160, "1", three_model(), 151, "2", FakeWindows({}, fail=True)
    )
    assert evidence.status == "not_assessed"
    assert evidence.columns()["five_prime_donor_wild_type_maxent"] is None


# ----------------------------------------------------------------------------- event columns


class _Source:
    """Just enough of TranscriptModelSource for :class:`EventContext`."""

    def __init__(self):
        self.models = {"FIVE": five_model(), "THREE": three_model()}

    def resolve(self, gene, annotated=None):
        from cfh.mapping.transcript_models import ResolvedTranscript

        model = self.models.get(gene)
        if model is None:
            return ResolvedTranscript(gene, None, None, None, None, (), f"no transcript for {gene}")
        transcript = CanonicalTranscript(
            transcript_id=model.transcript_id,
            refseq_mrna_id=None,
            protein_id=None,
            protein_length=19,
            uniprot_id=None,
            pfam_domains=[],
            exons=[
                ExonRecord(f"E{e.rank}", e.start, e.end, e.rank, model.strand) for e in model.exons
            ],
            utrs=[],
        )
        return ResolvedTranscript(gene, transcript, "canonical", model.transcript_id, False)

    def model(self, resolved):
        return self.models[resolved.gene], None


def _row(**overrides) -> dict[str, str]:
    row = {
        "five_prime_gene": "FIVE",
        "three_prime_gene": "THREE",
        "five_prime_breakpoint": "160",
        "three_prime_breakpoint": "151",
        "five_prime_chromosome": "1",
        "three_prime_chromosome": "2",
        "five_prime_ensembl_transcript": "ENST00000000001",
        "three_prime_ensembl_transcript": "ENST00000000002",
        "pfam_family": "PF00001",
        "reconstitution_class": "not_split_on_both",
        "junction_mechanism": "splice_mediated",
        "annotation_problem": "",
        "tumor_split_reads": "14",
    }
    row.update(overrides)
    return row


def test_retained_product_never_replaces_the_spliced_product():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_STOP), "2": three_genome()})
    context = EventContext(_Source(), windows, "GRCh37")  # type: ignore[arg-type]
    row = _row()
    before = dict(row)
    columns = event_columns(context, [row], build_products=True)
    assert row == before  # the screen row is not touched
    assert not set(columns) & set(row)  # no screen column is overwritten
    assert not set(columns) & set(SCREEN_COLUMNS)
    assert columns["retained_status"] == "assessed"
    assert spliced_product_basis(row) == SPLICED_PRODUCT_LABEL
    assert not [key for key in columns if "class" in key or key.startswith("reconstitution")]
    assert row["reconstitution_class"] in RECONSTITUTION_CLASSES


def test_rejected_transcript_voids_every_derived_column():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_STOP), "2": three_genome()})
    context = EventContext(_Source(), windows, "GRCh37")  # type: ignore[arg-type]
    row = _row(annotation_problem="FIVE: canonical gene ID X disagrees with Y")
    columns = event_columns(context, [row], build_products=True)
    assert windows.calls == 0
    for side in ("five_prime", "three_prime"):
        assert columns[f"{side}_region"] == "not_assessed"
        assert columns[f"{side}_location_reason"].startswith("transcript rejected")
        for field in ("exon_number", "intron_number", "distance_to_donor_nt", "cds_position"):
            assert columns[f"{side}_{field}"] is None
    assert columns["retained_status"] == "not_assessed"
    assert columns["alternative_convention_retained_status"] == "not_assessed"
    assert columns["splice_evidence_status"] == "not_assessed"
    measured = [
        key
        for key, value in columns.items()
        if value is not None
        and not key.endswith(("status", "reason", "region", "location_transcript"))
        and key not in ("cryptic_window_nt", "cryptic_min_maxent")
        and value not in (0, (), False, "not_assessed")
    ]
    assert measured == []


def test_missing_model_is_no_transcript_model_not_negative():
    context = EventContext(_Source(), FakeWindows({}), "GRCh37")  # type: ignore[arg-type]
    columns = event_columns(context, [_row(three_prime_gene="GHOST")], build_products=True)
    assert columns["three_prime_region"] == "no_transcript_model"
    assert columns["three_prime_location_status"] == "not_assessed"
    assert columns["retained_status"] == "not_assessed"


def test_family_retained_status_reads_partner_copies():
    domains = "PF1:five_prime:intact;PF1:three_prime:lost;PF2:five_prime:truncated"
    assert family_retained_status(domains, "PF1", "three_prime") == "lost"
    assert family_retained_status(domains, "PF2", "three_prime") == "no_copy"
    assert family_retained_status(None, "PF1", "five_prime") is None


# ----------------------------------------------------------------------------- census


def test_census_finds_a_coding_exon_boundary_inside_a_domain():
    # Exon 1 codes c.1-30, so the boundary after c.30 falls in residues 10/11.
    inside = PfamDomain("PF00001", 5, 15)
    within_exon = PfamDomain("PF00002", 2, 9)
    records = domain_boundaries("FIVE", _canonical(domains=[inside, within_exon]), "GRCh37")
    by_family = {r.family: r for r in records}
    assert by_family["PF00001"].internal_boundaries == (30,)
    assert by_family["PF00001"].has_internal_intron is True
    assert by_family["PF00002"].has_internal_intron is False


def test_census_does_not_trust_a_cds_that_disagrees_with_protein_length():
    records = domain_boundaries(
        "FIVE", _canonical(protein_length=25, domains=[PfamDomain("PF1", 2, 9)]), "GRCh37"
    )
    assert records[0].status == "not_assessed" and records[0].has_internal_intron is None


def test_census_uses_utr_bounds():
    transcript = _canonical(domains=[PfamDomain("PF1", 1, 5)], protein_length=14)
    transcript.utrs = [UtrRecord("five_prime_UTR", 101, 115, 1)]
    records = domain_boundaries("FIVE", transcript, "GRCh37")
    assert records[0].status == "assessed"  # 45 coding nt = 3 * 14 + 3


# ----------------------------------------------------------------------------- QC flags


def test_orientation_flags():
    sense = fusion_qc.orientation("A", "+", "+", "B", "+", "-", "A")
    assert (sense.value, sense.kind) == ("pass", "sense_sense")
    assert fusion_qc.orientation("A", "+", "+", "B", "-", "-", "A").reason.startswith("5'-5'")
    assert fusion_qc.orientation("A", "+", "-", "B", "+", "-", "A").reason.startswith("3'-3'")
    swapped = fusion_qc.orientation("A", "+", "+", "B", "+", "-", "B")
    assert swapped.value == "flagged" and swapped.kind == "sense_sense_reversed_partners"


def test_connection_types():
    assert fusion_qc.kept_sign_from_connection("3to5") == ("+", "-")
    assert fusion_qc.kept_sign_from_connection("3 to 3") == ("+", "+")
    assert fusion_qc.kept_sign_from_connection("5to5") == ("-", "-")
    assert fusion_qc.kept_sign_from_connection("unknown") is None
    assert fusion_qc.kept_sign_from_connection(None) is None


def _annotation() -> fusion_qc.GeneAnnotation:
    genes = [
        fusion_qc.AnnotatedGene("ENSG00000000001", "UP", "1", 1000, 2000, "+", "protein_coding"),
        fusion_qc.AnnotatedGene("ENSG00000000002", "DOWN", "1", 5000, 6000, "+", "protein_coding"),
        fusion_qc.AnnotatedGene(
            "ENSG00000000003", "FAR", "1", 900000, 901000, "+", "protein_coding"
        ),
        fusion_qc.AnnotatedGene(
            "ENSG00000000004", "UP-DOWN", "1", 1000, 6000, "+", "protein_coding"
        ),
    ]
    return fusion_qc.GeneAnnotation(genes, {"ENSG00000000004.1"})


def test_readthrough_flags():
    annotation = _annotation()
    adjacent = fusion_qc.readthrough(annotation, "UP", "DOWN")
    assert adjacent.value == "flagged" and "adjacent" in adjacent.reason
    assert fusion_qc.readthrough(annotation, "DOWN", "UP").value == "pass"  # wrong order
    assert fusion_qc.readthrough(annotation, "DOWN", "FAR").value == "pass"  # too far
    tagged = fusion_qc.readthrough(annotation, "UP", "UP-DOWN")
    assert tagged.value == "flagged" and "annotated read-through" in tagged.reason
    assert fusion_qc.readthrough(annotation, "UP", "MISSING").value == "not_assessed"


def test_partner_sv_flags():
    key = fusion_qc.pair_key("A", "B")
    svs = {key: [fusion_qc.LinkedSv("sv1", "A"), fusion_qc.LinkedSv("sv2", "B")]}
    reciprocal = fusion_qc.partner_sv("A", "B", "sv1", svs)
    assert (reciprocal.value, reciprocal.kind) == ("flagged", "reciprocal")
    alone = fusion_qc.partner_sv("A", "B", "sv1", {key: [fusion_qc.LinkedSv("sv1", "A")]})
    assert alone.value == "pass"
    assert fusion_qc.partner_sv("A", "B", "sv1", None).value == "not_assessed"


def test_contested_identity_voids_both_ends() -> None:
    accepted = {"annotation_problem": ""}
    rejected = {"annotation_problem": "CFB: canonical gene ID ENSG1 disagrees with ENSG2"}
    ends = {"five_prime": EndInput(breakpoint=10), "three_prime": EndInput()}
    assert contested_identity([accepted, accepted]) is None
    assert contested_identity([rejected, rejected]) is None
    assert void_contested_ends([accepted], ends) == ends
    voided = void_contested_ends([accepted, rejected], ends)
    for end in voided.values():
        assert end.problem_kind == PROBLEM_REJECTED
        assert end.breakpoint is None
        assert end.problem is not None and "disagree on transcript identity" in end.problem
