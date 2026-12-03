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
    assert swapped.value == "flagged" and swapped.kind == "sense_join_opposite_to_named_order"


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


# ----------------------------------------------------------------------------- NMD

from cfh.cohort.intron_splice_model import counts_as_domain_survival  # noqa: E402
from cfh.cohort.retained_sequence import retained_record  # noqa: E402
from cfh.mapping import breakpoint_uncertainty as bu  # noqa: E402
from cfh.mapping import nmd  # noqa: E402
from cfh.mapping.junction_translation import (  # noqa: E402
    MECHANISM_SPLICE,
    JunctionPrediction,
)

THREE3_CDS = "ATG" + "GCA" * 9 + "GCA" + "TAA" + "GCA" * 28 + "GCA" * 9 + "TGA"


def three_exon_model(cds: str = THREE3_CDS) -> TranscriptModel:
    # Plus strand: exon 1 c.1-30, exon 2 c.31-120, exon 3 c.121-150 (last).
    return TranscriptModel(
        gene="THREE3",
        transcript_id="ENST00000000003",
        genome_build="GRCh37",
        strand=1,
        exons=(TranscriptExon(1, 1, 30), TranscriptExon(2, 101, 190), TranscriptExon(3, 301, 330)),
        cds_start=1,
        cds_end=330,
        cds_sequence=cds,
    )


def test_exon_cds_bounds_in_transcript_order_both_strands():
    assert nmd.exon_cds_bounds(three_exon_model())[0] == [(1, 30), (31, 120), (121, 150)]
    assert nmd.exon_cds_bounds(three_model())[0] == [(1, 30), (31, 60)]


def test_nmd_threshold_is_more_than_50_nt_with_55_nt_sensitivity():
    assert nmd.nmd_call(100, [151]).nmd_predicted == "yes"  # 51 nt
    assert nmd.nmd_call(100, [150]).nmd_predicted == "no"  # exactly 50 nt
    call = nmd.nmd_call(100, [153])  # 53 nt: NMD at 50, not at 55
    assert (call.nmd_predicted, call.nmd_predicted_at_55_nt, call.label) == (
        "yes",
        "no",
        "likely_not_translated",
    )
    assert nmd.nmd_call(100, [90]).nmd_predicted == "no"  # stop past the last junction
    assert nmd.nmd_call(100, []).nmd_predicted == "no"  # no junction at all


def test_spliced_nmd_places_the_last_junction_in_the_three_prime_partner():
    three = three_exon_model()
    cds = five_model().cds_sequence[:30] + three.cds_sequence[30:]
    prediction = JunctionPrediction(
        "FIVE",
        "THREE3",
        "GRCh37",
        "both",
        mechanism=MECHANISM_SPLICE,
        five_prime_cds_retained=30,
        three_prime_cds_start=31,
        chimeric_cds=cds,
    )
    call = nmd.spliced_nmd(prediction, five_model(), three)
    # Stop TAA at fused offsets 33-35; last junction after offset 30 + 120 - 31 = 119.
    assert (call.stop_end_offset_nt, call.last_junction_offset_nt) == (35, 119)
    assert (call.stop_to_last_junction_nt, call.nmd_predicted) == (84, "yes")


def test_nmd_not_assessed_when_stop_or_junction_cannot_be_placed():
    three = three_exon_model()
    no_stop = JunctionPrediction(
        "FIVE",
        "THREE3",
        "GRCh37",
        "both",
        mechanism=MECHANISM_SPLICE,
        five_prime_cds_retained=30,
        three_prime_cds_start=31,
        chimeric_cds="ATG" + "GCA" * 20,
    )
    call = nmd.spliced_nmd(no_stop, five_model(), three)
    assert call.status == "not_assessed" and call.nmd_predicted is None
    broken = three_exon_model(cds=THREE3_CDS[:-3])  # exons no longer reproduce the CDS
    assert (
        nmd.retained_nmd(
            five_model(),
            broken,
            prefix_nt=30,
            before_suffix_nt=81,
            suffix_cds_start=31,
            stop_offset=36,
        ).nmd_predicted
        is None
    )
    assert (
        nmd.retained_nmd(
            five_model(),
            three,
            prefix_nt=30,
            before_suffix_nt=81,
            suffix_cds_start=31,
            stop_offset=None,
        ).status
        == "not_assessed"
    )


def test_retained_nmd_counts_only_junctions_outside_the_retained_exon():
    call = nmd.retained_nmd(
        five_model(),
        three_exon_model(),
        prefix_nt=30,
        before_suffix_nt=81,
        suffix_cds_start=31,
        stop_offset=55,
    )
    # Last junction: 81 + 120 - 31 = 170; stop ends at 57: 113 nt upstream.
    assert (call.last_junction_offset_nt, call.stop_to_last_junction_nt) == (170, 113)
    assert call.nmd_predicted == "yes"


def test_nmd_predicted_product_never_counts_as_domain_survival():
    event = {
        "retained_status": "assessed",
        "retained_any_domain_survives": True,
        "retained_nmd_predicted": "yes",
    }
    assert not counts_as_domain_survival(event)
    assert not counts_as_domain_survival(event | {"retained_nmd_predicted": None})
    assert counts_as_domain_survival(event | {"retained_nmd_predicted": "no"})


# ----------------------------------------------------------------------------- uncertainty


def test_breakpoint_resolution_never_assumes_precise():
    model = five_model()
    assert bu.classify_end(model, precision="PRECISE").resolution == bu.PRECISE_CALL
    for value in ("IMPRECISE", "", None, "IMPPRECISE", "precise"):
        assert bu.classify_end(model, precision=value).resolution == bu.NO_INTERVAL
    assert bu.classify_end(None, precision="PRECISE").resolution == bu.NOT_LOCATED


def test_interval_within_single_intron_vs_crossing():
    model = five_model()  # intron 131-200
    assert bu.classify_interval(model, 140, 180).resolution == bu.WITHIN_SINGLE_INTRON
    assert bu.classify_interval(model, 140, 185).resolution == bu.CROSSES  # acceptor window
    assert bu.classify_interval(model, 133, 150).resolution == bu.CROSSES  # donor window
    assert bu.classify_interval(model, 125, 150).resolution == bu.CROSSES  # exon


def test_retained_product_needs_a_precise_call_spliced_accepts_an_intronic_interval():
    model = five_model()
    within = bu.classify_end(model, precision="IMPRECISE", interval=(140, 180))
    precise = bu.classify_end(model, precision="PRECISE")
    assert bu.product_status([within, precise], bu.SPLICED_DETERMINED)[0] == "determined"
    assert bu.product_status([within, precise], bu.RETAINED_DETERMINED)[0] == "not_assessed"
    missing = bu.classify_end(model, precision="IMPRECISE")
    assert bu.product_status([missing, precise], bu.SPLICED_DETERMINED)[0] == "not_assessed"


# ----------------------------------------------------------------------------- sequence layer


def test_retained_record_uses_only_five_prime_residues():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_STOP), "2": three_genome()})
    product = retained_intron_product(five_model(), 160, "1", three_model(), 151, "2", windows)
    assert product.protein is not None and len(product.protein) == 12
    built = retained_record("PF00001", five_model(), product.protein, product.prefix_nt)
    assert built.status == "record" and built.record is not None
    record = built.record
    assert (record.domain_start, record.domain_end, record.junction_index) == (2, 8, 10)
    assert record.three.gene == record.five.gene  # the 5' parent is the only reference
    assert all(record.chimera_position("three", p) is None for p in range(1, 20))
    assert record.origin(11)[0] == "three" and record.origin(11)[1] > len(record.three.protein)


def test_retained_record_domain_absent_or_mismatch():
    late = TranscriptModel(
        **{**five_model().__dict__, "domains": (TranscriptDomain("PF9", 15, 18),)}
    )
    assert retained_record("PF9", late, "M" + "A" * 11, 30).status == "domain_absent"
    assert retained_record("PF00001", five_model(), "MW" + "A" * 10, 30).status == "not_assessed"
    assert retained_record("PF00001", five_model(), None, 30).status == "not_assessed"


# ----------------------------------------------------------------------------- QC sites


def _gene(symbol: str, chromosome: str, start: int, end: int, strand: str = "-"):
    return fusion_qc.AnnotatedGene("ENSG00000000001", symbol, chromosome, start, end, strand, "pc")


def test_sites_are_paired_with_genes_by_coordinate_not_column_label():
    tmprss2 = _gene("TMPRSS2", "21", 42_836_478, 42_903_043)
    erg = _gene("ERG", "21", 39_751_949, 40_033_704)
    # Symbols listed 5' first, coordinates in caller order (ERG's site is site 1).
    sites = {"1": ("21", "39800000"), "2": ("21", "42870000")}
    assert fusion_qc.place_on_sites(tmprss2, erg, sites)[0] == ("2", "1")
    signs = fusion_qc.kept_sign_from_connection("3to5")
    assert signs is not None
    kept = {"1": signs[0], "2": signs[1]}
    flag = fusion_qc.orientation("TMPRSS2", "-", kept["2"], "ERG", "-", kept["1"], "TMPRSS2")
    assert flag.kind == fusion_qc.SENSE_SENSE
    ambiguous = {"1": ("21", "42870000"), "2": ("21", "42880000")}
    assert fusion_qc.place_on_sites(tmprss2, erg, ambiguous)[0] is None


def test_existing_sequence_layer_scores_a_retained_record_unchanged():
    # pyhmmer is a runtime dependency (pyproject) and CI installs it; a bare
    # environment without it skips this one HMMER test instead of erroring.
    pytest.importorskip("pyhmmer", reason="pyhmmer (HMMER) is not installed")
    from cfh.domain_function.assess import assess_record
    from cfh.domain_function.pfam_hmm import load_hmm

    data = Path(__file__).parent / "data" / "domain_function"
    protein = "".join(
        line.strip()
        for line in (data / "Q01543_FLI1.fasta").read_text().splitlines()
        if not line.startswith(">")
    )
    back = {aa: codon for codon, aa in _CODONS.items()}
    cds = "".join(back[aa] for aa in protein) + "TAA"
    ets = (277, 362)
    model = TranscriptModel(
        gene="FLI1",
        transcript_id="ENST00000000009",
        genome_build="GRCh37",
        strand=1,
        exons=(TranscriptExon(1, 1, len(cds)),),
        cds_start=1,
        cds_end=len(cds),
        cds_sequence=cds,
        domains=(TranscriptDomain("PF00178", *ets),),
    )
    assert model.protein == protein
    hmm = load_hmm(data / "PF00178.hmm.gz")
    # Whole ETS domain kept before the retained junction: scored at or above GA.
    whole = retained_record("PF00178", model, protein[:400] + "GSRV", 1200).record
    # Junction inside the ETS domain: 5' residues to 300, then intron-encoded residues.
    cut = retained_record("PF00178", model, protein[:300] + "LSVPGRQWS", 900).record
    assert whole is not None and cut is not None
    whole_metrics = assess_record(whole, hmm, {"five": None, "three": None}, {})
    cut_metrics = assess_record(cut, hmm, {"five": None, "three": None}, {})
    assert whole_metrics["hmm_status"] == cut_metrics["hmm_status"] == "scored"
    assert whole_metrics["chimera_passes_ga"] is True
    assert cut_metrics["tier"] == "likely_broken"  # B1: below GA while the parent passes
    assert whole_metrics["tier"] != "likely_intact"  # no UniProt/AFDB inputs given


_CODONS = {
    a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[i]
    for i, (a, b, c) in enumerate((a, b, c) for a in "TCAG" for b in "TCAG" for c in "TCAG")
}


# ----------------------------------------------------------------------------- review round 2
# Each test below fails on f0c2308 (Codex's blocking findings 1-5).

from cfh.mapping import splice_evidence as se  # noqa: E402

REJECTED = "F11R: canonical gene ID ENSG00000158769 disagrees with ENSG00000270149"


def test_rejected_event_publishes_no_qc_pass():
    clean = {
        "orientation_flag": "pass",
        "orientation_class": "sense_sense",
        "orientation_reason": "sense join",
        "readthrough_flag": "pass",
        "readthrough_reason": "not adjacent",
        "partner_sv_flag": "pass",
        "partner_sv_kind": None,
        "partner_sv_reason": "no other SV",
    }
    assert fusion_qc.void_qc(clean, None) == clean
    voided = fusion_qc.void_qc(clean, "no canonical transcript mapping for IQCD")
    assert set(voided) == set(fusion_qc.QC_COLUMNS)
    for flag in ("orientation_flag", "readthrough_flag", "partner_sv_flag"):
        assert voided[flag] == "not_assessed"
    assert voided["orientation_class"] is None and voided["partner_sv_kind"] is None
    assert "IQCD" in voided["orientation_reason"]


def test_contested_event_has_no_screen_product_scope_or_usable_support():
    # F11R::PVRL4: one row accepted with a splice product and support, one rejected.
    accepted = _row(caller_support="4", pe_support="35")
    rejected = _row(
        annotation_problem=REJECTED,
        reconstitution_class="no_transcript_model",
        junction_mechanism="no_credible_product",
    )
    event = [accepted, rejected]
    from cfh.cohort.intron_splice_model import in_product_scope

    assert in_product_scope(event) is False  # f0c2308: True (row-level known_family)
    from cfh.cohort.intron_splice_model import (
        counts_in_family_aggregate,
        event_rejection,
        family_row_fields,
        screen_product_fields,
    )

    assert event_rejection(event) == REJECTED
    fields = screen_product_fields(event)
    assert fields["screen_predicts_product"] is None
    assert fields["spliced_product_basis"].startswith("not_assessed")
    row_fields = family_row_fields(accepted, event_rejection(event))
    assert row_fields["screen_support_status"].startswith("void")
    assert row_fields["spliced_product_basis"].startswith("not_assessed")
    # The copied row keeps its own (accepted) screen columns but never enters an aggregate.
    copied = {**accepted, **row_fields}
    assert copied["caller_support"] == "4"
    assert counts_in_family_aggregate(copied) is False
    assert counts_in_family_aggregate({**accepted, **family_row_fields(accepted, None)})
    assert screen_product_fields([accepted])["screen_predicts_product"] is True
    assert in_product_scope([accepted]) is True


def test_partially_assessed_family_is_never_an_all_or_none_call():
    from cfh.mapping.domain_intron_census import (
        CENSUS_EVERY_GENE,
        CENSUS_MIXED,
        CENSUS_NO_GENE,
        CENSUS_NONE_ASSESSED,
        CENSUS_PARTIAL,
        census_category,
    )

    # GRCh37 PF07654: nine assessed genes without an internal intron, TRDC unassessed.
    assert census_category(0, 9, 1) == CENSUS_PARTIAL
    assert census_category(5, 0, 1) == CENSUS_PARTIAL
    assert census_category(0, 9, 0) == CENSUS_NO_GENE
    assert census_category(5, 0, 0) == CENSUS_EVERY_GENE
    assert census_category(2, 3, 0) == CENSUS_MIXED
    assert census_category(0, 0, 4) == CENSUS_NONE_ASSESSED


def test_ambiguous_codon_that_could_be_a_stop_makes_the_retained_product_not_assessed():
    # The retained intron begins TAN TAA: resolving TAN -> TAA would move the stop.
    intron = "TAN" + "TAA" + "C" * 64
    windows = FakeWindows({"1": five_genome(intron), "2": three_genome()})
    product = retained_intron_product(five_model(), 160, "1", three_model(), 151, "2", windows)
    assert product.status == "not_assessed"
    assert "ambiguous codon TAN" in (product.reason or "")
    assert product.protein_length_aa is None and product.first_stop_region is None
    from cfh.mapping.intron_retention import could_be_stop

    assert could_be_stop("TAN") and could_be_stop("NGA") and could_be_stop("NNN")
    assert not could_be_stop("GNC") and not could_be_stop("TAA") and not could_be_stop("GCT")


def test_unknown_codon_that_cannot_be_a_stop_keeps_the_stop_placed():
    intron = "GNC" + "TAA" + "C" * 64
    windows = FakeWindows({"1": five_genome(intron), "2": three_genome()})
    product = retained_intron_product(five_model(), 160, "1", three_model(), 151, "2", windows)
    assert product.status == "assessed" and product.protein_length_aa == 11
    assert product.protein is not None and product.protein.endswith("X")


def test_all_n_window_gives_no_score_no_site_count_and_no_negative_rescue():
    windows = FakeWindows({"1": "N" * 600, "2": "N" * 600})
    evidence = splice_evidence(five_model(), 133, "1", three_model(), 151, "2", windows)
    assert evidence.status == "not_assessed"
    columns = evidence.columns()
    assert columns["cryptic_acceptor_rescue"] == "not_assessed"
    assert columns["cryptic_acceptors_at_or_above"] is None
    assert columns["five_prime_donor_status"] is None


def test_site_without_a_score_is_not_assessed():
    site = se._site("CAGGTANGT", "CAGGTANGT", None, None, "exon 1 donor unchanged")
    assert site.status == "not_assessed"
    ok = se._site("CAGGTAAGT", "CAGGTAAGT", 10.86, 10.86, "exon 1 donor unchanged")
    assert ok.status == "assessed"


def test_failed_candidate_fetch_is_not_a_negative_rescue():
    # One eligible cryptic acceptor; its bridge must be fetched and the fetch fails.
    rescue, detail = se._rescue(
        five_model(),
        133,
        three_model(),
        151,
        "2",
        FakeWindows({}, fail=True),
        "",
        None,
        [(8.0, 0, False)],
    )
    assert rescue == "not_assessed"
    assert detail[0] == "1 of 1 candidate acceptor(s) not assessed"
    assert any("fetch failed" in item for item in detail)


def test_product_breakpoint_status_needs_an_assessed_product():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_STOP), "2": three_genome()})
    context = EventContext(_Source(), windows, "GRCh37")  # type: ignore[arg-type]
    precise = _row(breakpoint_precision="PRECISE")
    # Out of scope: both ends are precise calls, but no product was assessed.
    columns = event_columns(context, [precise], build_products=False)
    assert columns["five_prime_breakpoint_resolution"] == "determined_precise_call"
    assert columns["spliced_breakpoint_status"] == "not_assessed"
    assert columns["retained_breakpoint_status"] == "not_assessed"
    # In scope with both products: determined.
    columns = event_columns(context, [precise], build_products=True)
    assert columns["retained_status"] == "assessed"
    assert columns["spliced_breakpoint_status"] == "determined"
    assert columns["retained_breakpoint_status"] == "determined"
    # A failed fetch leaves no retained product, so its status is not determined.
    failing = EventContext(_Source(), FakeWindows({}, fail=True), "GRCh37")  # type: ignore[arg-type]
    columns = event_columns(failing, [precise], build_products=True)
    assert columns["retained_status"] == "not_assessed"
    assert columns["retained_breakpoint_status"] == "not_assessed"
    assert columns["spliced_breakpoint_status"] == "determined"


def test_nmd_positive_product_is_not_domain_survival_in_the_headline():
    windows = FakeWindows({"1": five_genome(FIVE_INTRON_STOP), "2": three_genome()})
    context = EventContext(_Source(), windows, "GRCh37")  # type: ignore[arg-type]
    columns = event_columns(context, [_row()], build_products=True)
    assert "retained_domain_survival_evidence" in columns  # f0c2308: no NMD-aware column
    from cfh.cohort.intron_splice_model import EVENT_REJECTION_COLUMN, domain_survival_evidence

    base = {"retained_status": "assessed", "retained_any_domain_survives": True}
    assert domain_survival_evidence({**base, "retained_nmd_predicted": "yes"}) == (
        "no_likely_not_translated"
    )
    assert domain_survival_evidence({**base, "retained_nmd_predicted": None}) == "not_assessed"
    assert domain_survival_evidence({**base, "retained_nmd_predicted": "no"}) == "yes"
    assert (
        domain_survival_evidence(
            {**base, "retained_nmd_predicted": "no", "retained_any_domain_survives": False}
        )
        == "no_domain_kept"
    )
    assert domain_survival_evidence({"retained_status": "not_assessed"}) == "not_assessed"
    assert columns["retained_any_domain_survives"] is True
    assert columns["retained_domain_survival_evidence"] in (
        "yes",
        "no_likely_not_translated",
        "not_assessed",
    )
    assert columns["retained_domain_survival_evidence"] == domain_survival_evidence(columns)
    assert EVENT_REJECTION_COLUMN == "event_annotation_problem"


# ----------------------------------------------------------------------------- review round 3
# Each test below fails on 7395365 (Codex's round-3 blockers and the audit they asked for).


def test_unavailable_screen_prediction_is_not_a_domain_absence():
    from cfh.cohort.retained_sequence import spliced_sequence_status

    # MSK CASP8::CASP10: no screen 3' breakpoint, class no_transcript_model.
    no_model = _row(
        reconstitution_class="no_transcript_model", junction_mechanism="no_credible_product"
    )
    assert spliced_sequence_status(no_model)[0] == "not_assessed"
    # Even with a splice mechanism the screen had no model to classify with.
    assert spliced_sequence_status(_row(reconstitution_class="no_transcript_model"))[0] == (
        "not_assessed"
    )
    for unresolved in ("splice_site_unresolved", "frame_convention_dependent"):
        assert spliced_sequence_status(_row(reconstitution_class=unresolved))[0] == "not_assessed"
    # A measured class with a screen product is a real negative ...
    measured = _row(reconstitution_class="not_split_on_both", junction_mechanism="mid_exon_dna")
    assert spliced_sequence_status(measured)[0] == "no_chimeric_domain"
    assert spliced_sequence_status(_row(reconstitution_class="out_of_frame"))[0] == (
        "no_chimeric_domain"
    )
    # ... but not without one.
    bare = _row(reconstitution_class="not_split_on_both", junction_mechanism="no_credible_product")
    assert spliced_sequence_status(bare)[0] == "not_assessed"
    assert spliced_sequence_status(_row(reconstitution_class="gap_or_deletion")) is None


def test_missing_transcript_end_voids_qc_like_a_rejection():
    from cfh.cohort.intron_splice_model import qc_exclusion

    # PCAWG PLEKHM2::BCYRN1: the 3' transcript is non-coding.
    columns = {
        "five_prime_region": "intron",
        "three_prime_region": "no_transcript_model",
        "three_prime_location_reason": "ENST00000418539 is not protein coding",
    }
    reason = qc_exclusion(None, columns)
    assert reason is not None and reason.startswith("transcript missing")
    assert "ENST00000418539" in reason
    clean = {"orientation_flag": "pass", "orientation_class": "sense_sense"}
    clean |= {
        c: "pass" if c.endswith("_flag") else "x" for c in fusion_qc.QC_COLUMNS if c not in clean
    }
    voided = fusion_qc.void_qc(clean, reason)
    assert {voided[f] for f in ("orientation_flag", "readthrough_flag", "partner_sv_flag")} == {
        "not_assessed"
    }
    assert voided["orientation_reason"] == reason
    assert qc_exclusion("bad identity", columns) == "event rejected: bad identity"
    assert (
        qc_exclusion(None, {"five_prime_region": "intron", "three_prime_region": "coding_exon"})
        is None
    )


def _tan_five(codon: str) -> TranscriptModel:
    model = five_model()
    cds = "ATG" + codon + model.cds_sequence[6:]
    return TranscriptModel(
        gene=model.gene,
        transcript_id=model.transcript_id,
        genome_build=model.genome_build,
        strand=model.strand,
        exons=model.exons,
        cds_start=model.cds_start,
        cds_end=model.cds_end,
        cds_sequence=cds,
        domains=model.domains,
    )


def test_possible_stop_in_the_kept_five_prime_cds_is_not_a_rescue():
    from cfh.mapping.junction_translation import locate_breakpoint

    # One in-frame acceptor at the start of the 3' CDS, zero inserted bases.
    offset = locate_breakpoint(three_model(), 151).distance_to_downstream_exon_nt
    calls = {}
    for codon in ("TAN", "TAA", "TAC"):
        calls[codon] = se._rescue(
            _tan_five(codon),
            160,
            three_model(),
            151,
            "2",
            FakeWindows({}),
            "",
            None,
            [(8.0, offset, False)],
        )
    assert calls["TAC"][0] == "rescuing_acceptor_found"
    assert calls["TAA"][0] == "no_rescuing_acceptor"
    assert calls["TAN"][0] == "not_assessed"  # 7395365: rescuing_acceptor_found
    assert any("could be a stop" in item for item in calls["TAN"][1])


def test_possible_stop_in_the_fused_cds_makes_spliced_nmd_not_assessed():
    three = three_exon_model()
    for codon, expected in (("TAN", "not_assessed"), ("GCT", "assessed")):
        cds = "ATG" + codon + five_model().cds_sequence[6:30] + three.cds_sequence[30:]
        prediction = JunctionPrediction(
            "FIVE",
            "THREE3",
            "GRCh37",
            "both",
            mechanism=MECHANISM_SPLICE,
            five_prime_cds_retained=30,
            three_prime_cds_start=31,
            chimeric_cds=cds,
        )
        assert nmd.spliced_nmd(prediction, five_model(), three).status == expected


def test_acceptor_in_a_noncoding_exon_before_the_cds_is_not_a_negative_rescue():
    # Plus strand: 5' UTR exons 1 and 2, coding exon 3; the 3' break is in intron 1.
    three = TranscriptModel(
        gene="UTR3",
        transcript_id="ENST00000000009",
        genome_build="GRCh37",
        strand=1,
        exons=(TranscriptExon(1, 1, 30), TranscriptExon(2, 101, 130), TranscriptExon(3, 201, 260)),
        cds_start=201,
        cds_end=260,
        cds_sequence="ATG" + "GCA" * 18 + "TGA",
    )
    rescue, detail = se._rescue(
        five_model(), 160, three, 50, "2", FakeWindows({}), "", None, [(8.0, 10, False)]
    )
    assert rescue == "not_assessed"  # 7395365: no_rescuing_acceptor
    assert "non-coding exon before the CDS" in detail[1]


def test_no_transcript_model_screen_rows_are_not_a_negative_product_call():
    from cfh.cohort.intron_splice_model import screen_product_fields

    no_model = _row(
        reconstitution_class="no_transcript_model", junction_mechanism="no_credible_product"
    )
    # 7395365: False and "no product predicted by the screen" (a negative-looking call).
    assert screen_product_fields([no_model])["screen_predicts_product"] is None
    assert spliced_product_basis(no_model).startswith("not_assessed")
    unresolved = _row(
        reconstitution_class="splice_site_unresolved", junction_mechanism="splice_site_unresolved"
    )
    assert screen_product_fields([unresolved])["screen_predicts_product"] is False
    assert screen_product_fields([no_model, _row()])["screen_predicts_product"] is True
