"""Regression tests for the screen coverage fixes.

Each test pins one defect: rows the domain screen could not assess (gene-cluster
breakpoints, frame from a single coordinate convention, near-splice-site breaks,
retired gene symbols, the PCAWG repeat check) or labelled wrongly (RNA
splice-site joins as DNA joins).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

from cfh.cohort.domain_screen import (
    AMBIGUOUS_INCONSISTENT_NAMES,
    AMBIGUOUS_UNNAMED,
    ASSIGNED_NAMED_SITE,
    ASSIGNED_POSITIONAL,
    SCREEN_COLUMNS,
    screen_cohort,
)
from cfh.ingestion.open_fusion_sv_adapter import open_table_sv_rows
from cfh.ingestion.open_fusion_tables import SCHEMA
from cfh.mapping.gene_aliases import current_symbol, previous_symbol_map
from cfh.mapping.genome_nexus_source import GenomeNexusGeneNotFound
from cfh.mapping.junction_domain_classifier import (
    CLEAN_RECONSTITUTION,
    FRAME_CONVENTION_DEPENDENT,
    NO_TRANSCRIPT_MODEL,
    OUT_OF_FRAME,
    RECONSTITUTION_CLASSES,
    SPLICE_SITE_UNRESOLVED,
    classify_family,
)
from cfh.mapping.junction_event import (
    COVERAGE_COLUMNS,
    JUNCTION_EVIDENCE_DNA,
    JUNCTION_EVIDENCE_RNA,
    READ_SUPPORT_COLUMNS,
)
from cfh.mapping.junction_translation import (
    FRAME_IN,
    FRAME_OUT,
    MECHANISM_MID_EXON,
    MECHANISM_SPLICE,
    MECHANISM_SPLICE_SITE_UNRESOLVED,
    SPLICE_SNAP_MAX_NT,
    TranscriptDomain,
    TranscriptExon,
    TranscriptModel,
    predict_junction,
)
from cfh.mapping.transcript_models import TranscriptModelSource

BUILD = "GRCh37"
FAMILY = "PF00018"
DOMAIN = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKL"  # 30 residues, at 11-40
PROTEIN = "M" + "S" * 9 + DOMAIN + "T" * 20
_CODON = {
    "A": "GCC",
    "C": "TGC",
    "D": "GAC",
    "E": "GAG",
    "F": "TTC",
    "G": "GGC",
    "H": "CAC",
    "I": "ATC",
    "K": "AAG",
    "L": "CTG",
    "M": "ATG",
    "N": "AAC",
    "P": "CCC",
    "Q": "CAG",
    "R": "CGC",
    "S": "AGC",
    "T": "ACC",
    "V": "GTC",
    "W": "TGG",
    "Y": "TAC",
}
CDS = "".join(_CODON[residue] for residue in PROTEIN) + "TAA"  # 183 nt


# --- synthetic transcripts -------------------------------------------------------------


def _exons(first_start: int, second_start: int) -> list[tuple[int, int, int]]:
    """Two + strand coding exons: c.1-75 (residues 1-25) and c.76-183."""
    return [(1, first_start, first_start + 74), (2, second_start, second_start + 107)]


GENES = {
    # AAA spans 1,000-300,107 and so contains BBB's first exon: a gene cluster.
    "AAA": _exons(1_000, 300_000),
    "BBB": _exons(100_000, 200_000),
    # EEE's own first exon, then AAA's exon 2 at identical coordinates (UGT1A-like).
    "EEE": [(1, 50_000, 50_074), (2, 300_000, 300_107)],
    # One-exon genes far apart, for frame tests.
    "CCC": [(1, 10_000_000, 10_000_000 + len(CDS) - 1)],
    "DDD": [(1, 20_000_000, 20_000_000 + len(CDS) - 1)],
}


def _payload(gene: str) -> dict:
    return {
        "transcriptId": f"ENST_{gene}",
        "refseqMrnaId": f"NM_{gene}",
        "proteinLength": len(PROTEIN),
        "proteinId": f"ENSP_{gene}",
        "pfamDomains": [{"pfamDomainId": FAMILY, "pfamDomainStart": 11, "pfamDomainEnd": 40}],
        "exons": [
            {"exonId": f"E{rank}", "exonStart": start, "exonEnd": end, "rank": rank, "strand": 1}
            for rank, start, end in GENES[gene]
        ],
        "utrs": UTRS.get(gene, []),
    }


UTRS: dict[str, list[dict]] = {}
"""Optional annotated UTR segments per synthetic gene (default: the exons are all coding)."""


HGNC_GENE_IDS = {"MARCHF6": "ENSG00000145495", "SEPTIN6": "ENSG00000125354"}
"""HGNC's Ensembl gene IDs for current symbols the tests resolve through an alias."""


class FakeGenomeNexus:
    base_url = "https://example.invalid"
    session = None

    def __init__(self, known: dict[str, str] | None = None, gene_ids: dict[str, str] | None = None):
        # symbol -> gene layout it serves; a symbol not listed is not found.
        self.known = known if known is not None else {gene: gene for gene in GENES}
        # symbol -> the geneId its payload reports (default: the real one, else per layout).
        self.gene_ids = {**HGNC_GENE_IDS, **(gene_ids or {})}
        self.calls: list[str] = []

    def fetch_canonical_transcript(self, gene: str) -> dict:
        self.calls.append(gene)
        if gene not in self.known:
            raise GenomeNexusGeneNotFound(gene)
        gene_id = self.gene_ids.get(gene, f"ENSG_{self.known[gene]}")
        return {**_payload(self.known[gene]), "hugoSymbol": gene, "geneId": gene_id}

    def fetch_transcripts_for_gene(self, gene: str) -> list[dict]:
        return [self.fetch_canonical_transcript(gene)]


class FakeCds:
    def fetch_cds(self, transcript_id: str) -> str:
        return CDS


def _source(
    known: dict[str, str] | None = None,
    cache_dir: Path | None = None,
    gene_ids: dict[str, str] | None = None,
):
    source = TranscriptModelSource(
        BUILD,
        genome_nexus_client=FakeGenomeNexus(known, gene_ids),  # type: ignore[arg-type]
        cds_client=FakeCds(),  # type: ignore[arg-type]
        cache_dir=cache_dir,
    )
    source.prefetch_canonical = lambda genes: None  # type: ignore[method-assign]
    return source


def _row(five: str, five_pos: int, three: str, three_pos: int, **extra) -> dict:
    return {
        "Sample_Id": "S1",
        "Site1_Hugo_Symbol": five,
        "Site1_Chromosome": "1",
        "Site1_Position": five_pos,
        "Site2_Hugo_Symbol": three,
        "Site2_Chromosome": "1",
        "Site2_Position": three_pos,
        "Tumor_Split_Read_Count": 5,
        "Tumor_Paired_End_Read_Count": 2,
        "SV_Status": "SOMATIC",
        "NCBI_Build": BUILD,
        "Breakpoint_Type": "PRECISE",
        "Annotation": None,
        "Event_Info": f"Protein Fusion: {{{five}:{three}}}",
        **extra,
    }


def _screen(*rows: dict, source=None):
    return screen_cohort(pd.DataFrame(list(rows)), source or _source(), cohort="demo")


def _model(gene: str) -> TranscriptModel:
    return TranscriptModel(
        gene=gene,
        transcript_id=f"ENST_{gene}",
        genome_build=BUILD,
        strand=1,
        exons=tuple(TranscriptExon(rank, start, end) for rank, start, end in GENES[gene]),
        cds_start=min(start for _, start, _ in GENES[gene]),
        cds_end=max(end for _, _, end in GENES[gene]),
        cds_sequence=CDS,
        domains=(TranscriptDomain(FAMILY, 11, 40),),
    )


AAA_EXON1_LAST = 1_074
BBB_EXON2_FIRST = 200_000


# --- 1. gene-cluster breakpoints -------------------------------------------------------


def test_cluster_breakpoint_is_resolved_from_the_named_partner():
    """Both positions lie in AAA's locus; the row names AAA at Site1, so Site1 is AAA's."""
    rows, summary = _screen(_row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST))
    (row,) = rows
    assert row["five_prime_breakpoint"] == AAA_EXON1_LAST
    assert row["five_prime_breakpoint_assignment"] == ASSIGNED_NAMED_SITE
    assert row["three_prime_breakpoint_assignment"] == ASSIGNED_POSITIONAL
    assert row["reconstitution_class"] == CLEAN_RECONSTITUTION
    assert "ambiguous genomic breakpoints" not in (row["class_reason"] or "")
    assert summary["breakpoint_assignment_counts"] == {
        ASSIGNED_NAMED_SITE: 1,
        ASSIGNED_POSITIONAL: 1,
    }


def test_cluster_breakpoint_without_gene_names_stays_ambiguous_and_is_counted():
    row = _row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST)
    # Neither site names AAA, so position is the only evidence and it is ambiguous.
    row["Site1_Hugo_Symbol"] = None
    row["Site2_Hugo_Symbol"] = None
    rows, summary = _screen(row)
    (out,) = rows
    assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert "ambiguous genomic breakpoints" in out["class_reason"]
    assert out["five_prime_breakpoint_assignment"] == AMBIGUOUS_UNNAMED
    assert summary["breakpoint_assignment_counts"][AMBIGUOUS_UNNAMED] == 1


def test_named_site_must_lie_inside_the_named_gene_locus():
    """A name never overrides position: the named site must be inside the gene."""
    row = _row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST)
    row["Site1_Hugo_Symbol"], row["Site2_Hugo_Symbol"] = "BBB", "AAA"  # names swapped
    rows, summary = _screen(row)
    (out,) = rows
    assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert out["five_prime_breakpoint_assignment"] == AMBIGUOUS_INCONSISTENT_NAMES
    assert summary["breakpoint_assignment_counts"][AMBIGUOUS_INCONSISTENT_NAMES] == 1


def test_cluster_product_built_from_a_shared_exon_is_not_assessed():
    """EEE exon 1 + the exon EEE shares with AAA is just EEE's own isoform."""
    rows, summary = _screen(_row("EEE", 60_000, "AAA", 250_000))
    (row,) = rows
    assert row["five_prime_breakpoint_assignment"] == ASSIGNED_NAMED_SITE
    assert row["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert "shared cluster exon" in row["class_reason"]
    assert summary["class_counts"] == {NO_TRANSCRIPT_MODEL: 1}


def test_shared_exon_guard_compares_coding_overlap_not_exon_ends():
    """Copies of a shared exon need not have identical ends (STON1-GTF2A1L vs GTF2A1L).

    FFF's copy of AAA exon 2 runs 10 bases further, into FFF's 3' UTR; its coding
    part covers every base of AAA's kept exon 2, so the product is FFF's isoform.
    """
    GENES["FFF"] = [(1, 50_000, 50_074), (2, 300_000, 300_117)]
    UTRS["FFF"] = [{"type": "three_prime_UTR", "start": 300_108, "end": 300_117, "strand": 1}]
    try:
        rows, _ = _screen(_row("FFF", 60_000, "AAA", 250_000))
    finally:
        del GENES["FFF"], UTRS["FFF"]
    (row,) = rows
    assert row["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert "shared cluster exon" in row["class_reason"]


# --- 2. frame under both conventions ----------------------------------------------------


def _frame_row():
    # 5' keeps c.1-75; 3' reported at c.75, so the default convention starts the 3'
    # side at c.75 (out of frame) and the alternative at c.76 (in frame, clean).
    return _row("CCC", 10_000_000 + 74, "DDD", 20_000_000 + 74)


def test_out_of_frame_only_under_one_convention_is_not_called_out_of_frame():
    rows, summary = _screen(_frame_row())
    (row,) = rows
    assert row["translated_frame_status"] == FRAME_OUT
    assert row["alternative_convention_frame_status"] == FRAME_IN
    assert row["reconstitution_class"] == FRAME_CONVENTION_DEPENDENT
    assert row["alternative_convention_class"] == CLEAN_RECONSTITUTION
    assert "frame not called" in row["class_reason"]
    assert OUT_OF_FRAME not in summary["class_counts"]
    assert FRAME_CONVENTION_DEPENDENT in RECONSTITUTION_CLASSES


def test_out_of_frame_under_both_conventions_stays_out_of_frame():
    # 3' at c.77 (default) or c.78 (alternative): out of frame either way.
    rows, _ = _screen(_row("CCC", 10_000_000 + 74, "DDD", 20_000_000 + 76))
    (row,) = rows
    assert row["translated_frame_status"] == FRAME_OUT
    assert row["alternative_convention_frame_status"] == FRAME_OUT
    assert row["reconstitution_class"] == OUT_OF_FRAME
    assert row["alternative_convention_class"] == OUT_OF_FRAME


def test_in_frame_calls_are_unchanged_and_report_the_alternative_class():
    rows, _ = _screen(_row("CCC", 10_000_000 + 74, "DDD", 20_000_000 + 75))
    (row,) = rows
    assert row["reconstitution_class"] == CLEAN_RECONSTITUTION
    assert row["alternative_convention_class"] == OUT_OF_FRAME


# --- 3. near-splice-site snap -----------------------------------------------------------


def _intronic_five(nt: int) -> int:
    return AAA_EXON1_LAST + nt


def test_snap_moves_a_break_within_tolerance_onto_the_splice_site():
    five, three = _model("BBB"), _model("AAA")
    # BBB 5' break nt past its exon 1 donor; AAA 3' break deep in its intron 1.
    for nt in range(1, SPLICE_SNAP_MAX_NT + 1):
        position = 100_074 + nt
        unsnapped = predict_junction("BBB", position, five, "AAA", 299_000, three, BUILD)
        assert unsnapped.mechanism == MECHANISM_SPLICE_SITE_UNRESOLVED
        snapped = predict_junction(
            "BBB", position, five, "AAA", 299_000, three, BUILD, splice_snap_nt=SPLICE_SNAP_MAX_NT
        )
        assert snapped.five_prime_splice_snap_nt == nt
        assert snapped.mechanism == MECHANISM_SPLICE
        assert snapped.frame_status == FRAME_IN
        assert any(f"was {nt} nt past the exon 1 donor" in note for note in snapped.notes)


def test_snap_never_moves_a_break_beyond_the_documented_tolerance():
    five, three = _model("BBB"), _model("AAA")
    beyond = predict_junction(
        "BBB",
        100_074 + SPLICE_SNAP_MAX_NT + 1,
        five,
        "AAA",
        299_000,
        three,
        BUILD,
        splice_snap_nt=SPLICE_SNAP_MAX_NT,
    )
    assert beyond.five_prime_splice_snap_nt == 0
    assert beyond.mechanism == MECHANISM_SPLICE_SITE_UNRESOLVED
    with pytest.raises(ValueError, match="documented tolerance"):
        predict_junction(
            "BBB",
            100_075,
            five,
            "AAA",
            299_000,
            three,
            BUILD,
            splice_snap_nt=SPLICE_SNAP_MAX_NT + 1,
        )


def test_snap_on_the_three_prime_acceptor():
    five, three = _model("BBB"), _model("AAA")
    snapped = predict_junction(
        "BBB", 150_000, five, "AAA", 300_000 - 2, three, BUILD, splice_snap_nt=SPLICE_SNAP_MAX_NT
    )
    assert snapped.three_prime_splice_snap_nt == 2
    assert snapped.mechanism == MECHANISM_SPLICE


def test_screen_snaps_rna_and_imprecise_rows_and_records_it_but_not_precise_dna():
    rna = _row("BBB", 100_076, "AAA", 299_000, Junction_Evidence=JUNCTION_EVIDENCE_RNA)
    imprecise = _row("BBB", 100_076, "AAA", 299_000, Breakpoint_Type="IMPRECISE", Sample_Id="S2")
    precise = _row("BBB", 100_076, "AAA", 299_000, Sample_Id="S3")
    rows, summary = _screen(rna, imprecise, precise)
    by_sample = {row["sample_id"]: row for row in rows}
    for sample in ("S1", "S2"):
        assert by_sample[sample]["splice_site_snap"] == "default: 5' 2 nt; alternative: 5' 2 nt"
        assert by_sample[sample]["five_prime_splice_snap_nt"] == 2
        assert by_sample[sample]["reconstitution_class"] == CLEAN_RECONSTITUTION
    assert by_sample["S3"]["splice_site_snap"] == "none"
    assert by_sample["S3"]["reconstitution_class"] == SPLICE_SITE_UNRESOLVED
    assert summary["splice_site_snapped_rows"] == 2


# --- 4. RNA splice-site joins are labelled as splices -------------------------------------


def test_rna_junction_on_annotated_splice_sites_is_splice_mediated_with_the_same_call():
    five, three = _model("BBB"), _model("AAA")
    args = ("BBB", 100_074, five, "AAA", 300_000, three, BUILD)
    dna = predict_junction(*args)
    rna = predict_junction(*args, rna_junction=True)
    assert dna.mechanism == MECHANISM_MID_EXON
    assert rna.mechanism == MECHANISM_SPLICE
    # Only the label changes: same product, frame and class.
    assert rna.chimeric_cds == dna.chimeric_cds and rna.frame_status == dna.frame_status
    assert (
        classify_family(rna, five, three, FAMILY).classification
        == classify_family(dna, five, three, FAMILY).classification
        == CLEAN_RECONSTITUTION
    )


def test_rna_junction_inside_an_exon_keeps_the_dna_join_label():
    five, three = _model("BBB"), _model("AAA")
    rna = predict_junction("BBB", 100_050, five, "AAA", 300_010, three, BUILD, rna_junction=True)
    assert rna.mechanism == MECHANISM_MID_EXON


def test_open_table_rows_are_screened_as_rna_junctions(tmp_path):
    values = {column: "" for column in SCHEMA}
    values.update(
        cohort="demo",
        source_table="t",
        sample_id="S1",
        gene_5p="BBB",
        gene_3p="AAA",
        chrom_5p="1",
        pos_5p="100074",
        chrom_3p="1",
        pos_3p="300000",
        genome_build=BUILD,
        junction_reads="3",
        spanning_reads="1",
    )
    path = tmp_path / "table.tsv"
    path.write_text("\t".join(SCHEMA) + "\n" + "\t".join(values[c] for c in SCHEMA) + "\n")
    frame = open_table_sv_rows(path)
    assert frame.loc[0, "Junction_Evidence"] == JUNCTION_EVIDENCE_RNA
    rna_rows, _ = _screen(frame.iloc[0].to_dict())
    dna_rows, _ = _screen(_row("BBB", 100_074, "AAA", 300_000))
    (rna,), (dna,) = rna_rows, dna_rows
    assert rna["junction_evidence"] == JUNCTION_EVIDENCE_RNA
    assert dna["junction_evidence"] == JUNCTION_EVIDENCE_DNA
    assert rna["junction_mechanism"] == MECHANISM_SPLICE
    assert dna["junction_mechanism"] == MECHANISM_MID_EXON
    for column in ("reconstitution_class", "junction_peptide", "translated_frame_status"):
        assert rna[column] == dna[column]


def test_screen_columns_carry_the_coverage_columns():
    assert set(COVERAGE_COLUMNS) <= set(SCREEN_COLUMNS)
    assert {"five_prime_breakpoint_assignment", "three_prime_breakpoint_assignment"} <= set(
        SCREEN_COLUMNS
    )


# --- 5. retired gene symbols ------------------------------------------------------------


def test_alias_map_is_explicit_and_never_redirects_an_approved_symbol():
    mapping = previous_symbol_map()
    assert current_symbol("MARCH6") == "MARCHF6"
    assert current_symbol("SEPT6") == "SEPTIN6"
    assert current_symbol("BRAF") is None
    assert not set(mapping) & set(mapping.values())


def test_retired_symbol_resolves_under_its_current_symbol(tmp_path):
    source = _source({"MARCHF6": "AAA"}, cache_dir=tmp_path)
    resolved = source.resolve("MARCH6")
    assert resolved.transcript is not None
    assert resolved.transcript_id == "ENST_AAA"
    assert source.current_symbol("MARCH6") == "MARCHF6"
    assert "retired HGNC symbol; transcript found under MARCHF6" in resolved.note
    # The 404 for the old symbol is cached; a fresh source still resolves via the alias.
    fresh = _source({"MARCHF6": "AAA"}, cache_dir=tmp_path)
    assert fresh.resolve("MARCH6").transcript_id == "ENST_AAA"


def test_retired_symbol_resolving_under_neither_name_is_explicit_and_counted():
    source = _source({"AAA": "AAA"})
    resolved = source.resolve("MARCH6")
    assert resolved.transcript is None
    assert source.unresolved_aliases == {"MARCH6": "MARCHF6"}
    assert "retired HGNC symbol for MARCHF6" in resolved.note
    assert "not_assessed" in resolved.note
    _, summary = _screen(_row("MARCH6", 100_074, "AAA", 300_000), source=source)
    assert summary["unresolved_retired_symbols"] == {"MARCH6": "MARCHF6"}
    assert summary["events_with_unresolved_retired_symbol"] == 1


def test_symbol_that_resolves_as_given_is_never_redirected():
    client_source = _source({"SEPT6": "BBB", "SEPTIN6": "AAA"})
    assert client_source.resolve("SEPT6").transcript_id == "ENST_BBB"
    assert client_source.current_symbol("SEPT6") == "SEPT6"


def test_unknown_non_retired_symbol_is_still_reported_without_a_transcript():
    resolved = _source({}).resolve("RP11-000A0.1")
    assert resolved.transcript is None
    assert "Genome Nexus has no transcript" in resolved.note


def test_screen_uses_the_current_symbol_for_a_retired_partner():
    source = _source({"MARCHF6": "BBB", "AAA": "AAA"})
    rows, _ = _screen(_row("MARCH6", 100_074, "AAA", 300_000), source=source)
    (row,) = rows
    assert row["reconstitution_class"] == CLEAN_RECONSTITUTION
    assert "transcript found under MARCHF6" in row["transcript_notes"]


# --- 7. PCAWG repeat/segdup check -------------------------------------------------------


@pytest.fixture
def pcawg_driver():
    spec = importlib.util.spec_from_file_location(
        "pcawg_driver_coverage", Path(__file__).parents[1] / "scripts" / "pcawg_tcga_sv_screen.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _tracks(tmp_path: Path) -> tuple[Path, Path]:
    superdups, rmsk = tmp_path / "genomicSuperDups.txt.gz", tmp_path / "rmsk.txt.gz"
    segdup_fields = ["0", "chr1", "990", "1010", "dup1", "0", "+", "chr2", "5", "25"]
    segdup_fields += ["0"] * 16 + ["0.98"]
    with gzip.open(superdups, "wt") as handle:
        handle.write("\t".join(segdup_fields) + "\n")
    with gzip.open(rmsk, "wt") as handle:
        handle.write("\t".join(["0"] * 5 + ["chr2", "1990", "2010"] + ["0", "+"] + ["AluY"]))
        handle.write("\tSINE\tAlu\n")
    return superdups, rmsk


def test_pcawg_repeat_tracks_are_verified_and_missing_ones_fail(tmp_path, pcawg_driver):
    superdups, rmsk = _tracks(tmp_path)
    with pytest.raises(FileNotFoundError):
        pcawg_driver.verified_repeat_tracks(tmp_path / "missing.txt.gz", rmsk)
    with pytest.raises(ValueError, match="SHA-256"):
        pcawg_driver.verified_repeat_tracks(superdups, rmsk)
    digest = {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in (superdups, rmsk)}
    pcawg_driver.REPEAT_TRACKS = {
        "segdup": (superdups, digest[superdups]),
        "rmsk": (rmsk, digest[rmsk]),
    }
    tracks = pcawg_driver.verified_repeat_tracks(superdups, rmsk)
    hits = tracks.overlaps([("1", 1000), ("2", 2000), ("3", 5)])
    assert {key for key, found in hits.items() if found} == {("1", 1000), ("2", 2000)}


def test_pcawg_flags_stage_assesses_the_repeat_check(tmp_path, monkeypatch, pcawg_driver):
    out = tmp_path / "out"
    out.mkdir()
    monkeypatch.setattr(pcawg_driver, "OUT", out)
    monkeypatch.setattr(pcawg_driver, "WORK", tmp_path / "work")
    base = {
        "aliquot_id": "AL1",
        "sv_id": "SV1",
        "donor_unique_id": "D1",
        "pfam_family": FAMILY,
        "five_prime_gene": "AAA",
        "three_prime_gene": "BBB",
        "five_prime_chromosome": "1",
        "three_prime_chromosome": "2",
        "five_prime_breakpoint": "1000",
        "three_prime_breakpoint": "2000",
        "reconstitution_class": OUT_OF_FRAME,
        "tumor_split_reads": "",
        "breakpoint_precision": "",
    }
    clean = {**base, "sv_id": "SV2", "five_prime_breakpoint": "50000"}
    pcawg_driver.write_rows(out / "domain_screen.tsv.gz", [base, clean])
    pcawg_driver.write_rows(out / "sample_inventory.tsv", [{"donor_unique_id": "D1"}])

    class NoSequences:
        def __init__(self, *args, **kwargs):
            pass

        def region(self, *args):
            return None

    monkeypatch.setattr(pcawg_driver, "SafeSequences", NoSequences)
    monkeypatch.setattr(pcawg_driver, "prefetch_sequences", lambda *a, **k: None)
    monkeypatch.setattr(
        pcawg_driver, "paralog_flag", lambda row, seq: {"paralog_sequence_flag": "not_assessed"}
    )
    superdups, rmsk = _tracks(tmp_path)
    tracks = pcawg_driver.RepeatTracks("GRCh37", superdups, rmsk)
    pcawg_driver.flags(tracks)
    flagged = {
        row["sv_id"]: row for row in pcawg_driver.read_rows(out / "shared_family_flags.tsv.gz")
    }
    assert flagged["SV1"]["breakpoint_repeat_flag"] == "flagged"
    assert "segdup dup1" in flagged["SV1"]["breakpoint_repeat_reason"]
    assert flagged["SV2"]["breakpoint_repeat_flag"] == "flagged"  # 3' still in AluY
    summary = json.loads((out / "summary.json").read_text())
    assert "not_assessed" not in summary["flag_counts"]["breakpoint_repeat_flag"]


def test_pcawg_flags_stage_requires_its_inputs(tmp_path, monkeypatch, pcawg_driver):
    monkeypatch.setattr(pcawg_driver, "OUT", tmp_path)
    superdups, rmsk = _tracks(tmp_path)
    with pytest.raises(FileNotFoundError, match="required PCAWG input is missing"):
        pcawg_driver.flags(pcawg_driver.RepeatTracks("GRCh37", superdups, rmsk))


# --- 5b. retired symbols downstream: UniProt lookups ------------------------------------


def test_uniprot_looks_up_a_retired_symbol_under_its_current_symbol(tmp_path):
    from cfh.domain_function.uniprot import UniProtClient

    queries: list[str] = []

    def search(query: str) -> list[dict]:
        queries.append(query)
        return [
            {
                "primaryAccession": "Q9NVA2",
                "genes": [{"geneName": {"value": "SEPTIN11"}}],
                "sequence": {"value": "MAV"},
                "features": [],
            }
        ]

    # An entry written before retired symbols were mapped: looked up as SEPT11, empty.
    (tmp_path / "SEPT11.json").write_text(json.dumps({"gene": "SEPT11", "entry": None}))
    # A current symbol's old entry carries no lookup_symbol and is still valid.
    (tmp_path / "BRAF.json").write_text(json.dumps({"gene": "BRAF", "entry": None}))
    client = UniProtClient(tmp_path)
    client._search = search  # type: ignore[method-assign]
    entry = client.entry("SEPT11")
    assert entry is not None and entry.accession == "Q9NVA2"
    assert queries and 'gene_exact:"SEPTIN11"' in queries[0]
    assert json.loads((tmp_path / "SEPT11.json").read_text())["lookup_symbol"] == "SEPTIN11"
    queries.clear()
    assert client.entry("BRAF") is None and queries == []


# --- review round 1 (Codex) -----------------------------------------------------------


@pytest.fixture
def extra_genes():
    """Register synthetic gene layouts for one test."""
    added: list[str] = []

    def add(name: str, exons: list[tuple[int, int, int]]) -> None:
        GENES[name] = exons
        added.append(name)

    yield add
    for name in added:
        del GENES[name]


def test_f1a_overlap_on_another_chromosome_is_not_a_shared_exon():
    """AAA (chr1) and EEE (chr2) both have a coding exon at 300000-300107."""
    row = _row("AAA", AAA_EXON1_LAST, "EEE", 300_000)
    row["Site2_Chromosome"] = "2"
    rows, _ = _screen(row)
    (out,) = rows
    assert out["five_prime_breakpoint_assignment"] == ASSIGNED_NAMED_SITE
    assert "shared cluster exon" not in (out["class_reason"] or "")
    assert out["reconstitution_class"] == CLEAN_RECONSTITUTION


def test_f1a_overlap_on_the_opposite_strand_is_not_a_shared_exon():
    from cfh.mapping.junction_event import shared_three_prime_exon

    five, three = _model("AAA"), _model("EEE")
    prediction = predict_junction("AAA", AAA_EXON1_LAST, five, "EEE", 250_000, three, BUILD)
    assert shared_three_prime_exon(prediction, five, three, "1", "1")
    from dataclasses import replace

    flipped = replace(three, strand=-1)
    assert shared_three_prime_exon(prediction, five, flipped, "1", "1") is None


def test_f1_unknown_chromosome_with_an_overlap_is_not_assessed_never_clean():
    from cfh.mapping.junction_event import shared_three_prime_exon

    five, three = _model("EEE"), _model("AAA")
    prediction = predict_junction("EEE", 60_000, five, "AAA", 250_000, three, BUILD)
    reason = shared_three_prime_exon(prediction, five, three, None, "1")
    assert reason and "chromosome is unknown" in reason and "not assessed" in reason


def test_f1_only_the_kept_3prime_sequence_counts_and_a_divergent_path_is_kept(extra_genes):
    """The kept 3' coding run must lie entirely in 5' coding exons to be an isoform."""
    from cfh.mapping.junction_event import shared_three_prime_exon

    # HHH exon 1 (its own), exon 2 = AAA exon 2 coordinates: product from HHH exon 1 diverges.
    extra_genes("HHH", [(1, 150_000, 150_074), (2, 300_000, 300_107)])
    five, three = _model("AAA"), _model("HHH")
    diverging = predict_junction("AAA", AAA_EXON1_LAST, five, "HHH", 150_000, three, BUILD)
    assert shared_three_prime_exon(diverging, five, three, "1", "1") is None
    # Starting in the shared exon: every kept piece is AAA's -> an AAA isoform.
    shared = predict_junction("AAA", AAA_EXON1_LAST, five, "HHH", 250_000, three, BUILD)
    assert shared_three_prime_exon(shared, five, three, "1", "1")


def test_f1b_guard_runs_under_the_alternative_convention_too(extra_genes):
    extra_genes("GGG", _exons(1_000, 200_000))
    extra_genes("JJJ", _exons(199_924, 200_000))
    row = _row("GGG", AAA_EXON1_LAST, "JJJ", 199_998, Junction_Evidence=JUNCTION_EVIDENCE_RNA)
    rows, _ = _screen(row)
    (out,) = rows
    assert out["five_prime_breakpoint_assignment"] == ASSIGNED_NAMED_SITE
    # Default: the 3' side starts on JJJ exon 1's last base, so the path diverges.
    assert "shared cluster exon" not in (out["class_reason"] or "")
    # Alternative: it starts in the shared exon 2, i.e. GGG's own product.
    assert out["alternative_convention_class"] == NO_TRANSCRIPT_MODEL
    assert "shared cluster exon" in out["alternative_convention_class_reason"]
    assert out["reconstitution_class"] != FRAME_CONVENTION_DEPENDENT
    assert CLEAN_RECONSTITUTION not in (
        out["reconstitution_class"],
        out["alternative_convention_class"],
    )


@pytest.mark.parametrize(
    "extra", [{"Junction_Evidence": JUNCTION_EVIDENCE_RNA}, {"Breakpoint_Type": "IMPRECISE"}]
)
def test_f2_a_snap_under_the_alternative_convention_is_recorded_and_counted(extra):
    """3' reported 4 nt before the acceptor: only the alternative convention snaps (3 nt)."""
    rows, summary = _screen(_row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST - 4, **extra))
    (out,) = rows
    assert out["three_prime_splice_snap_nt"] == 0
    assert out["alternative_convention_three_prime_position"] == BBB_EXON2_FIRST - 3
    assert out["alternative_convention_three_prime_splice_snap_nt"] == 3
    assert out["splice_site_snap"] == "alternative: 3' 3 nt"
    assert out["alternative_convention_class"] == CLEAN_RECONSTITUTION
    assert summary["splice_site_snapped_rows"] == 1
    assert summary["splice_site_snapped_rows_default"] == 0
    assert summary["splice_site_snapped_rows_alternative"] == 1


def test_f3_alias_payload_for_another_gene_is_rejected():
    """MARCH6 404s; MARCHF6 returns AAA's transcript (AAA's gene ID): never accepted."""
    source = _source({"MARCHF6": "AAA", "BBB": "BBB"}, gene_ids={"MARCHF6": "ENSG_AAA"})
    rows, summary = _screen(_row("MARCH6", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST), source=source)
    assert all(row["reconstitution_class"] != CLEAN_RECONSTITUTION for row in rows)
    assert source.unresolved_aliases == {"MARCH6": "MARCHF6"}
    assert "not HGNC's ENSG00000145495" in source.alias_problems["MARCH6"]
    assert summary["unresolved_retired_symbols"] == {"MARCH6": "MARCHF6"}
    resolved = source.resolve("MARCH6")
    assert resolved.transcript is None and "not_assessed" in resolved.note


def test_f3_alias_payload_without_a_gene_id_is_rejected():
    source = _source({"MARCHF6": "AAA"}, gene_ids={"MARCHF6": ""})
    assert source.resolve("MARCH6").transcript is None
    assert "an unreported gene" in source.alias_problems["MARCH6"]


def test_f3_alias_strand_must_match_the_row_strand():
    source = _source({"MARCHF6": "AAA", "BBB": "BBB"})
    good = _row("MARCH6", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Open_strand_5p="+")
    bad = _row("MARCH6", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Open_strand_5p="-", Sample_Id="S2")
    rows, summary = _screen(good, bad, source=source)
    by_sample = {row["sample_id"]: row for row in rows}
    assert by_sample["S1"]["reconstitution_class"] == CLEAN_RECONSTITUTION
    assert by_sample["S2"]["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert "alias identity not verified" in by_sample["S2"]["class_reason"]
    assert summary["transcript_rejected_rows"] == 1


def _script(name: str, monkeypatch):
    scripts = Path(__file__).parents[1] / "scripts"
    monkeypatch.syspath_prepend(str(scripts))
    spec = importlib.util.spec_from_file_location(name, scripts / f"{name}.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_f4_alternative_rows_are_audited_on_the_alternative_spans(monkeypatch):
    flags = _script("screen_coverage_flag_new_rows", monkeypatch)
    audit = _script("domain_screen_pilot_clean_audit", monkeypatch)
    row = {
        "five_prime_gene": "AAA",
        "three_prime_gene": "BBB",
        "five_prime_chromosome": "1",
        "three_prime_chromosome": "2",
        "five_prime_breakpoint": "100",
        "three_prime_breakpoint": "200",
        "reconstitution_class": "frame_convention_dependent",
        "alternative_convention_class": CLEAN_RECONSTITUTION,
        "five_prime_domain_span": "1-100 kept 1-50",
        "three_prime_domain_span": "1-100 kept 91-100",
        "alternative_convention_five_prime_domain_span": "1-100 kept 1-50",
        "alternative_convention_three_prime_domain_span": "1-100 kept 92-100",
        "alignment_identity": "0.5",
        "alternative_convention_alignment_identity": "0.6",
        "junction_context_nt": "A" * 100,
        "alternative_convention_junction_context_nt": "C" * 99,
        "paralog_sequence_flag": "pass",
        "genomic_similarity_flag": "pass",
        "normal_recurrence_flag": "pass",
    }
    # Default spans keep 10 residues of the 3' domain; the judged product keeps 9.
    assert audit.audit_row(row, {}, {}, set())["strict"] is True
    judged = flags.judged_on_alternative(row)
    assert judged["reconstitution_class"] == CLEAN_RECONSTITUTION
    assert judged["junction_context_nt"] == "C" * 99
    assert judged["screen_three_prime_domain_span"] == "1-100 kept 91-100"
    verdict = audit.audit_row(judged, {}, {}, set())
    assert verdict["minor_side"] is True and verdict["strict"] is False


def test_f5_duplicate_key_groups_are_counted_in_mechanism_relabels(monkeypatch):
    compare = _script("screen_coverage_before_after", monkeypatch)
    base = {
        "sample_id": "ACH-000844",
        "five_prime_gene": "XG",
        "three_prime_gene": "CD99",
        "pfam_family": "PF12301",
        "five_prime_breakpoint": "2797360",
        "three_prime_breakpoint": "2738200",
        "reconstitution_class": "not_split_on_both",
    }
    before = [{**base, "junction_mechanism": "mid_exon_dna"} for _ in range(2)]
    after = [{**base, "junction_mechanism": "splice_mediated"} for _ in range(2)]
    unique = {**base, "sample_id": "S9"}
    before.append({**unique, "junction_mechanism": "mid_exon_dna"})
    after.append({**unique, "junction_mechanism": "splice_mediated"})
    # A mixed group cannot be paired: counted as unpaired, not dropped silently.
    mixed = {**base, "sample_id": "S8"}
    before += [{**mixed, "junction_mechanism": m} for m in ("mid_exon_dna", "splice_mediated")]
    after += [{**mixed, "junction_mechanism": "splice_mediated"} for _ in range(2)]
    result = compare.mechanism_relabels(before, after)
    assert result["mechanism_moves"] == {"mid_exon_dna -> splice_mediated": 3}
    assert result["mechanism_moves_with_class_change"] == {}
    assert result["mechanism_unpaired_rows"] == 2


def test_f1_read_through_whose_kept_5prime_exons_are_the_3prime_gene_is_not_assessed(
    extra_genes,
):
    """CHURC1-FNTB::CHURC1: the 5' read-through keeps only CHURC1's own exon 1.

    Every kept 3' piece is outside the read-through's coding exons, but every kept
    5' piece is CHURC1's exon 1, so the product is CHURC1's own isoform.
    """
    extra_genes("RRR", [(1, 1_000, 1_074), (2, 400_000, 400_107)])
    rows, _ = _screen(_row("RRR", 1_500, "AAA", 250_000))
    (out,) = rows
    assert out["five_prime_breakpoint_assignment"] == ASSIGNED_NAMED_SITE
    assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert "the product is a AAA isoform" in out["class_reason"]


def test_r2_one_base_overlap_is_not_a_shared_exon_in_either_direction(extra_genes):
    """Round 2: an isoform needs every kept coding base covered, not a touch.

    RRR exon 1 (1074-1148) shares only base 1074 with AAA exon 1 (1000-1074); 74 of
    its kept coding bases are RRR's own, so RRR::AAA is a two-gene product.
    """
    from cfh.mapping.junction_event import shared_three_prime_exon

    extra_genes("RRR", [(1, 1_074, 1_148), (2, 400_000, 400_107)])
    rows, _ = _screen(_row("RRR", 1_148, "AAA", 250_000))
    (out,) = rows
    assert out["five_prime_breakpoint_assignment"] == ASSIGNED_NAMED_SITE
    assert out["reconstitution_class"] != NO_TRANSCRIPT_MODEL
    assert "shared cluster exon" not in (out["class_reason"] or "")
    # The guard itself, in both directions: 5' kept piece vs 3' exons, and reversed.
    five, three = _model("RRR"), _model("AAA")
    prediction = predict_junction("RRR", 1_148, five, "AAA", 250_000, three, BUILD)
    assert shared_three_prime_exon(prediction, five, three, "1", "1") is None
    reverse = predict_junction("AAA", AAA_EXON1_LAST, three, "RRR", 1_074, five, BUILD)
    assert shared_three_prime_exon(reverse, three, five, "1", "1") is None


def test_r2_rejected_alias_clears_the_alternative_convention_call_too():
    """Round 2: a transcript rejected on strand leaves no clean call under either convention.

    The 3' break is reported 4 nt before BBB's acceptor, so only the alternative
    (3'-base-dropped) convention snaps onto the splice site and is clean. The 5'
    partner's alias resolves to a transcript on the wrong strand for the row.
    """
    source = _source({"MARCHF6": "AAA", "BBB": "BBB"})
    row = _row(
        "MARCH6",
        AAA_EXON1_LAST,
        "BBB",
        BBB_EXON2_FIRST - 4,
        Junction_Evidence=JUNCTION_EVIDENCE_RNA,
        Open_strand_5p="-",
    )
    rows, summary = _screen(row, source=source)
    (out,) = rows
    assert summary["transcript_rejected_rows"] == 1
    assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert "alias identity not verified" in out["class_reason"]
    assert out["alternative_convention_class"] == NO_TRANSCRIPT_MODEL
    assert "alias identity not verified" in out["alternative_convention_class_reason"]
    for column in (
        "translated_frame_status",
        "alternative_convention_frame_status",
        "alternative_convention_five_prime_domain_span",
        "alternative_convention_three_prime_domain_span",
        "alternative_convention_alignment_identity",
        "alternative_convention_junction_context_nt",
        "alternative_convention_three_prime_splice_snap_nt",
        "splice_site_snap",
    ):
        assert out[column] is None, column
    assert summary["splice_site_snapped_rows"] == 0


PCAWG_SCREEN = Path(__file__).parents[1] / "runs" / "pcawg_tcga_sv_screen_2026-11-13"


def test_r2_committed_pcawg_rejected_transcripts_have_no_clean_call_under_either_convention():
    """C2orf48::RRM2 and C10orf113::NEBL failed the gene-ID check but kept an alternative clean."""
    with gzip.open(PCAWG_SCREEN / "domain_screen.tsv.gz", "rt") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    rejected = [row for row in rows if row["annotation_problem"]]
    # The original defect first: the two named false-clean rows.
    named = {
        (row["five_prime_gene"], row["three_prime_gene"]): row
        for row in rejected
        if (row["five_prime_gene"], row["three_prime_gene"])
        in {("C2orf48", "RRM2"), ("C10orf113", "NEBL")}
    }
    assert set(named) == {("C2orf48", "RRM2"), ("C10orf113", "NEBL")}
    for row in named.values():
        assert CLEAN_RECONSTITUTION not in (
            row["reconstitution_class"],
            row["alternative_convention_class"],
        )
    # Then the contract for every rejected row.
    for row in rejected:
        assert row["assessment_status"] == "not_assessed"
        assert row["reconstitution_class"] == NO_TRANSCRIPT_MODEL
        assert row["alternative_convention_class"] == NO_TRANSCRIPT_MODEL
        assert row["annotation_problem"] in row["alternative_convention_class_reason"]


# --- review round 3 (Codex) -----------------------------------------------------------


def _segment_model(segments: list[tuple[int, int]], strand: int) -> TranscriptModel:
    exons = tuple(TranscriptExon(rank, start, end) for rank, (start, end) in enumerate(segments, 1))
    return TranscriptModel(
        gene="SEG",
        transcript_id="ENST_SEG",
        genome_build=BUILD,
        strand=strand,
        exons=exons,
        cds_start=min(start for start, _ in segments),
        cds_end=max(end for _, end in segments),
        cds_sequence="A" * sum(end - start + 1 for start, end in segments),
        domains=(),
    )


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    ("segments", "covers"),
    [
        ([(102, 131), (117, 146)], False),  # Codex: summed overlap 60, union 45
        ([(100, 129), (100, 129)], False),  # duplicate segment: summed 60, union 30
        ([(100, 129), (100, 129), (131, 159)], False),  # duplicate hides a one-base gap
        ([(100, 129), (130, 159)], True),  # adjacent segments cover
        ([(100, 129), (131, 159)], False),  # a one-base gap fails
        ([(90, 140), (120, 170)], True),  # overlapping segments that do cover
    ],
)
def test_r3_isoform_coverage_is_the_union_of_segments_not_their_sum(segments, covers, strand):
    """Round 3: kept 100-159 must lie inside the union of the other gene's coding segments."""
    from cfh.mapping.junction_event import _inside

    matched = _inside([(1, 100, 159)], _segment_model(segments, strand))
    assert (matched is not None) is covers


def test_r3_rejected_alias_row_exports_no_read_support():
    """Round 3: a wrong-strand alias row keeps no measured read support or precision."""
    source = _source({"MARCHF6": "AAA", "BBB": "BBB"})
    good = _row("MARCH6", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Open_strand_5p="+")
    bad = _row("MARCH6", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Open_strand_5p="-", Sample_Id="S2")
    rows, _ = _screen(good, bad, source=source)
    by_sample = {row["sample_id"]: row for row in rows}
    assert by_sample["S1"]["tumor_split_reads"] == 5
    assert by_sample["S1"]["tumor_paired_end_reads"] == 2
    assert by_sample["S1"]["breakpoint_precision"] == "PRECISE"
    rejected = by_sample["S2"]
    assert rejected["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    for column in READ_SUPPORT_COLUMNS:
        assert rejected[column] is None, column


def test_r3_void_blanks_read_support_already_on_a_row():
    from cfh.mapping.junction_event import void_junction_call

    row = {"tumor_split_reads": 5, "tumor_paired_end_reads": 2, "breakpoint_precision": "PRECISE"}
    void_junction_call(row, "wrong gene")
    assert all(row[column] is None for column in READ_SUPPORT_COLUMNS if column in row)
    assert "tumor_variant_count" not in row  # absent columns are not added


def _burden_row(donor: str, sv: str, pfam: str, cls: str, problem: str = "") -> dict:
    return {
        "donor_unique_id": donor,
        "aliquot_id": f"A_{donor}",
        "sv_id": sv,
        "pfam_family": pfam,
        "reconstitution_class": cls,
        "annotation_problem": problem,
    }


def test_r3_rejected_pfam_rows_are_not_donor_burden(pcawg_driver):
    """Round 3: a rejected transcript's Pfam label is neither burden nor a completed lookup."""
    rows = [
        # D1: one real shared-family SV plus a rejected one -> was 2 (flagged).
        _burden_row("D1", "SV1", "PF00001", "not_split_on_both"),
        _burden_row("D1", "SV2", "PF00002", NO_TRANSCRIPT_MODEL, "X: canonical gene ID differs"),
        # D2: only a rejected row (the ZNF763::ZNF439 shape) -> was pass, lookups complete.
        _burden_row("D2", "SV3", "PF00096", NO_TRANSCRIPT_MODEL, "ZNF763: canonical exon strand"),
        # D3: real calls only.
        _burden_row("D3", "SV4", "PF00001", "not_split_on_both"),
    ]
    burden = pcawg_driver.donor_burdens(rows)
    assert burden["D1"]["sample_shared_family_calls"] == 1
    assert burden["D1"]["sample_burden_flag"] == "not_assessed"
    assert burden["D1"]["donor_family_lookup_status"] == "not_assessed"
    assert burden["D2"]["sample_shared_family_calls"] == 0
    assert burden["D2"]["sample_burden_flag"] == "not_assessed"
    assert "family lookups complete" not in burden["D2"]["sample_burden_reason"]
    assert burden["D3"]["sample_burden_flag"] == "pass"
    assert "family lookups complete" in burden["D3"]["sample_burden_reason"]


# --- review round 4 (Codex) -----------------------------------------------------------


def _family_row(sv: str, pfam: str, problem: str = "", reason: str = "", cls: str = "") -> dict:
    return {
        "aliquot_id": "A1",
        "sv_id": sv,
        "five_prime_gene": "ZNF763",
        "three_prime_gene": "ZNF439",
        "pfam_family": pfam,
        "annotation_problem": problem,
        "reconstitution_class": cls or (NO_TRANSCRIPT_MODEL if problem else "not_split_on_both"),
        "pre_annotation_reason": reason,
    }


def test_r4_rejected_pfam_labels_are_not_shared_family_aggregates(pcawg_driver):
    """Round 4, finding 1: the screen summary and ambiguous-breakpoint counts skip rejections."""
    ambiguous = "ambiguous genomic breakpoints"
    rows = [
        _family_row("SV1", "PF01352"),
        _family_row("SV102", "PF01352", problem="ZNF763: canonical exon strand mismatch"),
        _family_row("SV3", "PF00096", reason=ambiguous, cls=NO_TRANSCRIPT_MODEL),
        _family_row("SV4", "PF00096", problem="X: gene ID differs", reason=ambiguous),
    ]
    assert pcawg_driver.shared_family_aggregates(rows) == {
        "family_rows": 2,
        "events_with_a_shared_family": 2,
        "rejected_annotation_family_rows": 2,
    }
    assert pcawg_driver.ambiguous_breakpoint_aggregates(rows) == {
        "ambiguous_breakpoint_shared_rows": 1,
        "ambiguous_breakpoint_svs": 1,
        "ambiguous_breakpoint_rejected_rows": 1,
    }


def test_r4_committed_pcawg_summary_excludes_rejected_pfam_labels():
    """Round 4, finding 1, on the committed output: 1,247/694 counted 89 rejected rows."""
    with gzip.open(PCAWG_SCREEN / "domain_screen.tsv.gz", "rt") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    summary = json.loads((PCAWG_SCREEN / "summary.json").read_text())
    known = [r for r in rows if r["pfam_family"] and not r["annotation_problem"]]
    keys = {
        (r["aliquot_id"], r["sv_id"], r["five_prime_gene"], r["three_prime_gene"]) for r in known
    }
    assert summary["screen"]["family_rows"] == len(known)
    assert summary["screen"]["events_with_a_shared_family"] == len(keys)
    assert summary["screen"]["rejected_annotation_family_rows"] == sum(
        bool(r["pfam_family"] and r["annotation_problem"]) for r in rows
    )
    report = (PCAWG_SCREEN / "REPORT.md").read_text()
    assert f"**{len(known):,} annotated shared-family rows**" in report


def test_r4_gene_id_rejected_alias_is_not_assessed_with_no_read_support():
    """Round 4, finding 2: a gene-ID rejection voids read support like a strand rejection."""
    source = _source({"MARCHF6": "AAA", "BBB": "BBB"}, gene_ids={"MARCHF6": "ENSG_AAA"})
    row = _row(
        "MARCH6",
        AAA_EXON1_LAST,
        "BBB",
        BBB_EXON2_FIRST,
        Junction_Evidence=JUNCTION_EVIDENCE_RNA,
        Tumor_Variant_Count=7,
        Normal_Variant_Count=3,
    )
    for keep in (True, False):
        rows, summary = screen_cohort(
            pd.DataFrame([row]), source, cohort="demo", keep_unshared_rows=keep
        )
        (out,) = rows  # kept even when unshared rows are omitted
        assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
        assert out["alternative_convention_class"] == NO_TRANSCRIPT_MODEL
        assert "alias identity not verified" in out["class_reason"]
        for column in READ_SUPPORT_COLUMNS:
            assert out[column] is None, column
        assert summary["family_rows"] == 0
        assert summary["transcript_rejected_rows"] == 1


@pytest.mark.parametrize("strand", ["−", "bogus", "+/-"])
def test_r4_malformed_reported_strand_is_not_assessed_never_clean(strand):
    """Round 4, finding 3: an unrecognised strand cannot verify an alias; never a clean call."""
    source = _source({"MARCHF6": "AAA", "BBB": "BBB"})
    row = _row(
        "MARCH6",
        AAA_EXON1_LAST,
        "BBB",
        BBB_EXON2_FIRST,
        Junction_Evidence=JUNCTION_EVIDENCE_RNA,
        Open_strand_5p=strand,
    )
    rows, summary = _screen(row, source=source)
    (out,) = rows
    assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert out["alternative_convention_class"] == NO_TRANSCRIPT_MODEL
    assert "is not '+' or '-'" in out["class_reason"]
    for column in READ_SUPPORT_COLUMNS:
        assert out[column] is None, column
    assert summary["transcript_rejected_rows"] == 1
    assert summary["family_rows"] == 0


def test_r4_ascii_strands_and_blank_still_behave():
    source = _source({"MARCHF6": "AAA", "BBB": "BBB"})
    rows, _ = _screen(
        _row("MARCH6", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Open_strand_5p="+"),
        _row("MARCH6", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Sample_Id="S2"),
        source=source,
    )
    assert [r["reconstitution_class"] for r in rows] == [CLEAN_RECONSTITUTION] * 2


def test_r4_passthrough_cannot_overwrite_a_screen_column():
    """Optional hardening: a passthrough would be merged last and could restore voided data."""
    source = _source({"MARCHF6": "AAA", "BBB": "BBB"})
    row = _row("MARCH6", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Open_strand_5p="-")
    row["tumor_split_reads"] = 11
    with pytest.raises(ValueError, match="tumor_split_reads"):
        screen_cohort(
            pd.DataFrame([row]), source, cohort="demo", passthrough_columns=("tumor_split_reads",)
        )


# --- review round 5 (Codex) -----------------------------------------------------------

COVERAGE_RUN = Path(__file__).parents[1] / "runs" / "screen_coverage_fixes_2026-11-30"


def test_r5_aggregates_are_tallied_after_a_caller_rejects_the_row():
    """Round 5, finding 1: mechanism/assignment summaries count only validated rows.

    PCAWG validates identity/strand per row; the summaries were computed before it.
    """
    from cfh.mapping.junction_event import void_junction_call

    def reject(row: dict) -> None:
        if row["sample_id"] == "S2":
            void_junction_call(row, "BBB: canonical gene ID ENSG_X disagrees with ENSG_Y")

    frame = pd.DataFrame(
        [
            _row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST),
            _row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Sample_Id="S2"),
        ]
    )
    rows, summary = screen_cohort(frame, _source(), cohort="demo", finalize_row=reject)
    accepted, rejected = rows
    assert rejected["annotation_problem"] and rejected["pfam_family"] == FAMILY
    assert summary["family_rows"] == 1
    assert summary["events_with_a_shared_family"] == 1
    assert summary["mechanism_counts"] == {accepted["junction_mechanism"]: 1}
    assert sum(summary["breakpoint_assignment_counts"].values()) == 2  # one row, two partners
    assert summary["class_counts"] == {CLEAN_RECONSTITUTION: 1, NO_TRANSCRIPT_MODEL: 1}
    assert summary["transcript_rejected_rows"] == 1


def test_r5_committed_pcawg_mechanism_and_assignment_summaries_are_validated():
    """Round 5, finding 1, committed output: was 1,247 rows (920 splice) and 2,494 breakends."""
    with gzip.open(PCAWG_SCREEN / "domain_screen.tsv.gz", "rt") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    screen = json.loads((PCAWG_SCREEN / "summary.json").read_text())["screen"]
    known = [r for r in rows if r["pfam_family"] and not r["annotation_problem"]]
    mechanisms: dict[str, int] = {}
    assignments: dict[str, int] = {}
    for r in known:
        mechanisms[r["junction_mechanism"]] = mechanisms.get(r["junction_mechanism"], 0) + 1
        for side in ("five_prime", "three_prime"):
            value = r[f"{side}_breakpoint_assignment"]
            assignments[value] = assignments.get(value, 0) + 1
    assert screen["mechanism_counts"] == mechanisms
    assert screen["breakpoint_assignment_counts"] == assignments
    assert sum(screen["mechanism_counts"].values()) == screen["family_rows"] == len(known)
    assert sum(screen["breakpoint_assignment_counts"].values()) == 2 * len(known)


def test_r5_before_after_counts_validated_family_rows_and_labels_retained_rows():
    """Round 5, finding 1: the 'shared-family rows' table admitted every class but one."""
    spec = importlib.util.spec_from_file_location(
        "screen_coverage_before_after",
        Path(__file__).parents[1] / "scripts" / "screen_coverage_before_after.py",
    )
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    rows = [
        {
            "reconstitution_class": "not_split_on_both",
            "pfam_family": "PF1",
            "annotation_problem": "",
        },
        {
            "reconstitution_class": NO_TRANSCRIPT_MODEL,
            "pfam_family": "PF1",
            "annotation_problem": "X",
        },
        {"reconstitution_class": NO_TRANSCRIPT_MODEL, "pfam_family": "", "annotation_problem": ""},
        {"reconstitution_class": "no_shared_family", "pfam_family": "", "annotation_problem": ""},
    ]
    assert len(module.retained(rows)) == 3
    assert module.validated_family_rows(rows) == 1
    tables = (COVERAGE_RUN / "report_tables.md").read_text()
    assert "## Class counts (shared-family rows)" not in tables
    assert "validated shared-family rows" in tables


@pytest.mark.parametrize(
    "extra",
    [
        {"annotation_problem": "X: canonical exon strand mismatch"},  # rejected, label kept
        {"pfam_family": ""},  # blank label (the gene-ID case)
        {"pfam_family": "", "annotation_problem": "Open_strand_5p is '−' (malformed)"},
    ],
)
def test_r5_rejected_or_unlabelled_rows_are_not_sample_burden(extra):
    """Round 5, finding 2: open-table sample burden counts only validated family rows."""
    from cfh.cohort.artefact_flags import sample_call_counts

    def call(three: str, **more) -> dict:
        return {
            "cohort": "TARGET",
            "sample_id": "S1",
            "five_prime_gene": "AAA",
            "three_prime_gene": three,
            "five_prime_breakpoint": 1,
            "three_prime_breakpoint": 2,
            "reconstitution_class": NO_TRANSCRIPT_MODEL if more else "not_split_on_both",
            "pfam_family": "PF1",
            "annotation_problem": "",
            **more,
        }

    assert sample_call_counts([call("BBB"), call("CCC", **extra)]) == {("TARGET", "S1"): 1}


@pytest.mark.parametrize("strand", ["−", "bogus", "+/-", "1"])
def test_r5_malformed_strand_on_a_directly_resolved_symbol_is_never_clean(strand):
    """Round 5, finding 3: strand is validated at ingestion for every row, not only aliases."""
    for column in ("Open_strand_5p", "Open_strand_3p"):
        row = _row(
            "AAA",
            AAA_EXON1_LAST,
            "BBB",
            BBB_EXON2_FIRST,
            Junction_Evidence=JUNCTION_EVIDENCE_RNA,
            Tumor_Variant_Count=7,
            **{column: strand},
        )
        for keep in (True, False):
            rows, summary = screen_cohort(
                pd.DataFrame([row]), _source(), cohort="demo", keep_unshared_rows=keep
            )
            (out,) = rows
            assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
            assert out["alternative_convention_class"] == NO_TRANSCRIPT_MODEL
            assert column in out["annotation_problem"]
            for read_column in READ_SUPPORT_COLUMNS:
                assert out[read_column] is None, read_column
            assert summary["transcript_rejected_rows"] == 1
            assert summary["family_rows"] == 0


def test_r5_ascii_and_blank_strands_on_direct_symbols_still_screen():
    rows, summary = _screen(
        _row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Open_strand_5p="+"),
        _row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Open_strand_5p=" ", Sample_Id="S2"),
        _row("AAA", AAA_EXON1_LAST, "BBB", BBB_EXON2_FIRST, Sample_Id="S3"),
    )
    assert [r["reconstitution_class"] for r in rows] == [CLEAN_RECONSTITUTION] * 3
    assert summary["transcript_rejected_rows"] == 0


def test_r5_missing_transcript_model_is_not_assessed_not_no_shared_family():
    """Round 5, finding 4: MARCH6 and MARCHF6 both 404 -> not_assessed, never a negative."""
    source = _source({"BBB": "BBB"})  # neither MARCH6 nor MARCHF6 is served
    row = _row(
        "MARCH6",
        AAA_EXON1_LAST,
        "BBB",
        BBB_EXON2_FIRST,
        Junction_Evidence=JUNCTION_EVIDENCE_RNA,
        Tumor_Variant_Count=7,
    )
    kept, kept_summary = screen_cohort(pd.DataFrame([row]), source, cohort="demo")
    (out,) = kept
    assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    assert out["alternative_convention_class"] == NO_TRANSCRIPT_MODEL
    assert "not_assessed" in out["class_reason"]
    assert not out.get("annotation_problem")  # missing, not rejected
    for column in READ_SUPPORT_COLUMNS:
        assert out[column] is None, column
    omitted, summary = screen_cohort(
        pd.DataFrame([row]), _source({"BBB": "BBB"}), cohort="demo", keep_unshared_rows=False
    )
    assert omitted == []
    for result in (kept_summary, summary):
        assert result["class_counts"] == {NO_TRANSCRIPT_MODEL: 1}
        assert result["missing_model_rows"] == 1
        assert result["transcript_rejected_rows"] == 0
        assert result["family_rows"] == 0


def test_r5_committed_coverage_report_counts_blank_strand_rows_not_cells():
    """Round 5, finding 5: 10/10/0/8 were blank strand CELLS; the rows are 5/5/0/4."""
    report = (COVERAGE_RUN / "REPORT.md").read_text()
    assert "blank: 10, 10, 0 and 8 rows" not in report
    assert "5, 5, 0 and 4 rows" in report


# --- review round 6 (Codex) -----------------------------------------------------------

SCRIPTS = Path(__file__).parents[1] / "scripts"


def _script(name: str, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    spec = importlib.util.spec_from_file_location(f"r6_{name}", SCRIPTS / f"{name}.py")
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _named(cls: str, problem: str = "", three: str = "named_site") -> dict:
    return {
        "reconstitution_class": cls,
        "pfam_family": "PF1",
        "annotation_problem": problem,
        "class_reason": problem,
        "five_prime_breakpoint_assignment": "ambiguous_inconsistent_names",
        "three_prime_breakpoint_assignment": three,
    }


def test_r6_named_site_resolution_counts_only_validated_rows(monkeypatch):
    """Round 6, finding 1: 'rows resolved by named site' counted rejected rows (796 vs 760)."""
    compare = _script("screen_coverage_before_after", monkeypatch)
    after = [
        _named("not_split_on_both"),
        _named(NO_TRANSCRIPT_MODEL, problem="X: canonical gene ID ENSG1 disagrees with ENSG2"),
    ]
    cluster = compare.defect_counts([], after)["1_cluster"]
    assert cluster["after_rows_with_a_named_site_breakpoint"] == 1
    assert cluster["partner_breakpoint_assignments"] == {
        "ambiguous_inconsistent_names": 1,
        "named_site": 1,
    }
    assert cluster["rejected_rows_with_a_named_site_breakpoint"] == 1
    assert cluster["rejected_partner_breakpoint_assignments"]["ambiguous_inconsistent_names"] == 1
    report = _script("screen_coverage_report", monkeypatch)
    assert report.cluster_breakdown(after) == {"not_split_on_both": 1}


def test_r6_committed_report_publishes_validated_breakpoint_resolution():
    """Round 6, finding 1, committed output: PCAWG 796 -> 760 resolved, 637 -> 47 contradictions."""
    with gzip.open(PCAWG_SCREEN / "domain_screen.tsv.gz", "rt") as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t")]
    retained = [r for r in rows if r["reconstitution_class"] != "no_shared_family"]
    known = [r for r in retained if r["pfam_family"] and not r["annotation_problem"]]
    sides = ("five_prime_breakpoint_assignment", "three_prime_breakpoint_assignment")
    named = sum("named_site" in (r[s] for s in sides) for r in known)
    contradictions = sum(r[s] == "ambiguous_inconsistent_names" for r in known for s in sides)
    tables = (COVERAGE_RUN / "report_tables.md").read_text()
    resolved = next(x for x in tables.splitlines() if "rows resolved by named site" in x)
    contradict = next(x for x in tables.splitlines() if "names contradict positions" in x)
    assert "validated" in resolved and resolved.rstrip(" |").endswith(f"{named:,}")
    assert "validated" in contradict and contradict.rstrip(" |").endswith(f"{contradictions:,}")
    assert "pre-validation audit" in tables


def _changed(cls: str, problem: str = "", before: str = "not_split_on_both") -> dict:
    return {
        "sample_id": "S1",
        "five_prime_gene": "AAA",
        "three_prime_gene": "BBB",
        "pfam_family": "PF1",
        "five_prime_breakpoint": "100",
        "three_prime_breakpoint": "200",
        "reconstitution_class": cls,
        "alternative_convention_class": cls,
        "annotation_problem": problem,
        "before_class": before,
    }


def test_r6_rejected_duplicate_is_never_an_assessed_recovered_row(monkeypatch):
    """Round 6, finding 2: a rejected duplicate inherited the clean row's recovery reason."""
    flags = _script("screen_coverage_flag_new_rows", monkeypatch)
    clean = _changed(CLEAN_RECONSTITUTION)
    rejected = _changed(NO_TRANSCRIPT_MODEL, problem="BBB: strand mismatch")
    screen = [{k: v for k, v in row.items() if k != "before_class"} for row in (clean, rejected)]
    selected = flags.select_rows("TARGET", screen, [clean, rejected])
    assert len(selected) == 2  # whole sample selected for burden
    reasons = [row[flags.REASON] for row in selected]
    assert reasons == ["new_translated_class", None]
    assert flags.recovered(rejected) is None
    assert flags.recovered({**rejected, "annotation_problem": ""}) is None  # no model either
    # Only one changed row was recovered, so only one screen row may be matched.
    twice = flags.select_rows("TARGET", screen + screen[:1], [clean])
    assert [row[flags.REASON] for row in twice] == ["new_translated_class", None, None]


def test_r6_assessed_aggregate_admits_only_reason_carrying_rows(monkeypatch):
    flags = _script("screen_coverage_flag_new_rows", monkeypatch)
    monkeypatch.setattr(
        flags,
        "audit_row",
        lambda row, *_: {
            "readthrough": False,
            "minor_side": None,
            "flags_pass": True,
            "strict": True,
        },
    )
    rows = [
        {**_changed(CLEAN_RECONSTITUTION), flags.REASON: "new_translated_class"},
        {**_changed(NO_TRANSCRIPT_MODEL, problem="x"), flags.REASON: None},
    ]
    assessed = flags.assessed_rows(rows)
    assert [(r["assessment_reason"], r["judged_class"]) for r in assessed] == [
        ("new_translated_class", CLEAN_RECONSTITUTION)
    ]
    assert flags.REASON not in assessed[0]


OPEN_SUPPORT = {"Open_ffpm": "1.25", "Open_fi_validated": "True"}


def _open_row(five: str, **extra) -> dict:
    return _row(
        five,
        AAA_EXON1_LAST,
        "BBB",
        BBB_EXON2_FIRST,
        Junction_Evidence=JUNCTION_EVIDENCE_RNA,
        Tumor_Split_Read_Count=7,
        Tumor_Paired_End_Read_Count=3,
        Open_source_table="STAR-Fusion.tsv.gz",
        Open_splice_type="ONLY_REF_SPLICE",
        **OPEN_SUPPORT,
        **extra,
    )


@pytest.mark.parametrize(
    "case",
    ["malformed_strand", "missing_model"],
)
def test_r6_voided_open_rows_keep_no_normalized_support(case):
    """Round 6, finding 3: Open_ffpm (and fi_validated) survived the void via passthrough."""
    from cfh.ingestion.open_fusion_sv_adapter import OPEN_PASSTHROUGH_COLUMNS

    if case == "malformed_strand":
        row, source = _open_row("AAA", Open_strand_5p="bogus"), _source()
    else:
        row, source = _open_row("MARCH6"), _source({"BBB": "BBB"})
    rows, _ = screen_cohort(
        pd.DataFrame([row]),
        source,
        cohort="demo",
        passthrough_columns=OPEN_PASSTHROUGH_COLUMNS,
        keep_unshared_rows=True,
    )
    (out,) = rows
    assert out["reconstitution_class"] == NO_TRANSCRIPT_MODEL
    for column in (*READ_SUPPORT_COLUMNS, *OPEN_SUPPORT):
        assert out[column] is None, column
    # Provenance is kept: it says what was reported, not what supports it.
    assert out["Open_source_table"] == "STAR-Fusion.tsv.gz"
    assert out["Open_splice_type"] == "ONLY_REF_SPLICE"


def test_r6_assessed_open_row_keeps_its_support():
    from cfh.ingestion.open_fusion_sv_adapter import OPEN_PASSTHROUGH_COLUMNS

    rows, _ = screen_cohort(
        pd.DataFrame([_open_row("AAA", Open_strand_5p="+")]),
        _source(),
        cohort="demo",
        passthrough_columns=OPEN_PASSTHROUGH_COLUMNS,
    )
    (out,) = rows
    assert out["reconstitution_class"] == CLEAN_RECONSTITUTION
    assert out["Open_ffpm"] == "1.25" and out["tumor_split_reads"] == 7


def test_r6_pcawg_void_blanks_sv_support_passthrough():
    """Round 6, finding 3 audit: PCAWG's pe_support/caller_support on a rejected row."""
    from cfh.mapping.junction_event import void_junction_call

    row = {"pe_support": "12", "caller_support": "3", "svmethod": "SNOWMAN_DELLY", "sv_id": "SV1"}
    void_junction_call(row, "X: canonical exon strand mismatch")
    assert row["pe_support"] is None and row["caller_support"] is None
    assert row["svmethod"] == "SNOWMAN_DELLY" and row["sv_id"] == "SV1"


def test_r6_committed_pcawg_rejected_rows_carry_no_sv_support():
    with gzip.open(PCAWG_SCREEN / "domain_screen.tsv.gz", "rt") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    rejected = [r for r in rows if r["annotation_problem"]]
    assert rejected
    assert not any(r["pe_support"] or r["caller_support"] for r in rejected)
    assert all(r["pe_support"] for r in rows if not r["annotation_problem"])


# --- review round 7 (Codex) -----------------------------------------------------------


@pytest.mark.parametrize(
    ("payload", "state", "pfam"),
    [
        (
            {"pfamDomains": [{"pfamDomainId": "PF00001"}, {"pfamDomainId": "PF00002"}]},
            "known",
            {"PF00001", "PF00002"},
        ),
        ({"geneId": "ENSG1"}, "missing_pfam_field", None),
        ({"pfamDomains": [{}]}, "incomplete_entry", None),
        ({"pfamDomains": [{"pfamDomainId": "PF00001"}, {}]}, "incomplete_entry", None),
        ({"pfamDomains": []}, "empty_list", None),
        ({"pfamDomains": {"pfamDomainId": "PF00001"}}, "pfam_field_not_a_list", None),
        ([], "not_a_record", None),
    ],
)
def test_r7_only_a_well_formed_pfam_record_is_evidence(monkeypatch, payload, state, pfam):
    """Round 7: an incomplete or empty record was read as 'no Pfam' (cannot share)."""
    bound = _script("screen_coverage_blind_spot_bound", monkeypatch)
    assert bound.pfam_record(payload) == (state, pfam)


def test_r7_cross_cache_lookup_skips_unknown_records(monkeypatch, tmp_path):
    """Round 7: DPCR1 = {'pfamDomains': [{}]} returned set() and stopped the search."""
    bound = _script("screen_coverage_blind_spot_bound", monkeypatch)
    first, second = tmp_path / "a", tmp_path / "b"
    first.mkdir()
    second.mkdir()
    monkeypatch.setattr(bound, "CROSS_CACHES", (first, second))
    # Absent everywhere -> unknown.
    assert bound.cross_cache_pfam("DPCR1", "MUCL3")[0] is None
    # Incomplete in the first cache, absent elsewhere -> unknown, not set().
    (first / "DPCR1.json").write_text(json.dumps({"pfamDomains": [{}]}))
    pfam, where, examined = bound.cross_cache_pfam("DPCR1", "MUCL3")
    assert pfam is None and where is None
    assert examined == [f"{first}/DPCR1.json: incomplete_entry"]
    # Empty list and omitted field are unknown too; the search keeps going.
    (first / "MUCL3.json").write_text(json.dumps({"pfamDomains": []}))
    (second / "DPCR1.json").write_text(json.dumps({"geneId": "ENSG1"}))
    (second / "MUCL3.json").write_text(json.dumps({"pfamDomains": [{"pfamDomainId": "PF00009"}]}))
    pfam, where, examined = bound.cross_cache_pfam("DPCR1", "MUCL3")
    assert pfam == {"PF00009"} and where == f"{second}/MUCL3.json"
    assert [line.rsplit(": ", 1)[1] for line in examined] == [
        "incomplete_entry",
        "empty_list",
        "missing_pfam_field",
    ]


def test_r7_committed_bound_never_cites_an_unusable_record():
    bound = json.loads((COVERAGE_RUN / "blind_spot_bound.json").read_text())
    for cohort, result in bound.items():
        if cohort == "cross_caches":
            continue
        for gene, source in result["blind_spot"]["retired_pfam_source"].items():
            assert source["pfam"] is None or source["pfam"], (cohort, gene)
            assert "unusable_records" in source


# --- review round 8 (Codex) -----------------------------------------------------------


@pytest.mark.parametrize(
    "accession", [" ", "Kinase", "PF1", "pf00041", "PF000410", "PB00041", "PF０００４１", ""]
)
def test_r8_a_non_pfam_accession_is_not_evidence(monkeypatch, accession):
    """Round 8: any non-empty string counted as an accession."""
    bound = _script("screen_coverage_blind_spot_bound", monkeypatch)
    payload = {"pfamDomains": [{"pfamDomainId": "PF00041"}, {"pfamDomainId": accession}]}
    assert bound.pfam_record(payload) == ("invalid_accession", None)


@pytest.mark.parametrize(
    ("first_content", "state"),
    [
        (json.dumps({"pfamDomains": [{"pfamDomainId": " "}]}), "invalid_accession"),
        (json.dumps({"pfamDomains": [{"pfamDomainId": "Kinase"}]}), "invalid_accession"),
        ("", "unreadable"),
        ("{not json", "unreadable"),
        pytest.param("1" * 5000, "unreadable", id="integer-conversion-limit"),
        pytest.param("[" * 20000 + "]" * 20000, "unreadable", id="recursion-limit"),
    ],
)
def test_r8_unusable_first_cache_record_falls_through_to_a_valid_one(
    monkeypatch, tmp_path, first_content, state
):
    """Round 8: a whitespace accession stopped the search; a zero-byte file raised."""
    bound = _script("screen_coverage_blind_spot_bound", monkeypatch)
    first, second = tmp_path / "a", tmp_path / "b"
    first.mkdir()
    second.mkdir()
    monkeypatch.setattr(bound, "CROSS_CACHES", (first, second))
    (first / "DPCR1.json").write_text(first_content)
    (second / "DPCR1.json").write_text(json.dumps({"pfamDomains": [{"pfamDomainId": "PF00041"}]}))
    pfam, where, examined = bound.cross_cache_pfam("DPCR1", "MUCL3")
    assert pfam == {"PF00041"} and where == f"{second}/DPCR1.json"
    assert examined == [f"{first}/DPCR1.json: {state}"]
