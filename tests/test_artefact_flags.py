import csv
import gzip
import json
import random

import pytest

from cfh.cohort.artefact_flags import (
    FLAG_COLUMNS,
    FLAGGED,
    NOT_APPLICABLE,
    NOT_ASSESSED,
    PARALOG_CACHE_PREFIX,
    PASS,
    EnsemblReleaseFiles,
    EnsemblSequenceSource,
    ParalogLookup,
    RepeatTracks,
    TwoBitReference,
    annotate_rows,
    best_single_sequence_match,
    breakpoint_similarity,
    breakpoint_windows,
    chromosome_name,
    explaining_min_score,
    genomic_flags,
    junction_key,
    local_align,
    normal_flag,
    paralog_flag,
    parse_homology_response,
    prefetch_sequences,
    reverse_complement,
    sample_call_counts,
    target_scores,
    tcga_gtex_index,
)
from cfh.ingestion.open_fusion_tables import SCHEMA


def _random_dna(length, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _mutate(sequence, every):
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return "".join(swap[b] if i % every == every - 1 else b for i, b in enumerate(sequence))


# --- alignment ----------------------------------------------------------------------


def test_local_align_identical_mismatched_gapped_and_unrelated():
    a = _random_dna(200, 1)
    same = local_align(a, a)
    assert (same.identity, same.columns, same.query_span) == (1.0, 200, 200)

    mismatched = local_align(a, _mutate(a, 10))
    assert mismatched.columns >= 190 and mismatched.identity == pytest.approx(0.9, abs=0.01)

    gapped = local_align(a, a[:100] + "TTT" + a[100:])
    assert gapped.matches == 200 and gapped.columns == 203

    unrelated = local_align(_random_dna(200, 2), _random_dna(200, 3))
    assert unrelated.columns < 60


def test_local_align_embeds_query_in_longer_target_and_never_matches_n():
    query = _random_dna(100, 4)
    target = _random_dna(500, 5) + query + _random_dna(500, 6)
    hit = local_align(query, target)
    assert (hit.identity, hit.query_span) == (1.0, 100)
    assert local_align("NNNNNNNN", "NNNNNNNN").score == 0
    assert local_align("", "ACGT").columns == 0


def test_reverse_complement_and_chromosome_names():
    assert reverse_complement("AACGTn") == "nACGTT"
    assert chromosome_name("chr7") == "7" and chromosome_name("X") == "X"
    assert chromosome_name("chrM") == "MT" and chromosome_name("") is None


def test_single_sequence_explains_a_window_only_when_it_covers_it():
    five, three = _random_dna(400, 7), _random_dna(400, 8)
    chimera = five[:200] + three[200:]
    window = chimera[150:250]
    match = best_single_sequence_match(window, {"five": five, "three": three})
    assert match is not None and not match.explains
    assert match.coverage == pytest.approx(0.5, abs=0.05)

    paralog = five[:200] + _mutate(three[200:], 25)  # three's 3' half, 96% identical
    explained = best_single_sequence_match(
        window, {"five": five, "three": three, "paralog": paralog}
    )
    assert explained is not None and explained.explains and explained.target == "paralog"


def test_batched_target_scores_match_single_alignments_and_respect_spacers(monkeypatch):
    import cfh.cohort.artefact_flags as flags

    query = _random_dna(100, 20)
    targets = {f"t{i}": _random_dna(300 + 37 * i, 30 + i) for i in range(6)}
    targets["half"] = _random_dna(200, 40) + query[:50]
    targets["tail"] = query[50:] + _random_dna(200, 41)  # next to "half" when joined
    monkeypatch.setattr(flags, "CHUNK_BASES", 900)  # force several chunks
    scores = flags.target_scores(query, targets)
    assert scores == {name: local_align(query, seq).score for name, seq in targets.items()}
    assert scores["half"] == 50 and scores["tail"] == 50  # no alignment bridges the two
    assert best_single_sequence_match("AAAA", {"t": "CCCC"}) is None


def test_breakpoint_similarity_reports_orientation():
    a = _random_dna(301, 9)
    assert breakpoint_similarity(a, a, 150).high
    opposite = breakpoint_similarity(a, reverse_complement(a), 150)
    assert opposite.high and opposite.orientation == "opposite_strand"
    assert not breakpoint_similarity(a, _random_dna(301, 10), 150).high
    short = a[:90]
    assert not breakpoint_similarity(short, short, 150).high  # < 100 aligned bp


# --- repeat tracks -----------------------------------------------------------------


def _gz(path, rows):
    with gzip.open(path, "wt", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows(rows)
    return path


def _segdup(chrom, start, end):
    row = ["0", chrom, str(start), str(end), "chr9:1", "0", "+", "chr9", "100", "200"]
    row += ["0"] * 16 + ["0.987"] + ["0"] * 3
    return row


def _rmsk(chrom, start, end, name="AluY", klass="SINE", family="Alu"):
    return ["0", "0", "0", "0", "0", chrom, str(start), str(end), "0", "+", name, klass, family]


def test_repeat_tracks_use_zero_based_half_open_intervals(tmp_path):
    tracks = RepeatTracks(
        "GRCh38",
        _gz(tmp_path / "s.gz", [_segdup("chr1", 100, 200)]),
        _gz(tmp_path / "r.gz", [_rmsk("chr2", 10, 20)]),
    )
    hits = tracks.overlaps([("chr1", 100), ("1", 101), ("chr1", 200), ("chr1", 201), ("2", 15)])
    assert ("1", 100) not in hits
    assert [h.track for h in hits[("1", 101)]] == ["segdup"]
    assert "fracMatch=0.987" in hits[("1", 200)][0].detail
    assert ("1", 201) not in hits
    assert hits[("2", 15)][0].name == "AluY" and hits[("2", 15)][0].detail == "SINE/Alu"


def test_repeat_tracks_report_each_record_once_for_a_repeated_position(tmp_path):
    tracks = RepeatTracks(
        "GRCh38",
        _gz(tmp_path / "s.gz", [_segdup("chr1", 100, 200)]),
        _gz(tmp_path / "r.gz", [_rmsk("chr1", 150, 160)]),
    )
    hits = tracks.overlaps([("chr1", 155), ("1", 155), ("chr1", 155)])
    assert [h.track for h in hits[("1", 155)]] == ["segdup", "rmsk"]


# --- fakes -------------------------------------------------------------------------


class FakeSequences:
    def __init__(self, genome_build="GRCh38", regions=None, cds=None, paralogs=None):
        self.genome_build = genome_build
        self.regions = regions or {}
        self.cds = cds or {}
        self.paralogs = paralogs or {}
        self.region_calls = []

    def region(self, chromosome, start, end):
        self.region_calls.append((chromosome, start, end))
        base = self.regions.get(chromosome)
        return base[start - 1 : end] if base else None

    def paralog_lookup(self, gene, transcript_id=None):
        """``paralogs[gene] = None`` simulates a failed lookup."""
        found = self.paralogs.get(gene, {})
        if found is None:
            return ParalogLookup({}, False, (f"lookup for {gene} failed",))
        return ParalogLookup(found, True)

    def paralog_cds(self, gene, transcript_id=None):  # the pre-completeness interface
        return self.paralogs.get(gene) or {}

    def transcript_cds(self, transcript_id):
        return self.cds.get(transcript_id)


def _row(**overrides):
    row = {
        "cohort": "TARGET",
        "sample_id": "S1",
        "genome_build": "GRCh38",
        "reconstitution_class": "clean_reconstitution",
        "pfam_family": "PF00001",
        "five_prime_gene": "AAA",
        "three_prime_gene": "BBB",
        "five_prime_chromosome": "chr1",
        "three_prime_chromosome": "chr2",
        "five_prime_breakpoint": 1000,
        "three_prime_breakpoint": 2000,
        "five_prime_ensembl_transcript": "ENST_A",
        "three_prime_ensembl_transcript": "ENST_B",
        "junction_context_nt": None,
        "tumor_split_reads": 5,
        "tumor_paired_end_reads": 2,
        "breakpoint_precision": None,
        "Open_source_table": "STAR-Fusion.v1.10.0.TARGETdb.tsv.gz",
        "Open_tissue_class": "tumor",
    }
    row.update(overrides)
    return row


# --- paralog flag -------------------------------------------------------------------


def test_paralog_flag_is_not_assessed_without_a_fused_cds():
    out = paralog_flag(_row(reconstitution_class="splice_site_unresolved"), FakeSequences())
    assert out["paralog_sequence_flag"] == NOT_ASSESSED
    assert "splice_site_unresolved" in out["paralog_sequence_reason"]


def test_paralog_flag_passes_a_true_chimera_and_flags_a_paralog_explained_one():
    five, three = _random_dna(400, 11), _random_dna(400, 12)
    window = (five[:200] + three[200:])[150:250]
    sequences = FakeSequences(cds={"ENST_A": five, "ENST_B": three})
    out = paralog_flag(_row(junction_context_nt=window), sequences)
    assert out["paralog_sequence_flag"] == PASS
    assert "best single sequence (2 tested)" in out["paralog_sequence_reason"]

    sequences.paralogs = {"BBB": {"BBB:paralog:ENSG_P": five[:200] + three[200:]}}
    flagged = paralog_flag(_row(junction_context_nt=window), sequences)
    assert flagged["paralog_sequence_flag"] == FLAGGED
    assert flagged["paralog_best_target"] == "BBB:paralog:ENSG_P"
    assert flagged["paralog_best_identity"] == 1.0


def test_paralog_flag_is_not_assessed_when_no_sequence_is_available():
    out = paralog_flag(_row(junction_context_nt="ACGT" * 25), FakeSequences())
    assert out["paralog_sequence_flag"] == NOT_ASSESSED


# --- genomic flags -----------------------------------------------------------------


def _genome(similar):
    one = _random_dna(4000, 13)
    two = _random_dna(4000, 14)
    if similar:
        two = two[:1849] + one[849:1150] + two[2150:]  # bases 850-1150 copied to 1850-2150
    return {"1": one, "2": two}


def test_genomic_flags_report_similarity_and_both_windows():
    out = genomic_flags(_row(), FakeSequences(regions=_genome(True)), {}, 1)
    assert out["genomic_similarity_flag"] == FLAGGED
    assert out["genomic_identity_150"] == 1.0 and out["genomic_aligned_length_150"] >= 290
    assert out["genomic_aligned_length_500"] >= 290
    assert out["breakpoint_repeat_flag"] == PASS
    assert out["sample_burden_flag"] == PASS and out["read_evidence_flag"] == PASS

    clean = genomic_flags(_row(), FakeSequences(regions=_genome(False)), {}, 1)
    assert clean["genomic_similarity_flag"] == PASS
    assert clean["genomic_aligned_length_500"] < 100


def test_genomic_flags_never_pass_silently_without_repeat_tracks_or_sequence():
    out = genomic_flags(
        _row(), FakeSequences(regions=_genome(False)), None, 1, "no tracks for this build"
    )
    assert out["breakpoint_repeat_flag"] == NOT_ASSESSED
    assert out["breakpoint_repeat_reason"] == "no tracks for this build"
    assert out["genomic_similarity_flag"] == NOT_ASSESSED

    missing = genomic_flags(_row(three_prime_chromosome=None), FakeSequences(), {}, 1)
    assert missing["genomic_similarity_flag"] == NOT_ASSESSED
    assert "missing" in missing["genomic_similarity_reason"]


def test_genomic_flags_sample_burden_repeats_and_read_evidence():
    from cfh.cohort.artefact_flags import TrackHit

    hits = {("1", 1000): [TrackHit("segdup", "chr9:1", "other=chr9:101-200 fracMatch=0.990")]}
    out = genomic_flags(
        _row(tumor_split_reads=0, breakpoint_precision="IMPRECISE"),
        FakeSequences(regions=_genome(False)),
        hits,
        3,
    )
    assert out["genomic_similarity_flag"] == FLAGGED
    assert (
        out["breakpoint_repeat_flag"] == FLAGGED
        and "5' in segdup" in out["breakpoint_repeat_reason"]
    )
    assert out["sample_burden_flag"] == FLAGGED and out["sample_shared_family_calls"] == 3
    assert out["read_evidence_flag"] == FLAGGED
    assert "0 split/junction reads (2 pairs)" in out["read_evidence_reason"]
    assert "imprecise" in out["genomic_similarity_reason"]


def test_sample_call_counts_count_distinct_shared_family_events():
    rows = [
        _row(),
        _row(pfam_family="PF2"),  # same event, second family
        _row(three_prime_gene="CCC"),
        _row(reconstitution_class="no_shared_family", three_prime_gene="DDD"),
        _row(sample_id="S2"),
    ]
    assert sample_call_counts(rows) == {("TARGET", "S1"): 2, ("TARGET", "S2"): 1}


# --- normal recurrence ---------------------------------------------------------------


def _tcga_table(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(SCHEMA)
        for values in rows:
            row = {column: "" for column in SCHEMA}
            row.update(values)
            row.setdefault("annotation_flags", "{}")
            writer.writerow([row[column] for column in SCHEMA])
    return path


def _tcga_row(sample, tissue_class, gene_5p="AAA", gene_3p="BBB", pos_5p="1000", label=""):
    return {
        "sample_id": sample,
        "tissue_class": tissue_class,
        "gene_5p": gene_5p,
        "gene_3p": gene_3p,
        "chrom_5p": "chr1",
        "pos_5p": pos_5p,
        "chrom_3p": "chr2",
        "pos_3p": "2000",
        "annotation_flags": json.dumps({"tissue_subtype": label}),
    }


def test_normal_recurrence_counts_exact_normal_junctions_only(tmp_path):
    table = _tcga_table(
        tmp_path / "tcga.tsv",
        [
            _tcga_row("GTEX-1-A", "normal", label="Whole Blood"),
            _tcga_row("GTEX-2-A", "cell_line", label="Cells - EBV-transformed lymphocytes"),
            _tcga_row("GTEX-3-A", "normal", gene_3p="BBB-AS1"),
            _tcga_row("GTEX-4-A", "normal", pos_5p="1001"),
            _tcga_row("LUSC-1-TP", "tumor"),
            _tcga_row("S1", "normal"),  # the candidate's own sample
        ],
    )
    key = ("1", 1000, "2", 2000)
    exact, pairs = tcga_gtex_index(table, {key}, {("AAA", "BBB")})
    out = normal_flag(_row(), key, None, exact, pairs)
    assert out["normal_recurrence_flag"] == FLAGGED
    assert out["normal_exact_junction_samples"] == 1
    assert out["cell_line_exact_junction_samples"] == 1
    assert "Whole Blood x1" in out["normal_recurrence_reason"]
    assert "other gene symbols AAA::BBB-AS1 (not counted)" in out["normal_recurrence_reason"]
    assert out["normal_gene_pair_samples"] == 3

    only_cells = tcga_gtex_index(
        _tcga_table(tmp_path / "cells.tsv", [_tcga_row("GTEX-2-A", "cell_line")]), {key}, set()
    )
    assert normal_flag(_row(), key, None, *only_cells)["normal_recurrence_flag"] == PASS


def test_normal_recurrence_flags_a_call_from_a_normal_sample_and_reports_missing_keys():
    own = _row(Open_source_table="TCGA_n_GTEx.STAR-Fusion.v1.7.fusion_preds.tsv.gz")
    own["Open_tissue_class"] = "normal"
    assert normal_flag(own, ("1", 1, "2", 2), None, {}, {})["normal_recurrence_flag"] == FLAGGED
    missing = normal_flag(_row(), None, "no liftover", {}, {})
    assert missing["normal_recurrence_flag"] == NOT_ASSESSED
    assert "no liftover" in missing["normal_recurrence_reason"]


def test_junction_key_uses_grch38_directly_and_lifts_grch37():
    assert junction_key(_row(), None) == (("1", 1000, "2", 2000), None)
    old = _row(genome_build="GRCh37", five_prime_chromosome="1", three_prime_chromosome="2")
    key, note = junction_key(old, lambda chrom, pos: (chrom, pos + 10))
    assert key == ("1", 1010, "2", 2010) and "lifted" in note
    assert junction_key(old, lambda chrom, pos: None)[0] is None
    assert junction_key(old, None)[0] is None


# --- end to end ----------------------------------------------------------------------


def test_annotate_rows_fills_every_column_and_marks_unshared_rows(tmp_path):
    table = _tcga_table(tmp_path / "tcga.tsv", [_tcga_row("GTEX-1-A", "normal")])
    rows = [
        _row(),
        _row(reconstitution_class="no_shared_family", three_prime_gene="ZZZ"),
    ]
    annotated = annotate_rows(
        rows,
        sequences={"GRCh38": FakeSequences(regions=_genome(False))},
        repeat_tracks={"GRCh38": None},
        repeat_unavailable={"GRCh38": "tracks not downloaded"},
        tcga_gtex_table=table,
    )
    assert all(set(FLAG_COLUMNS) <= set(row) for row in annotated)
    assert annotated[0]["normal_recurrence_flag"] == FLAGGED
    assert annotated[0]["paralog_sequence_flag"] == NOT_ASSESSED
    assert annotated[0]["breakpoint_repeat_reason"] == "tracks not downloaded"
    assert annotated[1]["genomic_similarity_flag"] == NOT_APPLICABLE
    assert annotated[1]["normal_recurrence_flag"] == NOT_APPLICABLE


def test_breakpoint_windows_slice_the_widest_window_around_the_breakpoint():
    genome = "".join("ACGT"[(i * 7) % 4] for i in range(5000))
    sequences = FakeSequences(regions={"1": genome})
    windows = breakpoint_windows(sequences, "1", 2000)
    assert sequences.region_calls == [("1", 1500, 2500)]
    assert windows[500] == genome[1499:2500]
    assert windows[150] == genome[1849:2150]
    assert len(windows[150]) == 301 and windows[150][150] == genome[1999]

    clipped = breakpoint_windows(sequences, "1", 100)
    assert clipped[150] == genome[0:250] and clipped[500] == genome[0:600]
    assert breakpoint_windows(FakeSequences(), "1", 100) == {150: None, 500: None}


def test_untranslated_rows_are_not_applicable_but_count_toward_sample_burden(tmp_path):
    table = _tcga_table(tmp_path / "tcga.tsv", [])
    sequences = FakeSequences(regions=_genome(False))
    rows = [
        _row(),
        _row(reconstitution_class="no_transcript_model", three_prime_gene="CCC"),
    ]
    annotated = annotate_rows(
        rows,
        sequences={"GRCh38": sequences},
        repeat_tracks={"GRCh38": None},
        repeat_unavailable={"GRCh38": "tracks not downloaded"},
        tcga_gtex_table=table,
        prefetch_workers=1,
    )
    untranslated = annotated[1]
    for flag in (
        "paralog_sequence",
        "genomic_similarity",
        "normal_recurrence",
        "breakpoint_repeat",
        "read_evidence",
    ):
        assert untranslated[f"{flag}_flag"] == NOT_APPLICABLE
        assert "no_transcript_model" in untranslated[f"{flag}_reason"]
    assert untranslated["sample_burden_flag"] == NOT_APPLICABLE
    assert annotated[0]["sample_shared_family_calls"] == 2
    # one widest-window request per breakpoint, made by the prefetch and then cached
    assert sorted(set(sequences.region_calls)) == [("1", 500, 1500), ("2", 1500, 2500)]


def test_prefetch_requests_each_fetch_once_per_build():
    calls = []

    class Recording(FakeSequences):
        def paralog_lookup(self, gene, transcript_id=None):
            calls.append(("paralogs", gene))
            return ParalogLookup({}, True)

        def transcript_cds(self, transcript_id):
            calls.append(("cds", transcript_id))
            return None

    rows = [_row(junction_context_nt="ACGT" * 25), _row(junction_context_nt="ACGT" * 25)]
    sequences = Recording(regions=_genome(False))
    prefetch_sequences(rows, {"GRCh38": sequences}, workers=3)
    assert sorted(calls) == [
        ("cds", "ENST_A"),
        ("cds", "ENST_B"),
        ("paralogs", "AAA"),
        ("paralogs", "BBB"),
    ]
    assert len(sequences.region_calls) == 2


# --- Ensembl client ------------------------------------------------------------------


class FakeResponse:
    def __init__(self, payload, status=200):
        self.payload, self.status_code, self.headers = payload, status, {}

    def json(self):
        return self.payload

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(self.status_code)


class FakeSession:
    def __init__(self, responses):
        self.responses = responses
        self.calls = []

    def get(self, url, params=None, headers=None, timeout=None):
        self.calls.append((url, params))
        for fragment, response in self.responses.items():
            if fragment in url:
                return response
        return FakeResponse({}, 404)


def test_ensembl_source_caches_per_build_and_parses_homology(tmp_path):
    session = FakeSession(
        {
            "/sequence/region/human/7:10..12:1": FakeResponse({"seq": "ACG"}),
            "/homology/symbol/human/ERG": FakeResponse(
                {
                    "data": [
                        {
                            "id": "ENSG_ERG",
                            "homologies": [
                                {
                                    "source": {"id": "ENSG_ERG", "seq": "ATGAAA"},
                                    "target": {"id": "ENSG_FLI1", "seq": "ATGCCC"},
                                }
                            ],
                        }
                    ]
                }
            ),
            "/map/human/GRCh37/21:5..5:1/GRCh38": FakeResponse(
                {"mappings": [{"mapped": {"seq_region_name": "21", "start": 9, "end": 9}}]}
            ),
        }
    )
    source = EnsemblSequenceSource("GRCh38", tmp_path, session=session)
    assert source.region("chr7", 10, 12) == "ACG"
    assert session.calls[0][1] == {"coord_system_version": "GRCh38"}
    assert source.paralog_cds("ERG") == {
        "ERG:compara_canonical:ENSG_ERG": "ATGAAA",
        "ERG:paralog:ENSG_FLI1": "ATGCCC",
    }
    assert source.transcript_cds("ENST_missing") is None

    reread = EnsemblSequenceSource("GRCh38", tmp_path, session=FakeSession({}))
    assert reread.region("7", 10, 12) == "ACG"
    assert (tmp_path / "ensembl_sequence" / "GRCh38" / "_provenance.json").exists()

    with pytest.raises(ValueError):
        source.liftover_to_grch38("21", 5)
    old = EnsemblSequenceSource("GRCh37", tmp_path, session=session)
    assert old.liftover_to_grch38("21", 5) == ("21", 9)
    assert old.host == "https://grch37.rest.ensembl.org"


def test_alignments_are_memoised_across_rows_sharing_a_junction():
    from cfh.cohort import artefact_flags

    query = "ACGTTGCAAGCTTGACCTGAAGGTCAGTCCATGCAAGTCGATCGGATTACAGT"
    targets = {"b": "TT" + query + "GG", "a": "CCCC"}
    hits = artefact_flags._best_single_sequence_match.cache_info().hits
    first = artefact_flags.best_single_sequence_match(query, targets)
    again = artefact_flags.best_single_sequence_match(query, dict(reversed(targets.items())))
    assert first is again and first is not None and first.target == "b"
    assert artefact_flags._best_single_sequence_match.cache_info().hits == hits + 1

    window = query * 3
    assert artefact_flags.breakpoint_similarity(window, window, 150) is (
        artefact_flags.breakpoint_similarity(window, window, 150)
    )


def test_ensembl_source_retries_timeouts_then_succeeds(tmp_path):
    import requests

    class Flaky(FakeSession):
        def get(self, url, params=None, headers=None, timeout=None):
            self.calls.append((url, params))
            if len(self.calls) == 1:
                raise requests.ReadTimeout("slow")
            return FakeResponse({"seq": "ACGT"})

    session = Flaky({})
    source = EnsemblSequenceSource("GRCh38", tmp_path, session=session, backoff_seconds=0)
    assert source.region("chr1", 10, 13) == "ACGT"
    assert len(session.calls) == 2

    class Down(FakeSession):
        def get(self, url, params=None, headers=None, timeout=None):
            raise requests.ConnectionError("down")

    failing = EnsemblSequenceSource(
        "GRCh38", tmp_path / "x", session=Down({}), backoff_seconds=0, max_retries=2
    )
    with pytest.raises(requests.ConnectionError):
        failing.region("chr1", 10, 13)


def _write_two_bit(path, sequences, n_blocks=None, mask_blocks=None):
    import struct

    code = {"T": 0, "C": 1, "A": 2, "G": 3, "N": 0}
    names = list(sequences)
    header = struct.pack("<IIII", TwoBitReference.SIGNATURE, 0, len(names), 0)
    index_size = sum(1 + len(name) + 4 for name in names)
    offset = len(header) + index_size
    index, records = b"", b""
    for name in names:
        sequence = sequences[name]
        blocks = (n_blocks or {}).get(name, [])
        masks = (mask_blocks or {}).get(name, [])
        record = struct.pack("<II", len(sequence), len(blocks))
        record += b"".join(struct.pack("<I", start) for start, _ in blocks)
        record += b"".join(struct.pack("<I", size) for _, size in blocks)
        record += struct.pack("<I", len(masks))
        record += b"".join(struct.pack("<I", start) for start, _ in masks)
        record += b"".join(struct.pack("<I", size) for _, size in masks)
        record += struct.pack("<I", 0)
        padded = sequence.upper() + "T" * (-len(sequence) % 4)
        record += bytes(
            sum(code[base] << shift for base, shift in zip(padded[i : i + 4], (6, 4, 2, 0)))
            for i in range(0, len(padded), 4)
        )
        index += struct.pack("B", len(name)) + name.encode() + struct.pack("<I", offset)
        offset += len(record)
        records += record
    path.write_bytes(header + index + records)
    return path


def test_two_bit_reference_reads_regions_with_n_blocks_and_ignores_masking(tmp_path):
    one = _random_dna(1003, 21)
    two = _random_dna(50, 22)
    path = _write_two_bit(
        tmp_path / "g.2bit",
        {"chr1": one, "chrM": two},
        n_blocks={"chr1": [(100, 10)]},
        mask_blocks={"chr1": [(0, 500)]},
    )
    reference = TwoBitReference(path)
    expected = one[:100] + "N" * 10 + one[110:]
    assert reference.region("1", 1, 1003) == expected
    for start, end in ((1, 1), (2, 9), (95, 115), (998, 1003), (1000, 2000)):
        assert reference.region("chr1", start, end) == expected[start - 1 : end]
    assert reference.region("MT", 3, 7) == two[2:7]
    assert reference.region("chr9", 1, 5) is None
    assert reference.region("1", 2000, 2100) is None

    sequences = EnsemblSequenceSource("GRCh38", tmp_path / "cache", reference=reference)
    assert sequences.region("chr1", -5, 4) == expected[:4]

    (tmp_path / "bad.2bit").write_bytes(b"\0" * 16)
    with pytest.raises(ValueError, match="not a 2bit"):
        TwoBitReference(tmp_path / "bad.2bit")


def test_ensembl_release_files_mirror_the_rest_paralogue_view(tmp_path):
    def fasta(path, records):
        with gzip.open(path, "wt") as handle:
            for header, sequence in records:
                handle.write(f">{header}\n{sequence[:60]}\n{sequence[60:]}\n")
        return path

    loc = "chromosome:GRCh38:1:1:100:1"
    patch = "scaffold:GRCh38:HG1_PATCH:1:100:1"
    cds = fasta(
        tmp_path / "cds.fa.gz",
        [
            (f"ENST1.3 cds {loc} gene:ENSG1.2 gene_symbol:AAA", "ATG" + "A" * 80),
            (f"ENST2.1 cds {loc} gene:ENSG2.1 gene_symbol:BBB", "ATG" + "C" * 80),
            (f"ENST9.1 cds {patch} gene:ENSG9.1 gene_symbol:AAA", "ATG" + "T" * 80),
            (f"ENST1.3_PAR_Y cds {loc} gene:ENSG1.2 gene_symbol:AAA", "NNN"),
        ],
    )
    pep = fasta(
        tmp_path / "pep.fa.gz",
        [
            (f"ENSP1.1 pep {loc} gene:ENSG1.2 transcript:ENST1.3", "MK"),
            (f"ENSP2.1 pep {loc} gene:ENSG2.1 transcript:ENST2.1", "MP"),
        ],
    )
    homologies = tmp_path / "hom.tsv.gz"
    header = (
        "gene_stable_id protein_stable_id species identity homology_type "
        "homology_gene_stable_id homology_protein_stable_id homology_species"
    ).split()
    rows = [
        [
            "ENSG1",
            "ENSP1",
            "homo_sapiens",
            "50",
            "within_species_paralog",
            "ENSG2",
            "ENSP2",
            "homo_sapiens",
        ],
        [
            "ENSG1",
            "ENSP1",
            "homo_sapiens",
            "90",
            "ortholog_one2one",
            "ENSMUSG1",
            "ENSMUSP1",
            "mus_musculus",
        ],
    ]
    _gz(homologies, [header, *rows])
    files = EnsemblReleaseFiles(cds, pep, homologies)

    assert files.transcript_cds("ENST1.3") == "ATG" + "A" * 80
    assert files.gene_ids("AAA") == {"ENSG1"}  # the patch-scaffold gene is ignored
    assert files.gene_ids("XYZ", "ENST2") == {"ENSG2"}  # transcript's gene beats the symbol
    assert files.paralog_cds("AAA") == {
        "AAA:compara_canonical:ENSG1": "ATG" + "A" * 80,
        "AAA:paralog:ENSG2": "ATG" + "C" * 80,
    }
    assert files.paralog_cds("BBB") == {
        "BBB:compara_canonical:ENSG2": "ATG" + "C" * 80,
        "BBB:paralog:ENSG1": "ATG" + "A" * 80,
    }
    assert files.paralog_cds("NOPE") == {}

    source = EnsemblSequenceSource("GRCh38", tmp_path / "c", release_files=files)
    assert source.paralog_cds("AAA") == files.paralog_cds("AAA")
    assert source.transcript_cds("ENST2") == "ATG" + "C" * 80


# --- review regressions (PR #154) ------------------------------------------------------


def test_paralog_flag_is_not_assessed_when_a_parent_cds_is_missing():
    """Missing data must not pass: parent B's CDS is absent, so B could explain it."""
    sequences = FakeSequences(cds={"ENST_A": "C" * 200}, paralogs={"AAA": {}, "BBB": {}})
    out = paralog_flag(_row(junction_context_nt="A" * 100), sequences)
    assert out["paralog_sequence_flag"] == NOT_ASSESSED
    assert "incomplete: no CDS for BBB parent ENST_B" in out["paralog_sequence_reason"]


def test_paralog_flag_is_not_assessed_when_a_paralogue_lookup_fails():
    five, three = _random_dna(400, 11), _random_dna(400, 12)
    window = (five[:200] + three[200:])[150:250]
    sequences = FakeSequences(cds={"ENST_A": five, "ENST_B": three}, paralogs={"BBB": None})
    out = paralog_flag(_row(junction_context_nt=window), sequences)
    assert out["paralog_sequence_flag"] == NOT_ASSESSED
    assert "lookup for BBB failed" in out["paralog_sequence_reason"]

    # a verified empty lookup is complete: the same junction passes
    sequences.paralogs = {"AAA": {}, "BBB": {}}
    complete = paralog_flag(_row(junction_context_nt=window), sequences)
    assert complete["paralog_sequence_flag"] == PASS
    assert "BBB has no Compara paralogues" in complete["paralog_sequence_reason"]


def test_paralog_flag_still_flags_when_an_available_sequence_explains_despite_gaps():
    five, three = _random_dna(400, 11), _random_dna(400, 12)
    window = (five[:200] + three[200:])[150:250]
    sequences = FakeSequences(
        cds={"ENST_A": five},  # parent B missing
        paralogs={"AAA": {"AAA:paralog:ENSG_P": five[:200] + three[200:]}, "BBB": None},
    )
    out = paralog_flag(_row(junction_context_nt=window), sequences)
    assert out["paralog_sequence_flag"] == FLAGGED


def test_rest_homology_400_is_an_incomplete_lookup_not_an_empty_one(tmp_path):
    session = FakeSession(
        {
            "/homology/symbol/human/NOPE": FakeResponse({"error": "not found"}, 400),
            "/homology/symbol/human/LONELY": FakeResponse(
                {"data": [{"id": "ENSG_LONELY", "homologies": []}]}
            ),
        }
    )
    source = EnsemblSequenceSource("GRCh37", tmp_path, session=session)
    failed = source.paralog_lookup("NOPE")
    assert failed.complete is False and failed.sequences == {}
    assert "400/404" in failed.missing[0]
    empty = source.paralog_lookup("LONELY")
    assert empty.complete is True and empty.sequences == {}
    # the distinction survives the on-disk cache
    reread = EnsemblSequenceSource("GRCh37", tmp_path, session=FakeSession({}))
    assert reread.paralog_lookup("NOPE").complete is False
    assert reread.paralog_lookup("LONELY").complete is True


def test_release_file_lookup_of_an_unknown_gene_is_incomplete(tmp_path):
    cds = tmp_path / "cds.fa.gz"
    pep = tmp_path / "pep.fa.gz"
    homologies = tmp_path / "hom.tsv.gz"
    with gzip.open(cds, "wt") as handle:
        handle.write(
            ">ENST1.1 cds chromosome:GRCh38:1:1:90:1 gene:ENSG1.1 gene_symbol:AAA\n"
            + "ATG"
            + "A" * 80
            + "\n"
        )
    with gzip.open(pep, "wt") as handle:
        handle.write(">ENSP1.1 pep chromosome:GRCh38:1:1:90:1 gene:ENSG1.1 transcript:ENST1.1\nM\n")
    _gz(
        homologies,
        [
            [
                "gene_stable_id",
                "protein_stable_id",
                "species",
                "identity",
                "homology_type",
                "homology_gene_stable_id",
                "homology_protein_stable_id",
                "homology_species",
            ],
            [
                "ENSG1",
                "ENSP1",
                "homo_sapiens",
                "50",
                "within_species_paralog",
                "ENSG9",
                "ENSP9",
                "homo_sapiens",
            ],
        ],
    )
    files = EnsemblReleaseFiles(cds, pep, homologies)
    assert files.paralog_lookup("NOPE").complete is False
    # ENSG9's protein has no CDS in the release files: incomplete, and says which
    partial = files.paralog_lookup("AAA")
    assert partial.complete is False
    assert any("ENSG9" in note for note in partial.missing)


def test_genomic_flag_is_not_assessed_without_a_split_read_count():
    out = genomic_flags(_row(tumor_split_reads=None), FakeSequences(regions=_genome(False)), {}, 1)
    assert out["read_evidence_flag"] == NOT_ASSESSED
    assert out["genomic_similarity_flag"] == NOT_ASSESSED
    assert "split reads present" not in out["genomic_similarity_reason"]
    assert "read support not assessed" in out["genomic_similarity_reason"]


def test_explaining_cutoff_scales_with_the_query_length():
    assert explaining_min_score(100) == 63
    assert explaining_min_score(50) == 31
    assert explaining_min_score(51) == 32  # span 46 -> 0.7 * 46 = 32.2
    for length in range(10, 101):
        span = -(-9 * length // 10)
        # the cheapest explaining alignment: span columns, 10% of them gaps
        assert explaining_min_score(length) <= span - 3 * (span // 10)


def test_a_clipped_window_finds_an_explaining_target_that_scores_below_the_top_one():
    query = _random_dna(50, 31)
    flank = _random_dna(300, 32)
    # top-scoring target: an exact copy of 44 nt (score 44) - covers only 88%
    partial = flank[:150] + query[:44] + flank[150:]
    # explaining target: 49 nt with 4 mismatches (score 41, 98% coverage, 91.8% identity)
    copy = list(query[:49])
    for index in (10, 20, 30, 40):
        copy[index] = "A" if copy[index] != "A" else "C"
    near = _random_dna(300, 33)
    explaining = near[:150] + "".join(copy) + near[150:]
    match = best_single_sequence_match(query, {"partial": partial, "explaining": explaining})
    assert match is not None
    assert match.target == "explaining"
    assert match.explains
    # it scores below the top (non-explaining) target and below the old fixed
    # 100-nt cutoff of 63, but above the 50-nt cutoff, so it must be traced back
    scores = target_scores(query, {"partial": partial, "explaining": explaining})
    assert scores["explaining"] < scores["partial"]
    assert explaining_min_score(50) <= scores["explaining"] < 63
    assert match.coverage >= 0.9 and 0.9 <= match.alignment.identity < 0.95


def _load_audit_script():
    import importlib.util
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "scripts" / "domain_screen_pilot_clean_audit.py"
    spec = importlib.util.spec_from_file_location("domain_screen_pilot_clean_audit", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_tier2_excludes_rows_with_unmeasured_breakpoint_similarity(tmp_path):
    audit = _load_audit_script()
    columns = [
        "cohort",
        "sample_id",
        "five_prime_gene",
        "three_prime_gene",
        "five_prime_chromosome",
        "three_prime_chromosome",
        "five_prime_breakpoint",
        "three_prime_breakpoint",
        "pfam_family",
        "reconstitution_class",
        "translated_frame_status",
        "alternative_convention_frame_status",
        "paralog_sequence_flag",
        "genomic_similarity_flag",
        "normal_recurrence_flag",
        "breakpoint_repeat_flag",
        "read_evidence_flag",
        "genomic_identity_150",
        "genomic_aligned_length_150",
        "genomic_identity_500",
        "genomic_aligned_length_500",
        "five_prime_domain_span",
        "three_prime_domain_span",
        "alignment_identity",
        "Open_strand_5p",
        "Open_strand_3p",
        "five_prime_ensembl_transcript",
        "three_prime_ensembl_transcript",
        "tumor_split_reads",
        "tumor_paired_end_reads",
        "junction_peptide",
        "junction_indel_sequence",
        "sample_shared_family_calls",
        "paralog_sequence_reason",
        "genomic_similarity_reason",
        "normal_recurrence_reason",
        "Open_splice_type",
        "alignment_parent",
    ]
    base = dict.fromkeys(columns, "")
    base.update(
        cohort="demo",
        reconstitution_class="clean_reconstitution",
        translated_frame_status="in_frame",
        alternative_convention_frame_status="out_of_frame",
        paralog_sequence_flag="pass",
        genomic_similarity_flag="flagged",
        normal_recurrence_flag="pass",
        breakpoint_repeat_flag="pass",
        read_evidence_flag="pass",
        five_prime_chromosome="1",
        three_prime_chromosome="2",
        pfam_family="PF1",
        five_prime_domain_span="1-100 kept 1-50",
        three_prime_domain_span="1-100 kept 51-100",
        alignment_identity="0.8",
        tumor_split_reads="3",
        tumor_paired_end_reads="1",
        genomic_identity_150="0.5",
        genomic_aligned_length_150="20",
        genomic_identity_500="0.6",
        genomic_aligned_length_500="30",
        sample_shared_family_calls="4",
    )
    measured = dict(
        base,
        sample_id="S1",
        five_prime_gene="AAA",
        three_prime_gene="BBB",
        five_prime_breakpoint="100",
        three_prime_breakpoint="200",
    )
    blank = dict(
        base,
        sample_id="S2",
        five_prime_gene="CCC",
        three_prime_gene="DDD",
        five_prime_breakpoint="300",
        three_prime_breakpoint="400",
        genomic_identity_500="",
        genomic_aligned_length_500="",
    )
    malformed = dict(
        base,
        sample_id="S3",
        five_prime_gene="EEE",
        three_prime_gene="FFF",
        five_prime_breakpoint="500",
        three_prime_breakpoint="600",
        genomic_aligned_length_150="n/a",
    )
    bad_values = [
        ("genomic_identity_500", "-inf"),
        ("genomic_aligned_length_500", "inf"),
        ("genomic_identity_150", "nan"),
        ("genomic_identity_150", "1.2"),
        ("genomic_identity_500", "-0.1"),
        ("genomic_aligned_length_150", "-5"),
        ("genomic_aligned_length_500", "30.5"),
    ]
    bad_rows = [
        dict(
            base,
            sample_id=f"B{i}",
            five_prime_gene=f"G{i}",
            three_prime_gene=f"H{i}",
            five_prime_breakpoint=str(1000 + i),
            three_prime_breakpoint=str(2000 + i),
            **{column: value},
        )
        for i, (column, value) in enumerate(bad_values)
    ]
    for row in bad_rows:
        assert audit.window_similarity(row) == "unassessed", row
    with (tmp_path / "demo.domain_screen.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows([measured, blank, malformed, *bad_rows])
    (tmp_path / "flag_summary.json").write_text(json.dumps({"screen_summaries": {"demo": {}}}))
    pep = tmp_path / "pep.fa.gz"
    with gzip.open(pep, "wt") as handle:
        handle.write(
            ">ENSP1.1 pep chromosome:GRCh38:1:1:9:1 gene:ENSG1.1 transcript:ENST1.1 "
            "gene_symbol:AAA\nM\n"
        )
    homologies = tmp_path / "hom.tsv.gz"
    _gz(
        homologies,
        [
            [
                "gene_stable_id",
                "species",
                "homology_type",
                "homology_gene_stable_id",
                "homology_species",
            ]
        ],
    )

    result = audit.tier2_candidates(tmp_path, pep, homologies)
    candidates, excluded = result if isinstance(result, tuple) else (result, None)
    # unmeasured similarity is not a negative: only the measured row qualifies
    assert sorted(c["pair"] for c in candidates) == ["AAA::BBB"]
    assert excluded == {"window_similarity_unassessed": 2 + len(bad_rows)}
    assert audit.window_similarity(measured) == "not_similar"
    assert audit.window_similarity(blank) == "unassessed"
    assert audit.window_similarity(malformed) == "unassessed"


# --- review round 2 (PR #154) -------------------------------------------------------

_HOMOLOGY = {
    "source": {"id": "ENSG_A", "seq": "ATGAAA"},
    "target": {"id": "ENSG_P", "seq": "ATGCCC"},
}


@pytest.mark.parametrize(
    "payload",
    [
        None,  # HTTP 400/404
        {},  # missing response structure
        {"data": []},  # nothing resolved
        {"data": [{}]},  # entry without gene or homologies
        {"data": [{"id": "ENSG_A"}]},  # resolved gene, homologies absent
        {"data": [{"id": "ENSG_A", "homologies": None}]},  # homologies not a list
        {"data": [{"homologies": []}]},  # unresolved gene (no id)
        {"data": "nope"},
        {"data": [{"id": "ENSG_A", "homologies": [{"source": {"id": "ENSG_A"}}]}]},
        {"data": [{"id": "ENSG_A", "homologies": [_HOMOLOGY, "junk"]}]},
    ],
)
def test_incomplete_homology_responses_are_never_verified_empty(payload):
    parsed = parse_homology_response("AAA", payload)
    assert parsed["complete"] is False
    assert parsed["missing"]


def test_verified_empty_and_full_homology_responses_are_complete():
    empty = parse_homology_response("AAA", {"data": [{"id": "ENSG_A", "homologies": []}]})
    assert empty == {"sequences": {}, "complete": True, "missing": []}
    full = parse_homology_response("AAA", {"data": [{"id": "ENSG_A", "homologies": [_HOMOLOGY]}]})
    assert full["complete"] is True
    assert full["sequences"] == {
        "AAA:compara_canonical:ENSG_A": "ATGAAA",
        "AAA:paralog:ENSG_P": "ATGCCC",
    }


@pytest.mark.parametrize("payload", [{}, {"data": []}, {"data": [{}]}])
def test_malformed_rest_homology_makes_the_paralog_flag_not_assessed(tmp_path, payload):
    five, three = _random_dna(400, 11), _random_dna(400, 12)
    window = (five[:200] + three[200:])[150:250]
    session = FakeSession(
        {
            "/homology/symbol/human/AAA": FakeResponse(payload),
            "/homology/symbol/human/BBB": FakeResponse(
                {"data": [{"id": "ENSG_B", "homologies": []}]}
            ),
            "/sequence/id/ENST_A": FakeResponse({"seq": five}),
            "/sequence/id/ENST_B": FakeResponse({"seq": three}),
        }
    )
    source = EnsemblSequenceSource("GRCh37", tmp_path, session=session)
    out = paralog_flag(_row(junction_context_nt=window), source)
    assert out["paralog_sequence_flag"] == NOT_ASSESSED
    # and the incompleteness is what the cache persists
    reread = EnsemblSequenceSource("GRCh37", tmp_path, session=FakeSession({}))
    assert reread.paralog_lookup("AAA").complete is False


@pytest.mark.parametrize("old_key", ["paralogs_AAA", "paralog_lookup_AAA", "paralog_lookup_v2_AAA"])
def test_paralog_entries_cached_under_older_rules_are_refetched(tmp_path, old_key):
    cache = tmp_path / "ensembl_sequence" / "GRCh37"
    EnsemblSequenceSource("GRCh37", tmp_path, session=FakeSession({}))  # stamps provenance
    stale = (
        {"value": {}}
        if old_key.startswith("paralogs_")
        else {"value": {"sequences": {}, "complete": True, "missing": []}}
    )
    (cache / f"{old_key}.json").write_text(json.dumps(stale))
    session = FakeSession({"/homology/symbol/human/AAA": FakeResponse({}, 404)})
    lookup = EnsemblSequenceSource("GRCh37", tmp_path, session=session).paralog_lookup("AAA")
    assert any("/homology/symbol/human/AAA" in url for url, _ in session.calls)
    assert lookup.complete is False
    assert (cache / f"{PARALOG_CACHE_PREFIX}AAA.json").exists()


# --- review round 3 (PR #154) -------------------------------------------------------


def _member(id_="ENSG_P", seq="ATGCCC"):
    return {"id": id_, "seq": seq}


@pytest.mark.parametrize(
    "payload",
    [
        {"data": [{"id": True, "homologies": []}]},  # non-string gene id
        {"data": [{"id": 1, "homologies": []}]},
        {"data": [{"id": "   ", "homologies": []}]},  # blank gene id
        {"data": [{"id": "", "homologies": []}]},
        {
            "data": [
                {
                    "id": "ENSG_A",
                    "homologies": [{"source": _member("ENSG_A"), "target": _member(seq="   ")}],
                }
            ]
        },
        {
            "data": [
                {
                    "id": "ENSG_A",
                    "homologies": [{"source": _member("ENSG_A"), "target": _member(seq="")}],
                }
            ]
        },
        {
            "data": [
                {
                    "id": "ENSG_A",
                    "homologies": [{"source": _member("ENSG_A"), "target": _member(seq="MKVLA*")}],
                }
            ]
        },
        {
            "data": [
                {
                    "id": "ENSG_A",
                    "homologies": [{"source": _member("ENSG_A"), "target": _member(seq="ATG-CCC")}],
                }
            ]
        },
        {
            "data": [
                {
                    "id": "ENSG_A",
                    "homologies": [{"source": _member("ENSG_A"), "target": _member(seq=12345)}],
                }
            ]
        },
        {
            "data": [
                {
                    "id": "ENSG_A",
                    "homologies": [{"source": _member("ENSG_A"), "target": _member(id_=True)}],
                }
            ]
        },
        {
            "data": [
                {
                    "id": "ENSG_A",
                    "homologies": [{"source": _member("ENSG_A"), "target": _member(id_="  ")}],
                }
            ]
        },
        {"data": [{"id": "ENSG_A", "homologies": [{"source": _member(" "), "target": _member()}]}]},
    ],
)
def test_blank_or_invalid_ids_and_sequences_make_the_lookup_incomplete(payload):
    parsed = parse_homology_response("AAA", payload)
    assert parsed["complete"] is False
    assert parsed["missing"]


def test_valid_homology_response_stays_complete_and_is_normalised():
    payload = {
        "data": [
            {
                "id": " ENSG_A ",
                "homologies": [
                    {
                        "source": _member("ENSG_A", "atgaaaN"),
                        "target": _member("ENSG_P", " ATGCCC\n"),
                    }
                ],
            }
        ]
    }
    parsed = parse_homology_response("AAA", payload)
    assert parsed["complete"] is True
    assert parsed["sequences"] == {
        "AAA:compara_canonical:ENSG_A": "atgaaaN",
        "AAA:paralog:ENSG_P": "ATGCCC",
    }
    verified_empty = parse_homology_response("AAA", {"data": [{"id": "ENSG_A", "homologies": []}]})
    assert verified_empty["complete"] is True and verified_empty["sequences"] == {}


@pytest.mark.parametrize(
    "payload",
    [
        {"data": [{"id": True, "homologies": []}]},
        {"data": [{"id": "   ", "homologies": []}]},
    ],
)
def test_blank_gene_ids_from_rest_make_the_paralog_flag_not_assessed(tmp_path, payload):
    five, three = _random_dna(400, 11), _random_dna(400, 12)
    window = (five[:200] + three[200:])[150:250]
    session = FakeSession(
        {
            "/homology/symbol/human/AAA": FakeResponse(payload),
            "/homology/symbol/human/BBB": FakeResponse(
                {"data": [{"id": "ENSG_B", "homologies": []}]}
            ),
            "/sequence/id/ENST_A": FakeResponse({"seq": five}),
            "/sequence/id/ENST_B": FakeResponse({"seq": three}),
        }
    )
    out = paralog_flag(
        _row(junction_context_nt=window), EnsemblSequenceSource("GRCh37", tmp_path, session=session)
    )
    assert out["paralog_sequence_flag"] == NOT_ASSESSED


def test_a_blank_paralogue_sequence_cannot_let_the_paralog_flag_pass(tmp_path):
    five, three = _random_dna(400, 11), _random_dna(400, 12)
    window = (five[:200] + three[200:])[150:250]
    blank_target = {
        "data": [
            {
                "id": "ENSG_A",
                "homologies": [
                    {"source": _member("ENSG_A", five), "target": _member("ENSG_P", "   ")}
                ],
            }
        ]
    }
    session = FakeSession(
        {
            "/homology/symbol/human/AAA": FakeResponse(blank_target),
            "/homology/symbol/human/BBB": FakeResponse(
                {"data": [{"id": "ENSG_B", "homologies": []}]}
            ),
            "/sequence/id/ENST_A": FakeResponse({"seq": five}),
            "/sequence/id/ENST_B": FakeResponse({"seq": three}),
        }
    )
    out = paralog_flag(
        _row(junction_context_nt=window), EnsemblSequenceSource("GRCh37", tmp_path, session=session)
    )
    assert out["paralog_sequence_flag"] == NOT_ASSESSED
