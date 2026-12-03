"""Check handoff packages against committed scorer rows."""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from cfh.cli import main
from cfh.domain_function.handoff import (
    METRICS,
    PCAWG_EXCLUDED_NOTE,
    RECORDS,
    SEQUENCE_RUN,
    _ranges,
    export_handoff,
    pcawg_run_files,
    pcawg_scorer_copies,
)

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / SEQUENCE_RUN
COMMITTED = ROOT / "runs" / "alphafold_handoff"


def _manifest(path: Path) -> list[dict[str, str]]:
    with (path / "manifest.tsv").open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert rows == json.loads((path / "manifest.json").read_text())
    return rows


def test_committed_handoff_round_trip(tmp_path: Path) -> None:
    export_handoff(tmp_path, RUN, ROOT / "runs/pcawg_tcga_sv_screen_2026-11-13")
    for artifact in sorted(COMMITTED.iterdir()):
        assert (tmp_path / artifact.name).read_bytes() == artifact.read_bytes()

    package = _manifest(tmp_path)
    chimera_rows = [
        row
        for row in package
        if row["record_type"] == "chimera" and row["source_run"] == "pilot_sequence"
    ]
    manifest = {row["record_id"]: row for row in package}
    lines = (tmp_path / "chimeras.fasta").read_text().splitlines()
    fasta = {
        header.removeprefix(">"): sequence
        for header, sequence in zip(lines[::2], lines[1::2], strict=True)
    }
    assert len(package) == len(manifest) == len(fasta) == len(lines) // 2
    assert manifest.keys() == fasta.keys()
    assert len(chimera_rows) == 37
    assert len(package) == 132  # 37 pilot + 7 PCAWG chimeras, each with 2 parents

    with gzip.open(RUN / RECORDS, "rt") as stream:
        scorer = {row["record_id"]: row for row in json.load(stream)["records"]}
    with gzip.open(RUN / METRICS, "rt") as stream:
        metrics = {row["record_id"]: row for row in csv.DictReader(stream, delimiter="\t")}
    with (RUN / "shortlist_for_structure.tsv").open() as stream:
        shortlist = {row["record_id"] for row in csv.DictReader(stream, delimiter="\t")}
    assert len(chimera_rows) == 37
    assert len(shortlist) == 27
    assert shortlist == {
        row["record_id"] for row in chimera_rows if row["selection_reason"] == "shortlist"
    }
    assert {
        row["record_id"][:13] for row in chimera_rows if row["selection_reason"] == "named_case"
    } == {
        "chim_36fcb16b",
        "chim_426f4dd8",
        "chim_4274ed45",
        "chim_4ef2912a",
        "chim_5d0e757b",
        "chim_6014defa",
        "chim_d562ab78",
        "chim_ddc27a18",
        "chim_de2f675a",
        "chim_f1b9207c",
    }

    for row in chimera_rows:
        record_id = row["record_id"]
        source = scorer[record_id]
        metric = metrics[record_id]
        assert fasta[record_id] == source["chimeric_domain_flanked"]
        assert fasta[record_id] == metric["chimeric_domain_flanked"]
        assert int(row["junction_index"]) == source["junction_index"] - source["window"][0] + 1
        assert int(row["window_start"]) == source["window"][0]
        for column in (
            "aligned_inserted_residues",
            "aligned_deleted_columns",
            "aligned_deleted_5p",
            "aligned_deleted_3p",
        ):
            assert row[column] == metric[column]
        for side, label in (("five", "5p"), ("three", "3p")):
            assert row[f"{side}_prime_transcript"] == source[side]["transcript"]
            assert row[f"uniprot_{label}"] == (metric[f"uniprot_{label}"] or "not_assessed")
        ranges = row["inserted_ranges"]
        spans = [] if ranges == "none" else [span.split("-") for span in ranges.split(";")]
        assert all(1 <= int(a) <= int(b) <= len(fasta[record_id]) for a, b in spans)
        assert (
            "".join(fasta[record_id][int(a) - 1 : int(b)] for a, b in spans)
            == (metric["aligned_inserted_sequence"])
        )
        for side, label in (("five", "5p"), ("three", "3p")):
            parent_id = row[f"parent_{label}_id"]
            parent = source[side]
            start = max(0, parent["domain_start"] - 1 - source["flank"])
            end = parent["domain_end"] + source["flank"]
            assert fasta[parent_id] == parent["protein"][start:end]
            parent_row = manifest[parent_id]
            assert parent_row["source_record_id"] == record_id
            assert parent_row["selection_reason"] == row["selection_reason"]
            assert int(parent_row["window_start"]) == start + 1
            assert parent_row["tier"] == parent_row["junction_index"] == "n/a"


def test_optional_pcawg_inputs(tmp_path: Path) -> None:
    dna = tmp_path / "pcawg"
    dna.mkdir()
    with gzip.open(RUN / RECORDS, "rt") as stream:
        payload = json.load(stream)
    raw = payload["records"][0]
    source_id = raw["record_id"]
    raw.update(
        record_id="chim_test_pcawg",
        fusions=["MAP3K3::STRADA"],
        cohorts=["pcawg_tcga_sv"],
        max_split_reads=None,
        total_split_reads=None,
    )
    raw["five"]["gene"] = "MAP3K3"
    raw["three"]["gene"] = "STRADA"
    payload["records"] = [raw]
    with gzip.open(dna / RECORDS, "wt") as stream:
        json.dump(payload, stream)

    # Only the records file is present: a missing input fails loudly, it is never
    # read as "no DNA events".
    with pytest.raises(FileNotFoundError, match=METRICS):
        export_handoff(tmp_path / "partial", RUN, dna)
    with pytest.raises(FileNotFoundError, match="PCAWG TCGA DNA inputs missing"):
        export_handoff(tmp_path / "absent_dir", RUN, tmp_path / "no_such_run")
    assert not (tmp_path / "partial").exists() and not (tmp_path / "absent_dir").exists()

    excluded = tmp_path / "excluded"
    export_handoff(excluded, RUN, None)
    for name in ("README.md", "REPORT.md"):
        assert PCAWG_EXCLUDED_NOTE in (excluded / name).read_text()
    assert all(row["source_run"] != "pcawg_tcga_sv" for row in _manifest(excluded))

    with gzip.open(RUN / METRICS, "rt") as stream:
        metric = next(
            row for row in csv.DictReader(stream, delimiter="\t") if row["record_id"] == source_id
        )
    metric.update(
        record_id=raw["record_id"],
        genomic_similarity_flag_counts="flagged:1,not_assessed:1",
        normal_recurrence_flag_counts="",
        schema_E_5p="0",
        schema_E_3p="",
    )
    with gzip.open(dna / METRICS, "wt") as stream:
        writer = csv.DictWriter(stream, metric.keys(), delimiter="\t")
        writer.writeheader()
        writer.writerow(metric)
    present = tmp_path / "present"
    export_handoff(present, RUN, dna)
    for name in ("README.md", "REPORT.md"):
        assert "PCAWG TCGA DNA inputs available" in (present / name).read_text()
    dna_rows = [row for row in _manifest(present) if row["source_run"] == "pcawg_tcga_sv"]
    assert len(dna_rows) == 3
    row = next(row for row in dna_rows if row["record_type"] == "chimera")
    assert all(entry["selection_reason"] == "pcawg_dna_event" for entry in dna_rows)
    assert row["max_split_reads_one_sample"] == "not_assessed"
    assert row["total_split_reads_over_samples"] == "not_assessed"
    assert row["genomic_similarity_flag_counts"] == "flagged:1,not_assessed:1"
    assert row["normal_recurrence_flag_counts"] == "not_assessed"
    assert row["schema_E_5p"] == "0"
    assert row["schema_E_3p"] == "not_assessed"


def test_cli_selectors_can_widen_default(tmp_path: Path) -> None:
    with gzip.open(RUN / METRICS, "rt") as stream:
        metric = next(csv.DictReader(stream, delimiter="\t"))
    assert metric["record_id"] not in {row["record_id"] for row in _manifest(COMMITTED)}

    output = tmp_path / "handoff"
    common = [
        "handoff-export",
        "--out",
        str(output),
        "--sequence-run",
        str(RUN),
        "--exclude-pcawg",
    ]
    filters = [
        "--tier",
        metric["tier"],
        "--cohort",
        metric["cohorts"],
        "--min-read-support",
        metric["max_split_reads_one_sample"],
    ]
    runner = CliRunner()
    result = runner.invoke(main, common + filters)
    assert result.exit_code == 0, result.output
    entries = [row for row in _manifest(output) if row["record_type"] == "chimera"]
    assert len(entries) > 1
    assert metric["record_id"] in {row["record_id"] for row in entries}
    assert all(
        row["tier"] == metric["tier"]
        and metric["cohorts"] in row["cohorts"].split(";")
        and int(row["max_split_reads_one_sample"]) >= int(metric["max_split_reads_one_sample"])
        for row in entries
    )

    result = runner.invoke(main, common + filters + ["--id", metric["record_id"]])
    assert result.exit_code == 0, result.output
    explicit = _manifest(output)
    assert {row["source_record_id"] for row in explicit} == {metric["record_id"]}
    assert {row["selection_reason"] for row in explicit} == {"explicit_id"}
    result = runner.invoke(main, common + ["--id", "unknown"])
    assert result.exit_code == 1
    assert "Unknown scorer record IDs" in result.output


def test_tier_alone_replaces_default_selection(tmp_path: Path) -> None:
    tier = "not_assessed"
    with gzip.open(RUN / METRICS, "rt") as stream:
        expected = {
            row["record_id"]
            for row in csv.DictReader(stream, delimiter="\t")
            if row["tier"] == tier
        }
    default = {row["record_id"] for row in _manifest(COMMITTED) if row["record_type"] == "chimera"}
    result = CliRunner().invoke(
        main,
        [
            "handoff-export",
            "--out",
            str(tmp_path),
            "--sequence-run",
            str(RUN),
            "--exclude-pcawg",
            "--tier",
            tier,
        ],
    )
    assert result.exit_code == 0, result.output
    selected = {
        row["record_id"]: row for row in _manifest(tmp_path) if row["record_type"] == "chimera"
    }
    assert selected.keys() == expected
    assert selected.keys() - default
    assert default - selected.keys()
    assert {selected[key]["selection_reason"] for key in selected.keys() - default} == {"filter"}


def test_inserted_ranges_reject_out_of_window_positions() -> None:
    for position in (0, 11):
        with pytest.raises(ValueError, match="outside the scorer window"):
            _ranges([position], 10, "test_record")


def test_cli_fails_on_missing_pcawg_run(tmp_path: Path) -> None:
    result = CliRunner().invoke(
        main,
        [
            "handoff-export",
            "--out",
            str(tmp_path / "out"),
            "--sequence-run",
            str(RUN),
            "--pcawg-run",
            str(tmp_path / "missing"),
        ],
    )
    assert result.exit_code == 1
    assert "PCAWG TCGA DNA inputs missing" in result.output


def test_committed_pcawg_run_is_the_single_source() -> None:
    """The committed PCAWG run holds both files every consumer reads."""
    records, metrics = pcawg_run_files(ROOT / "runs" / "pcawg_tcga_sv_screen_2026-11-13")
    assert records.is_file() and metrics.is_file()


def test_no_second_committed_copy_of_the_pcawg_scorer_inputs() -> None:
    """One source of truth: no committed PCAWG records/metrics copy outside PCAWG_RUN.

    A consumer that needs the PCAWG DNA records reads them through
    ``pcawg_run_files``; a copy committed elsewhere (as the PLM scoring step's
    ``inputs/`` directory does in open PR #160) silently drifts when the run is
    redone.
    """
    assert pcawg_scorer_copies(ROOT) == []


def test_pcawg_copy_tripwire_matches_by_content_not_filename(tmp_path: Path) -> None:
    from cfh.domain_function.handoff import PCAWG_RUN

    source = tmp_path / PCAWG_RUN
    source.mkdir(parents=True)
    for name in (RECORDS, METRICS):
        (source / name).write_bytes((ROOT / PCAWG_RUN / name).read_bytes())
    assert pcawg_scorer_copies(tmp_path) == []
    # An identical copy under the canonical basename, with no "pcawg" in its path.
    plm = tmp_path / "runs" / "domain_stability_plm_2026-11-13" / "inputs"
    plm.mkdir(parents=True)
    (plm / RECORDS).write_bytes((source / RECORDS).read_bytes())
    assert pcawg_scorer_copies(tmp_path) == [plm.relative_to(tmp_path) / RECORDS]
    # A drifted copy (different bytes) is still caught by its PCAWG records.
    with gzip.open(source / RECORDS, "rt") as handle:
        payload = json.load(handle)
    payload["records"] = payload["records"][:1]
    (plm / RECORDS).unlink()
    with gzip.open(plm / "records.json.gz", "wt") as handle:
        json.dump(payload, handle)
    (plm / "records.json.gz").rename(plm / "chimera_records_v2.json.gz")
    assert pcawg_scorer_copies(tmp_path) == [
        plm.relative_to(tmp_path) / "chimera_records_v2.json.gz"
    ]
    # The pilot's own records (no PCAWG cohort) are not a copy.
    (plm / "chimera_records_v2.json.gz").unlink()
    (plm / RECORDS).write_bytes((RUN / RECORDS).read_bytes())
    assert pcawg_scorer_copies(tmp_path) == []


def test_server_batches_cover_manifest_in_priority_order() -> None:
    rows = _manifest(COMMITTED)
    jobs = []
    for path in sorted(COMMITTED.glob("alphafold_server_day_*.json")):
        batch = json.loads(path.read_text())
        assert 1 <= len(batch) <= 30
        jobs.extend(batch)
    assert {job["name"] for job in jobs} == {row["record_id"] for row in rows}
    assert len(jobs) == len(rows)
    types = {row["record_id"]: row["record_type"] for row in rows}
    chimeras = sum(kind == "chimera" for kind in types.values())
    assert chimeras == 44  # 37 pilot + 7 PCAWG (main: 5 PCAWG before this PR's re-run)
    assert all(types[job["name"]] == "chimera" for job in jobs[:chimeras])
    assert all(types[job["name"]] != "chimera" for job in jobs[chimeras:])
    for job in jobs:
        assert job["dialect"] == "alphafoldserver" and job["version"] == 1
        assert job["modelSeeds"] == ["1"]
        sequence = job["sequences"][0]["proteinChain"]["sequence"]
        assert 1 <= len(sequence) <= 5000
        assert set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY")


def test_filtered_pcawg_and_custom_batch_settings(tmp_path: Path) -> None:
    output = tmp_path / "out"
    export_handoff(
        output,
        RUN,
        ROOT / "runs/pcawg_tcga_sv_screen_2026-11-13",
        min_read_support=1,
        jobs_per_day=20,
        seed=42,
    )
    readme = (output / "README.md").read_text()
    assert "MAP3K3::STRADA, pcawg_tcga_sv" in readme
    assert "20 jobs per day and fixed seed 42" in readme
    jobs = [
        job
        for path in sorted(output.glob("alphafold_server_day_*.json"))
        for job in json.loads(path.read_text())
    ]
    assert jobs and all(job["modelSeeds"] == ["42"] for job in jobs)
    assert all(
        len(json.loads(path.read_text())) <= 20
        for path in output.glob("alphafold_server_day_*.json")
    )
