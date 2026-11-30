"""Check handoff packages against committed scorer rows."""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

from click.testing import CliRunner

from cfh.cli import main
from cfh.domain_function.handoff import METRICS, RECORDS, SEQUENCE_RUN, export_handoff

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / SEQUENCE_RUN
COMMITTED = ROOT / "runs" / "alphafold_handoff"


def _manifest(path: Path) -> list[dict[str, str]]:
    with (path / "manifest.tsv").open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert rows == json.loads((path / "manifest.json").read_text())
    return rows


def test_committed_handoff_round_trip(tmp_path: Path) -> None:
    export_handoff(tmp_path, RUN, tmp_path / "absent")
    for artifact in sorted(COMMITTED.iterdir()):
        assert (tmp_path / artifact.name).read_bytes() == artifact.read_bytes()

    package = _manifest(tmp_path)
    chimera_rows = [row for row in package if row["record_type"] == "chimera"]
    manifest = {row["record_id"]: row for row in package}
    lines = (tmp_path / "chimeras.fasta").read_text().splitlines()
    fasta = {
        header.removeprefix(">"): sequence
        for header, sequence in zip(lines[::2], lines[1::2], strict=True)
    }
    assert len(package) == len(manifest) == len(fasta) == len(lines) // 2
    assert manifest.keys() == fasta.keys()
    assert len(chimera_rows) == sum("_parent_" not in name for name in fasta)

    with gzip.open(RUN / RECORDS, "rt") as stream:
        scorer = {row["record_id"]: row for row in json.load(stream)["records"]}
    with gzip.open(RUN / METRICS, "rt") as stream:
        metrics = {row["record_id"]: row for row in csv.DictReader(stream, delimiter="\t")}
    with (RUN / "shortlist_for_structure.tsv").open() as stream:
        shortlist = {row["record_id"] for row in csv.DictReader(stream, delimiter="\t")}
    assert len(shortlist) == 27
    assert shortlist <= {row["record_id"] for row in chimera_rows}

    for row in chimera_rows:
        record_id = row["record_id"]
        source = scorer[record_id]
        metric = metrics[record_id]
        assert fasta[record_id] == source["chimeric_domain_flanked"]
        assert fasta[record_id] == metric["chimeric_domain_flanked"]
        assert int(row["junction_index"]) == source["junction_index"] - source["window"][0] + 1
        assert row["aligned_deleted_columns"] == metric["aligned_deleted_columns"]
        ranges = row["inserted_ranges"]
        spans = [] if ranges == "none" else [span.split("-") for span in ranges.split(";")]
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
            assert manifest[parent_id]["source_record_id"] == record_id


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

    absent = tmp_path / "absent"
    export_handoff(absent, RUN, dna)
    for name in ("README.md", "REPORT.md"):
        assert "PCAWG TCGA DNA inputs unavailable (not_assessed" in (absent / name).read_text()
    assert all(row["source_run"] != "pcawg_tcga_sv" for row in _manifest(absent))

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
        "--pcawg-run",
        str(tmp_path / "missing"),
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
    assert {row["source_record_id"] for row in _manifest(output)} == {metric["record_id"]}
    result = runner.invoke(main, common + ["--id", "unknown"])
    assert result.exit_code == 1
    assert "Unknown scorer record IDs" in result.output
