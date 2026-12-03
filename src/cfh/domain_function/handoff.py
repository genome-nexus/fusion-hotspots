"""Portable structure-prediction inputs from completed sequence-scoring runs."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from cfh.domain_function.metrics import align_parents, place_chimera
from cfh.domain_function.record import (
    ARTEFACT_FLAG_COLUMNS,
    ChimeraRecord,
    read_records_json,
)

SEQUENCE_RUN = Path("runs/domain_function_seq_2026-11-11")
PCAWG_RUN = Path("runs/pcawg_tcga_sv_screen_2026-11-13")
"""The one committed PCAWG TCGA DNA scorer run. Every consumer (this export, the
PLM scoring step) reads its records and metrics from here, through
:func:`pcawg_run_files`, rather than from a copy that could drift."""
RECORDS = "chimera_records.json.gz"
METRICS = "domain_function_metrics.tsv.gz"
PCAWG_EXCLUDED_NOTE = "PCAWG TCGA DNA inputs excluded on request (not_assessed)."


def pcawg_run_files(pcawg_run: Path = PCAWG_RUN) -> tuple[Path, Path]:
    """``(records, metrics)`` of a PCAWG scorer run; a missing file raises.

    A missing input is an error, never an empty set of DNA events.
    """
    files = (pcawg_run / RECORDS, pcawg_run / METRICS)
    missing = [path.name for path in files if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            f"PCAWG TCGA DNA inputs missing from {pcawg_run}: {', '.join(missing)}"
        )
    return files


NOT_ASSESSED = "not_assessed"
NOT_APPLICABLE = "n/a"
TIERS = ("likely_intact", "uncertain", "likely_broken", NOT_ASSESSED)

NAMED_FUSIONS = {
    "FLI1::ERG",
    "GABPA::ERG",
    "STAT5B::STAT5A",
    "HCK::LYN",
    "GPC6::GPC5",
    "GPC4::GPC3",
    "GPC3::GPC4",
    "LPO::MPO",
    "PIM3::ULK1",
}
DNA_FUSIONS = {
    "MAP3K3::STRADA",
    "GNA14::GNAQ",
    "ABCA6::ABCA10",
    "AKR1C2::AKR1C3",
    "KIAA1919::SLC16A10",
}
KEY_COLUMNS = (
    "key_retained",
    "key_conserved",
    "key_swapped",
    "key_altered",
    "key_unresolved",
    "key_lost",
)
FLAG_COLUMNS = tuple(f"{name}_counts" for name in ARTEFACT_FLAG_COLUMNS)
CONTACT_COLUMNS = ("schema_E_5p", "schema_E_3p")
COLUMNS = (
    "record_id",
    "record_type",
    "source_record_id",
    "source_run",
    "sequence_id",
    "selection_reason",
    "cohorts",
    "n_samples",
    "max_split_reads_one_sample",
    "total_split_reads_over_samples",
    "five_prime_gene",
    "three_prime_gene",
    "five_prime_transcript",
    "three_prime_transcript",
    "uniprot_5p",
    "uniprot_3p",
    "pfam_family",
    "hmm_name",
    "hmm_accession",
    "junction_class",
    "window_start",
    "junction_index",
    "inserted_ranges",
    "aligned_inserted_residues",
    "aligned_deleted_columns",
    "aligned_deleted_5p",
    "aligned_deleted_3p",
    "pilot_indel_residues",
    "parent_5p_id",
    "parent_3p_id",
    "tier",
    "key_annotation_status_5p",
    "key_annotation_status_3p",
    "key_features_assessed",
    *KEY_COLUMNS,
    *CONTACT_COLUMNS,
    *FLAG_COLUMNS,
)


@dataclass(frozen=True)
class Candidate:
    record: ChimeraRecord
    metrics: dict[str, str]
    source: str

    @property
    def tier(self) -> str:
        return self.metrics.get("tier") or NOT_ASSESSED

    @property
    def fusions(self) -> set[str]:
        return {self.record.fusion, *self.record.fusions}


def _tsv(path: Path) -> list[dict[str, str]]:
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _load_run(path: Path, source: str) -> list[Candidate]:
    metrics = {row["record_id"]: row for row in _tsv(path / METRICS)}
    return [
        Candidate(record, metrics.get(record.record_id, {}), source)
        for record in read_records_json(path / RECORDS)
    ]


def _value(value: str | int | None) -> str:
    return NOT_ASSESSED if value is None or value == "" else str(value)


def _ranges(positions: list[int], window_length: int, record_id: str) -> str:
    ranges: list[tuple[int, int]] = []
    for position in positions:
        if not 1 <= position <= window_length:
            raise ValueError(
                f"{record_id}: inserted residue {position} is outside the scorer window"
            )
        if ranges and position == ranges[-1][1] + 1:
            ranges[-1] = (ranges[-1][0], position)
        else:
            ranges.append((position, position))
    return ";".join(f"{start}-{end}" for start, end in ranges) or "none"


def _indel_fields(candidate: Candidate, start: int, length: int) -> dict[str, str]:
    record, metrics = candidate.record, candidate.metrics
    inserted = metrics.get("aligned_inserted_residues")
    deleted = _value(metrics.get("aligned_deleted_columns"))
    ranges = NOT_ASSESSED
    if inserted and inserted != NOT_ASSESSED:
        placed = place_chimera(record, align_parents(record))
        ranges = _ranges([pos - start + 1 for pos in placed.inserted], length, record.record_id)
        expected_sequence = "".join(record.chimeric_protein[pos - 1] for pos in placed.inserted)
        if (
            len(placed.inserted) != int(inserted)
            or expected_sequence != (metrics.get("aligned_inserted_sequence") or "")
            or (deleted != NOT_ASSESSED and len(placed.deleted_columns) != int(deleted))
        ):
            raise ValueError(
                f"{record.record_id}: alignment disagrees with committed scorer metrics"
            )
    return {
        "inserted_ranges": ranges,
        "aligned_inserted_residues": _value(inserted),
        "aligned_deleted_columns": deleted,
        "aligned_deleted_5p": _value(metrics.get("aligned_deleted_5p")),
        "aligned_deleted_3p": _value(metrics.get("aligned_deleted_3p")),
    }


def _entries(candidate: Candidate, selection_reason: str) -> list[tuple[dict[str, str], str]]:
    record, metrics = candidate.record, candidate.metrics
    record_id = record.record_id
    start, end = record.window()
    sequence = record.chimeric_protein[start - 1 : end]
    junction = record.junction_index - start + 1
    if not 1 <= junction <= len(sequence):
        raise ValueError(f"{record_id}: junction is outside the exported scorer window")

    common = {
        "source_record_id": record_id,
        "source_run": candidate.source,
        "sequence_id": _value(record.sequence_id),
        "selection_reason": selection_reason,
        "cohorts": _value(";".join(sorted(record.cohorts))),
        "n_samples": _value(record.n_samples),
        "max_split_reads_one_sample": _value(record.max_split_reads),
        "total_split_reads_over_samples": _value(record.total_split_reads),
        "five_prime_gene": _value(record.five.gene),
        "three_prime_gene": _value(record.three.gene),
        "five_prime_transcript": _value(record.five.transcript),
        "three_prime_transcript": _value(record.three.transcript),
        "uniprot_5p": _value(metrics.get("uniprot_5p")),
        "uniprot_3p": _value(metrics.get("uniprot_3p")),
        "pfam_family": _value(record.pfam_family),
        "hmm_name": _value(metrics.get("hmm_name")),
        "hmm_accession": _value(metrics.get("hmm_accession")),
    }
    five_id, three_id = f"{record_id}_parent_5p", f"{record_id}_parent_3p"
    chimera = {
        **common,
        "record_id": record_id,
        "record_type": "chimera",
        "junction_class": _value(record.junction_class),
        "window_start": str(start),
        "junction_index": str(junction),
        **_indel_fields(candidate, start, len(sequence)),
        "pilot_indel_residues": _value(record.pilot_indel_residues),
        "parent_5p_id": five_id,
        "parent_3p_id": three_id,
        "tier": candidate.tier,
        **{
            name: _value(metrics.get(name))
            for name in (
                "key_annotation_status_5p",
                "key_annotation_status_3p",
                "key_features_assessed",
                *KEY_COLUMNS,
                *CONTACT_COLUMNS,
                *FLAG_COLUMNS,
            )
        },
    }
    entries = [(chimera, sequence)]
    for parent_id, kind, parent in (
        (five_id, "parent_5p", record.five),
        (three_id, "parent_3p", record.three),
    ):
        left, right = parent.window()
        parent_row = dict.fromkeys(COLUMNS, NOT_APPLICABLE)
        parent_row.update(common, record_id=parent_id, record_type=kind, window_start=str(left))
        entries.append((parent_row, parent.protein[left - 1 : right]))
    return entries


def _breakdown(title: str, counts: Iterable[str]) -> str:
    rows = [f"| {name} | {count} |" for name, count in sorted(Counter(counts).items())]
    return "\n".join([f"| {title} | Chimeras |", "| --- | ---: |", *rows])


def _content_digest(path: Path) -> str:
    """SHA-256 of a file's content, decompressed for ``.gz`` (a re-gzipped copy matches)."""
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    return hashlib.sha256(data).hexdigest()


def _holds_pcawg_records(path: Path) -> bool:
    """True when a records JSON or metrics TSV contains a PCAWG DNA record."""
    text = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    if ".json" in path.name:
        records = json.loads(text).get("records", [])
        return any("pcawg_tcga_sv" in (record.get("cohorts") or []) for record in records)
    rows = csv.DictReader(text.decode().splitlines(), delimiter="\t")
    return any("pcawg_tcga_sv" in (row.get("cohorts") or "") for row in rows)


def pcawg_scorer_copies(root: Path = Path(".")) -> list[Path]:
    """Committed files outside PCAWG_RUN that duplicate its scorer inputs.

    Identity is by content, not by a "pcawg" substring: any records/metrics file
    whose (decompressed) content equals the PCAWG records or metrics or that
    holds a ``pcawg_tcga_sv`` record (a copy that has since drifted), and any
    other file byte-identical to one of them. Hidden work directories are
    ignored.
    """
    source = root / PCAWG_RUN
    canonical_files = [source / name for name in (RECORDS, METRICS)]
    canonical = {_content_digest(path) for path in canonical_files}
    sizes = {path.stat().st_size for path in canonical_files}
    paths = []
    for directory, subdirectories, files in os.walk(root / "runs"):
        subdirectories[:] = sorted(d for d in subdirectories if not d.startswith("."))
        paths += [Path(directory) / name for name in files if not name.startswith(".")]
    found = []
    for path in sorted(paths):
        relative = path.relative_to(root)
        if path.parent.resolve() == source.resolve():
            continue
        scorer_file = "chimera_records" in path.name or "domain_function_metrics" in path.name
        if scorer_file:
            if _content_digest(path) in canonical or _holds_pcawg_records(path):
                found.append(relative)
        elif path.stat().st_size in sizes and _content_digest(path) in canonical:
            found.append(relative)
    return found


def export_handoff(
    output: Path,
    sequence_run: Path = SEQUENCE_RUN,
    pcawg_run: Path | None = PCAWG_RUN,
    *,
    tiers: tuple[str, ...] = (),
    cohorts: tuple[str, ...] = (),
    min_read_support: int | None = None,
    ids: tuple[str, ...] = (),
    jobs_per_day: int = 30,
    seed: int = 1,
) -> int:
    if not 1 <= jobs_per_day <= 100:
        raise ValueError("jobs_per_day must be between 1 and 100")
    if not 0 <= seed <= 4294967295:
        raise ValueError("seed must be a uint32")
    readme = output / "README.md"
    report_path = output / "REPORT.md"
    """Write the handoff package to ``output``; returns the number of chimeras.

    ``pcawg_run`` must hold both PCAWG files (a missing one raises). Pass
    ``None`` to leave the DNA cases out on purpose; the package then says so.
    """
    protected = {sequence_run.resolve()} | ({pcawg_run.resolve()} if pcawg_run else set())
    if output.resolve() in protected or (
        report_path.exists()
        and not (
            readme.is_file()
            and readme.read_text(encoding="utf-8").startswith("# AlphaFold handoff\n")
        )
    ):
        raise ValueError(f"{output}: choose a dedicated AlphaFold handoff output directory")

    shortlist = {row["record_id"] for row in _tsv(sequence_run / "shortlist_for_structure.tsv")}
    candidates = _load_run(sequence_run, "pilot_sequence")
    pilot_ids = {item.record.record_id for item in candidates}
    if missing := shortlist - pilot_ids:
        raise ValueError(
            f"Shortlist record IDs missing from scorer output: {', '.join(sorted(missing))}"
        )

    if pcawg_run is None:
        pcawg_note = (
            f"{PCAWG_EXCLUDED_NOTE} Named DNA cases omitted: {', '.join(sorted(DNA_FUSIONS))}."
        )
    else:
        pcawg_run_files(pcawg_run)
        dna = _load_run(pcawg_run, "pcawg_tcga_sv")
        candidates.extend(dna)
        missing_dna = DNA_FUSIONS - {fusion for item in dna for fusion in item.fusions}
        pcawg_note = "PCAWG TCGA DNA inputs available."
        screen = pcawg_run / "nontrivial_candidates.tsv"
        if screen.is_file():
            screen_rows = _tsv(screen)
            scored_ids = {item.record.record_id for item in dna if item.metrics}
            excluded = [row for row in screen_rows if row["sequence_record_id"] not in scored_ids]
            events = {(row["donor_unique_id"], row["sv_id"]) for row in screen_rows}
            excluded_events = {(row["donor_unique_id"], row["sv_id"]) for row in excluded}
            pcawg_note += (
                f" Screen: {len(screen_rows)} event-family rows / {len(events)} events; "
                f"{len(excluded)} rows / {len(excluded_events)} events excluded "
                "because no scored chimeric protein was available (not_assessed):\n\n"
                + "\n".join(
                    f"- {row['fusion_name']} ({row['donor_unique_id']}, {row['sv_id']}, "
                    f"{row['pfam_family']}): "
                    f"{row['class_reason'] or row['no_product_reason'] or 'no scored sequence'}"
                    for row in excluded
                )
            )
        else:
            pcawg_note += (
                " Screen event accounting unavailable "
                "(not_assessed: missing nontrivial_candidates.tsv)."
            )
        if missing_dna:
            pcawg_note += f" No scored record for {', '.join(sorted(missing_dna))} (not_assessed)."
    missing_named = NAMED_FUSIONS - {
        fusion for item in candidates if item.source == "pilot_sequence" for fusion in item.fusions
    }
    named_note = (
        f"Named pilot cases without a committed scored sequence (not_assessed): "
        f"{', '.join(sorted(missing_named))}."
        if missing_named
        else "All named pilot cases have a committed scored sequence."
    )

    by_id = {item.record.record_id: item for item in candidates}
    if len(by_id) != len(candidates):
        raise ValueError("Duplicate scorer record IDs across the supplied inputs")
    if unknown := set(ids) - by_id.keys():
        raise ValueError(f"Unknown scorer record IDs: {', '.join(sorted(unknown))}")

    def selection_reason(item: Candidate) -> str:
        if item.source == "pcawg_tcga_sv":
            return "pcawg_dna_event"
        if item.record.record_id in shortlist:
            return "shortlist"
        if item.fusions & (NAMED_FUSIONS if item.source == "pilot_sequence" else DNA_FUSIONS):
            return "named_case"
        return "explicit_id" if ids else "filter"

    if ids:
        candidates = [by_id[record_id] for record_id in sorted(set(ids))]
    elif not (tiers or cohorts or min_read_support is not None):
        candidates = [
            item
            for item in candidates
            if selection_reason(item) in {"shortlist", "named_case", "pcawg_dna_event"}
        ]
    cohort_filter = set(cohorts)
    selected = [
        item
        for item in candidates
        if (not tiers or item.tier in tiers)
        and (not cohorts or cohort_filter.intersection(item.record.cohorts))
        and (
            min_read_support is None
            or (
                item.record.max_split_reads is not None
                and item.record.max_split_reads >= min_read_support
            )
        )
    ]
    entries = sorted(
        (entry for item in selected for entry in _entries(item, selection_reason(item))),
        key=lambda entry: entry[0]["record_id"],
    )
    selected_ids = {item.record.record_id for item in selected}
    if tiers or cohorts or min_read_support is not None or ids:
        dropped = [item for item in by_id.values() if item.record.record_id not in selected_ids]
        filter_note = (
            f"Selection excluded {len(dropped)} scored records: "
            + ", ".join(
                f"{item.record.record_id} ({item.record.fusion}, {item.source})"
                for item in sorted(dropped, key=lambda item: item.record.record_id)
            )
            + "."
        )
    else:
        filter_note = "No default PCAWG scored records were excluded by selection."
    notes = f"{pcawg_note}\n\n{named_note}\n\n{filter_note}"
    cohort_counts = (cohort for item in selected for cohort in item.record.cohorts)
    report = (
        f"# AlphaFold handoff export\n\n"
        f"- Chimera records: {len(selected)}\n"
        f"- Parent records: {2 * len(selected)}\n"
        f"- FASTA records and manifest rows: {len(entries)} each\n\n"
        f"{_breakdown('Sequence tier', (item.tier for item in selected))}\n\n"
        f"{_breakdown('Cohort', cohort_counts)}\n\n"
        "A chimera can contribute to several cohort counts.\n\n"
        f"{notes}\n"
    )
    jobs = []
    for row, sequence in sorted(
        entries, key=lambda entry: (entry[0]["record_type"] != "chimera", entry[0]["record_id"])
    ):
        if not sequence or len(sequence) > 5000 or not set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY"):
            raise ValueError(f"{row['record_id']}: invalid protein sequence or exceeds 5000 tokens")
        jobs.append(
            {
                "name": row["record_id"],
                "modelSeeds": [str(seed)],
                "sequences": [{"proteinChain": {"sequence": sequence, "count": 1}}],
                "dialect": "alphafoldserver",
                "version": 1,
            }
        )
    batch_sizes = [
        min(jobs_per_day, len(jobs) - offset) for offset in range(0, len(jobs), jobs_per_day)
    ]
    batch_note = (
        f"This export uses {jobs_per_day} jobs per day and fixed seed {seed} for every job. "
        f"It contains {len(batch_sizes)} batch files with job counts: "
        + (" / ".join(map(str, batch_sizes)) if batch_sizes else "none")
        + "."
    )
    output.mkdir(parents=True, exist_ok=True)
    for old in output.glob("alphafold_server_day_*.json"):
        old.unlink()
    for offset in range(0, len(jobs), jobs_per_day):
        (output / f"alphafold_server_day_{offset // jobs_per_day + 1:02d}.json").write_text(
            json.dumps(jobs[offset : offset + jobs_per_day], indent=2) + "\n",
            encoding="utf-8",
            newline="\n",
        )
    rows = [row for row, _ in entries]
    with (output / "manifest.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for name, content in {
        "manifest.json": json.dumps(rows, indent=2, sort_keys=True) + "\n",
        "chimeras.fasta": "".join(f">{row['record_id']}\n{seq}\n" for row, seq in entries),
        "README.md": f"{PACKAGE_README}\n\n{batch_note}\n\n## Input coverage\n\n{notes}\n",
        "REPORT.md": report,
    }.items():
        (output / name).write_text(content, encoding="utf-8", newline="\n")
    return len(selected)


PACKAGE_README = """# AlphaFold handoff

Use each FASTA record as an independent single-chain protein input. For each chimera,
predict its monomer and run both linked parent monomers with the same model version,
MSA and template policies, recycles, and seeds. In ColabFold, use the FASTA as a batch
of separate monomers with `colabfold_batch chimeras.fasta predictions`.
In AlphaFold, submit one single-protein job per record. Keep
the FASTA IDs in the result filenames. The sequences are the scorer windows,
including up to 30 residues of context on each side of the Pfam domain.

For ETS domains, the preferred follow-up is AlphaFold 3 with one protein chain and
a double-stranded DNA target. Choose a validated ETS binding site for the comparison
and use the same duplex and settings for the chimera and both parent complexes.
In the AF3 JSON, use the FASTA ID as the job name and the unmodified FASTA sequence
as protein chain A. For the duplex add two DNA entries, B and C, each written 5′
to 3′ and reverse-complementary to one another. Record both strands and the settings
with the results.
[AlphaFold 3 input format](https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md)

Compare fold and confidence around the junction and any indel with the parent
controls. A confident fold for a near-identical paralog chimera is weak evidence
for a genuine fusion, DNA binding, or preserved function.

## AlphaFold Server batches

Upload each `alphafold_server_day_XX.json` using the JSON upload control in the
[AlphaFold Server](https://alphafoldserver.com/) web UI, then submit the jobs.
Each file contains at most the configured jobs per day (default 30; maximum 100);
each job still consumes quota. Chimeras come first, followed by parent controls.
The [About page](https://alphafoldserver.com/about) and [EMBL-EBI training](https://www.ebi.ac.uk/training/online/courses/alphafold/alphafold-3-and-alphafold-server/alphafold-server-your-gateway-to-alphafold-3/)
say 30 jobs per day, while the [Guides page](https://alphafoldserver.com/faq) still
says 20. Use the in-product job counter as authoritative. The FAQ at the time of export
reports a midnight UK time reset; check the in-product counter.
Chimera and parent jobs may run on different days; a server model update between
submissions could compromise the matched-model comparison. Record model versions.

These batches contain monomers only. For ETS protein-DNA jobs
(chim_e37f8e6307348429, FLI1::ERG, PF00178), **DNA PLACEHOLDER: supply a validated
ETS binding site and its reverse complement**;
no DNA sequence is provided here. These additional jobs also consume quota.
The [Output Terms](https://alphafoldserver.com/output-terms) restrict outputs to
non-commercial use and prohibit their use to train structure-prediction models or
in docking or screening tools. Review the terms before use.

## Glossary

- **Pilot and screen** — The pilot is the initial survey of cancer fusion calls.
  The screen classifies whether the predicted fusion crosses a shared Pfam protein
  domain and can produce an in-frame chimeric sequence.
- **Scorer** — The sequence assessment compares the chimera and parents using
  Pfam HMMs, UniProt annotations, and available parent structural models.
- **Sequence tiers** — `likely_intact` indicates evidence for preserving the
  domain, `likely_broken` indicates evidence for disruption, `uncertain` indicates
  mixed or inconclusive evidence, and `not_assessed` indicates insufficient input
  for a tier. These are heuristic classifications.
- **Artefact flags** — These checks identify explanations such as paralog
  misalignment, repetitive breakpoints, or recurrence in normal samples.
  `pass` means the assessed check did not flag the observation, `flagged` means
  it did, and `not_assessed` means the check could not be evaluated.
- **SCHEMA-style contacts** — These counts estimate disrupted residue contacts
  by projecting contacts from each parent structure onto the aligned chimera.

## Manifest columns

Both manifests contain the same rows and string values. Each FASTA record has
one row. A parent control is linked to its own chimera even if its sequence also
appears in another triplet.

- `record_id` — Exact FASTA header. Parent IDs append a side suffix to the scorer record ID.
- `record_type` — `chimera`, `parent_5p`, or `parent_3p`.
- `source_record_id`, `source_run`, `sequence_id` — Committed scorer row ID, input dataset, and
  scorer sequence-group ID.
- `selection_reason` — `pcawg_dna_event` marks PCAWG DNA records; `shortlist` takes
  precedence over `named_case`. Other rows
  use `explicit_id` or `filter` according to how they were selected. Parent controls
  inherit the reason from their chimera.
- `cohorts` — Semicolon-delimited cohorts supporting the source chimera.
- `n_samples` — Distinct supporting samples (deduplicated across matching TARGET call sets)
  for pilot rows; PCAWG rows count donors.
- `max_split_reads_one_sample`, `total_split_reads_over_samples` — Maximum split reads in one
  sample and sum of per-sample maxima.
- `five_prime_gene`, `three_prime_gene` — Ordered genes of the source chimera, including on
  parent control rows.
- `five_prime_transcript`, `three_prime_transcript` — Transcript IDs used for the two
  parent translations. Each row carries both IDs.
- `uniprot_5p`, `uniprot_3p` — UniProt accessions from the scorer for the two parents.
- `pfam_family`, `hmm_name`, `hmm_accession` — Pfam family ID, HMM name, and versioned HMM
  accession.
- `junction_class` — Junction classification from the screen.
- `window_start` — 1-based start of the FASTA window in the full translated fusion
  or parent protein. Add `window_start - 1` to a FASTA-local index to map it back.
- `junction_index` — 1-based index in the exported FASTA of the last 5′ residue, including a
  hybrid codon residue when present.
- `inserted_ranges` — Inclusive 1-based ranges in the FASTA, separated by semicolons. `none`
  means the scorer alignment placed no junction insertion or duplication. An inserted range
  can start at the junction residue itself when that residue comes from a hybrid codon.
- `aligned_inserted_residues` — Number of inserted or duplicated residues the scorer
  places at the junction.
- `aligned_deleted_5p`, `aligned_deleted_3p` — Number of residues missing at the junction
  from each parent in the scorer alignment.
- `aligned_deleted_columns` — Number of missing columns at the junction in the scorer's parent
  alignment.
- `pilot_indel_residues` — Signed indel estimate from the relevant pilot or PCAWG DNA screen
  (positive for insertion or duplication, negative for deletion). This estimate can differ
  from the scorer alignment.
- `parent_5p_id`, `parent_3p_id` — FASTA record IDs for the two matched parent controls.
- `tier` — Committed heuristic sequence tier for the chimera.
- `key_annotation_status_5p`, `key_annotation_status_3p`, `key_features_assessed` — Per-parent
  annotation lookup status and whether both parents were assessed.
- `key_retained`, `key_conserved`, `key_swapped`, `key_altered`, `key_unresolved`, `key_lost` —
  Counts of UniProt features in each scorer outcome.
- `schema_E_5p`, `schema_E_3p` — SCHEMA-style broken-contact counts relative to the individual
  parents.
- `paralog_sequence_flag_counts` — paralog-sequence explainability flag.
- `genomic_similarity_flag_counts` — genomic similarity near the breakpoint flag.
- `breakpoint_repeat_flag_counts` — breakpoint repeat flag.
- `sample_burden_flag_counts` — donor or sample burden of paralog calls flag.
- `read_evidence_flag_counts` — read evidence flag.
- `normal_recurrence_flag_counts` — normal-sample recurrence flag.

Flag and indel fields derive from the relevant pilot or PCAWG DNA screen.
Flag columns carry the scorer's comma-delimited status counts across observations,
including any `not_assessed` counts. A `not_applicable` status is untested.
`not_assessed` denotes missing data or failed lookups. `n/a` marks fields that do
not apply to parent controls. Cohort, support and gene fields on parent rows describe the source
fusion's evidence."""
