#!/usr/bin/env python3
"""Search structural neighbors for the pilot fusion and parent models."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

PILOT = Path(__file__).resolve().parents[1]
FIELDS = "query target qlen tlen qstart qend tstart tend evalue bits qaln taln".split()


def query_models() -> dict[str, dict]:
    pilot = json.loads((PILOT / "pilot_summary.json").read_text())
    queries = {}
    for fusion, comparisons in pilot.items():
        if fusion == "inventory":
            continue
        for row in comparisons:
            meta = {
                "fusion": fusion,
                "role": row["role"],
                "length": row["model_length"],
                "junction": row["junction_model_resseq"],
            }
            previous = queries.setdefault(row["model_id"], meta)
            if previous != meta:
                raise ValueError(f"Conflicting metadata for {row['model_id']}")
    return queries


def write_query(source: Path, output: Path, length: int) -> str:
    raw = gzip.decompress(source.read_bytes())
    ca = [
        (line[21:22], int(line[22:26]), line[26:27])
        for line in raw.splitlines()
        if line.startswith(b"ATOM  ") and line[12:16].strip() == b"CA"
    ]
    if not ca or ca != [(ca[0][0], i, b" ") for i in range(1, length + 1)]:
        raise ValueError(f"{source}: expected one chain with sequential residue numbering")
    output.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


def annotate_hit(row: dict, meta: dict, flank: int) -> dict:
    qlen, tlen, qstart, qend, tstart, tend = (int(row[field]) for field in FIELDS[2:8])
    qaln, taln = row["qaln"], row["taln"]
    evalue, bits = float(row["evalue"]), float(row["bits"])
    if (
        qlen != meta["length"]
        or not 1 <= qstart <= qend <= qlen
        or not 1 <= tstart <= tend <= tlen
        or len(qaln) != len(taln)
        or sum(aa != "-" for aa in qaln) != qend - qstart + 1
        or sum(aa != "-" for aa in taln) != tend - tstart + 1
        or not math.isfinite(evalue)
        or evalue < 0
        or not math.isfinite(bits)
    ):
        raise ValueError(f"Inconsistent Foldseek alignment for {row['query']} vs {row['target']}")
    paired = []
    qpos = qstart - 1
    for query_aa, target_aa in zip(qaln, taln, strict=True):
        qpos += query_aa != "-"
        if query_aa != "-" and target_aa != "-":
            paired.append(qpos)
    junction = meta["junction"]
    left = right = spans = None
    if junction is not None:
        left = sum(junction - flank <= pos < junction for pos in paired)
        right = sum(junction <= pos < junction + flank for pos in paired)
        spans = left >= flank and right >= flank
    return {
        "target": row["target"],
        "evalue": evalue,
        "bits": bits,
        "query_start": qstart,
        "query_end": qend,
        "target_start": tstart,
        "target_end": tend,
        "paired_residues": len(paired),
        "query_paired_fraction": len(paired) / qlen,
        "target_paired_fraction": len(paired) / tlen,
        "junction_left_paired": left,
        "junction_right_paired": right,
        "spans_junction": spans,
    }


def read_hits(raw: Path, queries: dict, flank: int) -> dict:
    hits = {model: [] for model in queries}
    with raw.open(newline="") as handle:
        for line, values in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(values) != len(FIELDS):
                raise ValueError(f"{raw}:{line}: unexpected column count")
            row = dict(zip(FIELDS, values, strict=True))
            query = Path(row["query"]).stem
            if query not in queries:
                raise ValueError(f"{raw}:{line}: unrecognized query {row['query']}")
            hits[query].append(annotate_hit(row, queries[query], flank))
    return {
        query: {
            **queries[query],
            "hit_count": len(rows),
            "top_hit": rows[0] if rows else None,
            "top_junction_spanning_hit": next((row for row in rows if row["spans_junction"]), None),
            "hits": rows,
        }
        for query, rows in hits.items()
    }


def cohort_rows(metrics: Path, queries: dict) -> list[dict]:
    """Join evidence to #160 records using the exact fusion and model triplet."""
    rows = []
    matched_models = set()
    with gzip.open(metrics, "rt", newline="") as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            chimera_id = record["chimera_job"]
            if chimera_id not in queries or queries[chimera_id]["role"] != "chimera":
                continue
            fusion = record["fusion"]
            if queries[chimera_id]["fusion"] != fusion:
                continue
            evidence = {
                "record_id": record["record_id"],
                "fusion": fusion,
                "pfam_family": record["pfam_family"],
            }
            spanning = queries[chimera_id]["top_junction_spanning_hit"]
            evidence["chimera_top_junction_spanning_target"] = (
                spanning["target"] if spanning else None
            )
            for role in ("chimera", "parent5", "parent3"):
                model = record[f"{role}_job"]
                query = queries.get(model)
                if query is None or (query["fusion"], query["role"]) != (fusion, role):
                    raise ValueError(f"{record['record_id']}: unsupported {role} model {model}")
                hit = query["top_hit"]
                evidence.update(
                    {
                        f"{role}_job": model,
                        f"{role}_top_target": hit["target"] if hit else None,
                        f"{role}_top_paired_fraction": hit["query_paired_fraction"]
                        if hit
                        else None,
                        f"{role}_hit_count": query["hit_count"],
                    }
                )
            rows.append(evidence)
            matched_models.add(chimera_id)
    expected = {model for model, query in queries.items() if query["role"] == "chimera"}
    if matched_models != expected:
        raise ValueError(f"No #160 record found for {sorted(expected - matched_models)}")
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path, help="local Foldseek database or structure directory")
    parser.add_argument("output", type=Path, help="new directory for raw hits and summary")
    parser.add_argument(
        "--models", type=Path, default=PILOT.parent / "domain_structure_2026-11-13/models"
    )
    parser.add_argument(
        "--metrics",
        type=Path,
        default=PILOT.parent / "domain_structure_2026-11-13/domain_structure_metrics.tsv.gz",
        help="#160 record table used to join findings to the protein-level screen",
    )
    parser.add_argument("--foldseek", default="foldseek", help="path to the Foldseek executable")
    parser.add_argument("--max-evalue", type=float, default=0.001)
    parser.add_argument(
        "--database-label", required=True, help="target name and release or panel label"
    )
    parser.add_argument(
        "--junction-flank", type=int, default=5, help="paired residues required on each side"
    )
    args = parser.parse_args()
    if not math.isfinite(args.max_evalue) or args.max_evalue <= 0:
        parser.error("--max-evalue must be finite and positive")
    if args.junction_flank < 1:
        parser.error("--junction-flank must be positive")
    if args.output.exists():
        parser.error("output directory already exists")
    if not args.target.exists() and not Path(str(args.target) + ".dbtype").is_file():
        parser.error(f"target database or directory unavailable: {args.target}")
    try:
        queries = query_models()
        with tempfile.TemporaryDirectory() as temporary:
            scratch = Path(temporary)
            structures = scratch / "queries"
            structures.mkdir()
            for model, meta in queries.items():
                meta["pdb_sha256"] = write_query(
                    args.models / f"{model}.pdb.gz", structures / f"{model}.pdb", meta["length"]
                )
            raw = scratch / "foldseek.tsv"
            version = subprocess.check_output([args.foldseek, "version"], text=True).strip()
            subprocess.run(
                [
                    args.foldseek,
                    "easy-search",
                    str(structures),
                    str(args.target),
                    str(raw),
                    str(scratch / "tmp"),
                    "--format-output",
                    ",".join(FIELDS),
                    "-a",
                    "1",
                    "--alignment-type",
                    "2",
                    "-e",
                    str(args.max_evalue),
                    "-v",
                    "1",
                ],
                check=True,
            )
            summary = {
                "database": args.database_label,
                "target": str(args.target),
                "foldseek_version": version,
                "alignment_type": "local 3Di+AA",
                "max_evalue": args.max_evalue,
                "junction_required_paired_residues_per_side": args.junction_flank,
                "queries": read_hits(raw, queries, args.junction_flank),
            }
            records = cohort_rows(args.metrics, summary["queries"])
            args.output.mkdir(parents=True)
            with (args.output / "record_evidence.tsv").open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerows(records)
            shutil.copyfile(raw, args.output / "foldseek.tsv")
            (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
