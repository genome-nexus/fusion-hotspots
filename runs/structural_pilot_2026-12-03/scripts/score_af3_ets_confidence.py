#!/usr/bin/env python3
"""Summarize parental ETS–DNA confidence from extracted local AF3 job outputs."""

from __future__ import annotations

import argparse
import json
import math
import statistics
from pathlib import Path

PILOT = Path(__file__).resolve().parents[1]
SPEC = PILOT / "af3_ets_dna_benchmark" / "benchmark_spec.json"


def read_sample(path: Path, chains: list[str]) -> dict:
    summary = json.loads(path.read_text())
    matrix = summary["chain_pair_iptm"]
    ranking = float(summary["ranking_score"])
    if len(matrix) != 3 or any(len(row) != 3 for row in matrix):
        raise ValueError(f"{path}: expected one protein and two DNA chains")
    # Some outputs repeat chain IDs per token. Preserve their first-seen order.
    order = list(dict.fromkeys(summary.get("chain_ids", chains)))
    if set(order) != set(chains):
        raise ValueError(f"{path}: chain IDs do not match the requested chains")
    protein, forward, reverse = (order.index(chain) for chain in chains)
    scores = [float(matrix[protein][strand]) for strand in (forward, reverse)]
    if not math.isfinite(ranking) or any(not 0 <= score <= 1 for score in scores):
        raise ValueError(f"{path}: invalid ranking score or protein–DNA ipTM")
    return {
        "source": str(path),
        "ranking_score": ranking,
        "protein_forward_iptm": scores[0],
        "protein_reverse_iptm": scores[1],
        "mean_protein_dna_iptm": statistics.mean(scores),
    }


def score_job(directory: Path, seeds: list[int], chains: list[str]) -> dict:
    samples = {}
    missing_seeds = []
    for seed in seeds:
        paths = sorted(directory.glob(f"seed-{seed}_sample-*/*summary_confidences.json"))
        if not paths:
            missing_seeds.append(seed)
            continue
        samples[seed] = max(
            (read_sample(path, chains) for path in paths), key=lambda row: row["ranking_score"]
        )
    return {
        "seeds": samples,
        "missing_seeds": missing_seeds,
        "mean_iptm": (
            None
            if missing_seeds
            else statistics.mean(row["mean_protein_dna_iptm"] for row in samples.values())
        ),
    }


def compare_panel(jobs: dict, panel: list[dict]) -> dict:
    # Restrict the comparison to matched lengths. Treat each duplex as one
    # observation after averaging seeds, since seeds are technical replicates.
    matched = [row for row in panel if row["length_bp"] == 12]
    positives = [row["duplex_id"] for row in matched if row["class"] == "positive_high_affinity"]
    controls = [row["duplex_id"] for row in matched if row["class"].startswith("nonbinding")]
    weak = [row["duplex_id"] for row in matched if row["class"] == "weak_point_mutant"]
    if not positives or not controls:
        raise ValueError("the matched-length panel requires positive and negative controls")
    scores = {name: jobs[name]["mean_iptm"] for name in positives + controls + weak}
    if any(value is None for value in scores.values()):
        return {"status": "incomplete", "duplex_mean_iptm": scores}
    positive_scores = [scores[name] for name in positives]
    control_scores = [scores[name] for name in controls]
    wins = [
        1 if positive > control else 0.5 if positive == control else 0
        for positive in positive_scores
        for control in control_scores
    ]
    return {
        "status": "assessed",
        "duplex_mean_iptm": scores,
        "positive_minus_control_mean_iptm": (
            statistics.mean(positive_scores) - statistics.mean(control_scores)
        ),
        "positive_vs_control_duplex_auroc": statistics.mean(wins),
        "positive_duplex_count": len(positives),
        "control_duplex_count": len(controls),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="directory containing local AF3 job directories")
    parser.add_argument(
        "--chains",
        nargs=3,
        default=["A", "B", "C"],
        metavar=("PROTEIN", "FORWARD_DNA", "REVERSE_DNA"),
    )
    args = parser.parse_args()
    if len(set(args.chains)) != 3:
        parser.error("provide three distinct chain IDs")
    if not args.results.is_dir():
        parser.error("results must be an existing directory")

    spec = json.loads(SPEC.read_text())
    panel = spec["duplex_panel"]
    report = {
        "assessment": "confidence_only",
        "stage2_status": "unresolved",
        "chains": args.chains,
        "parents": {},
    }
    directories = {
        path.name.casefold(): path for path in sorted(args.results.iterdir()) if path.is_dir()
    }
    try:
        for parent, protein in spec["proteins"].items():
            if protein["role"] == "chimera":
                continue
            jobs = {}
            for duplex in panel:
                name = duplex["duplex_id"]
                job_name = f"stage1_{parent}__{name}"
                directory = directories.get(job_name.casefold(), args.results / job_name)
                jobs[name] = score_job(directory, spec["model_seeds"], args.chains)
            report["parents"][parent] = {"jobs": jobs, "matched_12bp": compare_panel(jobs, panel)}
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.error(str(error))
    if not any(
        job["seeds"] for parent in report["parents"].values() for job in parent["jobs"].values()
    ):
        parser.error("no per-seed parental AF3 summaries found")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
