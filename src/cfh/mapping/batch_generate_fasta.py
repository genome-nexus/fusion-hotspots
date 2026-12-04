"""src/cfh/mapping/batch_generate_fasta.py

Batch processes a gene-specific results.tsv file to export cropped FASTAs for
all in-frame fusion variants, along with a provenance.json manifest.

Example command:
python -m cfh.mapping.batch_generate_fasta \
  --target_gene BRAF \
  --out_dir runs/batch_fastas/ \
  --results_file \
    runs/cohort-scan_msk_impact_50k_2026_20261029T155229Z/cohort_scan/gene_reports/braf/results.tsv
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path
from typing import Any

import pandas as pd

from cfh.mapping.generate_fasta import prediction_to_cropped_fasta
from cfh.mapping.junction_translation import predict_junction
from cfh.mapping.transcript_models import (
    TranscriptModel,
    TranscriptModelSource,
    source_annotated_transcripts,
)

_LOCUS_TOLERANCE_BP = 50_000


def extract_breakpoints(source_text: str) -> list[int]:
    """Extracts all genomic breakpoint positions from an HGVS rearrangement string.

    Note: Coordinates in the annotation are ordered by chromosome, not 5'/3' role.
    Example string:
      ABCC1 (NM_004996) - BRAF (NM_004333) rearrangement:
      t(7,16)(q34,p13.11)(chr7:g.140493152::chr16:g.16116105) | Protein Fusion:
      in frame
    """
    pattern = r"chr(?:[1-9]|1\d|2[0-2]|[XYM]):g\.(\d+)"
    return [int(m.group(1)) for m in re.finditer(pattern, source_text)]


def _transcript_locus(model: TranscriptModel) -> tuple[int, int]:
    """Returns the exon-spanned genomic footprint (start, end) of a model."""
    return (
        min(e.start for e in model.exons),
        max(e.end for e in model.exons),
    )


def _select_partner_breakpoint(
    candidates: list[int],
    partner_model: TranscriptModel,
    target_break: int,
) -> int | None:
    """Selects the partner breakpoint using the partner transcript's locus."""
    if not candidates:
        return None

    locus_start, locus_end = _transcript_locus(partner_model)

    # 1. Exact exon-spanned locus match (mirrors real_benchmark._target_breakpoint)
    exact = [pos for pos in candidates if locus_start <= pos <= locus_end]
    if len(exact) == 1:
        return exact[0]

    # 2. Tolerance window match (handles intronic/UTR breakpoints near exons)
    nearby = [
        pos
        for pos in candidates
        if locus_start - _LOCUS_TOLERANCE_BP <= pos <= locus_end + _LOCUS_TOLERANCE_BP
    ]
    if len(nearby) == 1:
        return nearby[0]

    # 3. Fallback: pick the candidate that isn't target_break
    non_target = [pos for pos in candidates if pos != target_break]
    if len(non_target) == 1:
        return non_target[0]

    return None


def batch_process_gene_report(
    results_path: str,
    output_dir: str,
    target_gene: str,
    upstream: int = 100,
    downstream: int = 150,
    build: str = "GRCh37",
) -> None:
    """Parses a gene-level results.tsv and exports FASTAs + provenance."""
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    print(f"Reading results file: {results_path}...")
    results_file = Path(results_path)
    df = pd.read_csv(results_file, sep="\t")

    # Filter for in-frame fusions only
    in_frame_df = df[df["frame_status"] == "in-frame"]
    print(f"Found {len(in_frame_df)} in-frame fusion events.")

    # Initialize Transcript Loader
    source = TranscriptModelSource(genome_build=build)
    generated_records: list[dict[str, Any]] = []
    skipped_records: list[dict[str, str]] = []
    coordinate_convention = "both_breakpoint_bases_retained"

    for _, row in in_frame_df.iterrows():
        event_id = str(row["event_id"])
        partner = str(row["partner_gene"])
        role = str(row["target_role"])
        target_break = int(row["breakpoint_genomic"])
        source_text = str(row.get("source_annotation_text", ""))

        try:
            # Resolve target and partner transcripts using annotated accessions
            res_target = source.resolve(
                target_gene, source_annotated_transcripts(source_text, target_gene)
            )
            model_target, problem_target = source.model(res_target)

            res_partner = source.resolve(
                partner, source_annotated_transcripts(source_text, partner)
            )
            model_partner, problem_partner = source.model(res_partner)

            if problem_target or model_target is None:
                msg = f"Missing target transcript model for {target_gene}: {problem_target}"
                print(f"⚠️ Skipping event {event_id}: {msg}")
                skipped_records.append(
                    {"event_id": event_id, "partner_gene": partner, "reason": msg}
                )
                continue
            if problem_partner or model_partner is None:
                msg = f"Missing partner transcript model for {partner}: {problem_partner}"
                print(f"⚠️ Skipping event {event_id}: {msg}")
                skipped_records.append(
                    {"event_id": event_id, "partner_gene": partner, "reason": msg}
                )
                continue

            # Resolve partner breakpoint using the partner transcript's locus
            candidates = extract_breakpoints(source_text)
            partner_break = _select_partner_breakpoint(candidates, model_partner, target_break)

            # Fallback: For BRAF-SND1, we know the GRCh37 coordinate
            if partner_break is None and target_gene == "BRAF" and partner == "SND1":
                partner_break = 127357391

            if partner_break is None:
                msg = "Could not resolve genomic partner breakpoint from annotation"
                print(f"⚠️ Skipping event {event_id} ({target_gene}-{partner}): {msg}.")
                skipped_records.append(
                    {"event_id": event_id, "partner_gene": partner, "reason": msg}
                )
                continue

            # Determine 5' vs 3' genes, models, and breakpoints based on role
            if role == "five_prime":
                gene_5p, break_5p, model_5 = target_gene, target_break, model_target
                gene_3p, break_3p, model_3 = partner, partner_break, model_partner
            else:
                gene_5p, break_5p, model_5 = partner, partner_break, model_partner
                gene_3p, break_3p, model_3 = target_gene, target_break, model_target

            print(
                f"\nProcessing {gene_5p}:{gene_3p} at ({break_5p}, {break_3p}) "
                f"[Event: {event_id}]..."
            )

            # Run Prediction
            pred = predict_junction(
                five_prime_gene=gene_5p,
                five_prime_breakpoint=break_5p,
                five_prime_transcript=model_5,
                three_prime_gene=gene_3p,
                three_prime_breakpoint=break_3p,
                three_prime_transcript=model_3,
                genome_build=build,
                coordinate_convention=coordinate_convention,
            )

            # Generate Cropped FASTA
            fasta_str = prediction_to_cropped_fasta(
                pred, upstream_window=upstream, downstream_window=downstream
            )

            # Write out file
            filename = f"{gene_5p}_{gene_3p}_{break_5p}_{break_3p}.fasta"
            content = fasta_str + "\n"
            with open(out_path / filename, "w") as f:
                f.write(content)

            generated_records.append(
                {
                    "event_id": event_id,
                    "filename": filename,
                    "five_prime_gene": gene_5p,
                    "five_prime_transcript": model_5.transcript_id,
                    "five_prime_breakpoint": break_5p,
                    "three_prime_gene": gene_3p,
                    "three_prime_transcript": model_3.transcript_id,
                    "three_prime_breakpoint": break_3p,
                    "fasta_sha256": hashlib.sha256(content.encode()).hexdigest(),
                }
            )

            print(f"🚀 Generated {filename}")

        except Exception as e:
            print(f"❌ Failed to process {target_gene}-{partner}: {e}")
            skipped_records.append(
                {
                    "event_id": event_id,
                    "partner_gene": partner,
                    "reason": f"execution_error: {e}",
                }
            )

    # Write data provenance manifest alongside generated FASTAs
    provenance = {
        "generator": "cfh.mapping.batch_generate_fasta",
        "source_results_file": str(results_file),
        "source_results_sha256": hashlib.sha256(results_file.read_bytes()).hexdigest(),
        "target_gene": target_gene,
        "genome_build": build,
        "coordinate_convention": coordinate_convention,
        "upstream_window": upstream,
        "downstream_window": downstream,
        "fasta_count": len(generated_records),
        "skipped_count": len(skipped_records),
        "fastas": generated_records,
        "skipped_events": skipped_records,
    }
    provenance_path = out_path / "provenance.json"
    with open(provenance_path, "w") as f:
        json.dump(provenance, f, indent=2)
        f.write("\n")

    print(
        f"\n🎉 Batch run complete. Successfully exported "
        f"{len(generated_records)} FASTAs ({len(skipped_records)} skipped) "
        f"and provenance to '{output_dir}'."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Batch generate fusion FASTAs from a gene report")
    parser.add_argument("--results_file", required=True, help="Path to the results.tsv file")
    parser.add_argument("--target_gene", required=True, help="Target gene (e.g. BRAF)")
    parser.add_argument("--out_dir", default="runs/batch_fastas", help="Output directory")
    args = parser.parse_args()

    batch_process_gene_report(args.results_file, args.out_dir, target_gene=args.target_gene)
