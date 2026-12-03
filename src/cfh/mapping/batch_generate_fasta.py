"""src/cfh/mapping/batch_generate_fasta.py

Batch processes a gene-specific results.tsv file to export cropped FASTAs for
all in-frame fusion variants.

Example command:
python -m cfh.mapping.batch_generate_fasta \
  --target_gene BRAF \
  --out_dir runs/batch_fastas/ \
  --results_file \
    runs/cohort-scan_msk_impact_50k_2026_20261029T155229Z/cohort_scan/gene_reports/braf/results.tsv
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import sys

import pandas as pd

from cfh.mapping.generate_fasta import prediction_to_cropped_fasta
from cfh.mapping.junction_translation import predict_junction
from cfh.mapping.transcript_models import (
    TranscriptModelSource,
    source_annotated_transcripts,
)


def extract_breakpoints(source_text: str) -> tuple[int, int] | None:
  """Extracts the two genomic breakpoints from the HGVS rearrangement string.

  Note: Coordinates in the annotation are ordered by chromosome, not 5'/3' role.
  Example string:
    ABCC1 (NM_004996) - BRAF (NM_004333) rearrangement:
    t(7,16)(q34,p13.11)(chr7:g.140493152::chr16:g.16116105) | Protein Fusion:
    in frame
  """
  pattern = (
      r"chr(?:[1-9]|1\d|2[0-2]|[XYM]):g\.(\d+)"
      r"::chr(?:[1-9]|1\d|2[0-2]|[XYM]):g\.(\d+)"
  )
  match = re.search(pattern, source_text)
  if match:
    return int(match.group(1)), int(match.group(2))
  return None


def batch_process_gene_report(
    results_path: str,
    output_dir: str,
    target_gene: str,
    upstream: int = 100,
    downstream: int = 150,
    build: str = "GRCh37",
):
  """Parses a gene-level results.tsv and exports FASTAs for valid fusions."""
  out_path = Path(output_dir)
  out_path.mkdir(parents=True, exist_ok=True)

  print(f"Reading results file: {results_path}...")
  df = pd.read_csv(results_path, sep="\t")

  # Filter for in-frame fusions only
  in_frame_df = df[df["frame_status"] == "in-frame"]
  print(f"Found {len(in_frame_df)} in-frame fusion events.")

  # Initialize Transcript Loader
  source = TranscriptModelSource(genome_build=build)
  success_count = 0

  for idx, row in in_frame_df.iterrows():
    partner = row["partner_gene"]
    role = row["target_role"]
    target_break = int(row["breakpoint_genomic"])

    # Attempt to parse partner coordinate from the source annotation text
    source_text = str(row.get("source_annotation_text", ""))
    parsed_breaks = extract_breakpoints(source_text)

    # Fallback to coordinate mapping if we have it, or use standard lookups
    partner_break = None
    if parsed_breaks:
      bp1, bp2 = parsed_breaks
      # Coordinates are listed in chromosome order, not 5'/3' order.
      # Pick whichever coordinate does not belong to target_gene.
      if bp1 == target_break and bp2 != target_break:
        partner_break = bp2
      elif bp2 == target_break and bp1 != target_break:
        partner_break = bp1
      elif bp1 == target_break and bp2 == target_break:
        partner_break = bp1
    else:
      # Fallback: For BRAF-SND1, we know the GRCh37 coordinate!
      if target_gene == "BRAF" and partner == "SND1":
        partner_break = 127357391

    if partner_break is None:
      print(
          f"⚠️ Skipping event {row['event_id']} ({target_gene}-{partner}): "
          f"Could not automatically resolve partner breakpoint from annotation."
      )
      continue

    # Determine 5' vs 3' genes and breakpoints based on the role
    if role == "five_prime":
      gene_5p, break_5p = target_gene, target_break
      gene_3p, break_3p = partner, partner_break
    else:
      gene_5p, break_5p = partner, partner_break
      gene_3p, break_3p = target_gene, target_break

    print(
        f"\nProcessing {gene_5p}:{gene_3p} at ({break_5p}, {break_3p}) "
        f"[Event: {row['event_id']}]..."
    )

    try:
      # Resolve Transcripts using annotated accessions from the fusion string
      res_5 = source.resolve(
          gene_5p, source_annotated_transcripts(source_text, gene_5p)
      )
      model_5, problem_5 = source.model(res_5)

      res_3 = source.resolve(
          gene_3p, source_annotated_transcripts(source_text, gene_3p)
      )
      model_3, problem_3 = source.model(res_3)

      if problem_5 or not model_5:
        print(
            f"⚠️ Skipping: Missing 5' transcript model for {gene_5p}: "
            f"{problem_5}"
        )
        continue
      if problem_3 or not model_3:
        print(
            f"⚠️ Skipping: Missing 3' transcript model for {gene_3p}: "
            f"{problem_3}"
        )
        continue

      # Run Prediction
      pred = predict_junction(
          five_prime_gene=gene_5p,
          five_prime_breakpoint=break_5p,
          five_prime_transcript=model_5,
          three_prime_gene=gene_3p,
          three_prime_breakpoint=break_3p,
          three_prime_transcript=model_3,
          genome_build=build,
          coordinate_convention="both_breakpoint_bases_retained",
      )

      # Generate Cropped FASTA
      fasta_str = prediction_to_cropped_fasta(
          pred, upstream_window=upstream, downstream_window=downstream
      )

      # Write out file
      filename = f"{gene_5p}_{gene_3p}_{break_5p}_{break_3p}.fasta"
      with open(out_path / filename, "w") as f:
        f.write(fasta_str + "\n")

      print(f"🚀 Generated {filename}")
      success_count += 1

    except Exception as e:
      print(f"❌ Failed to process {gene_5p}:{gene_3p}: {e}")

  print(
      f"\n🎉 Batch run complete. Successfully exported {success_count} "
      f"FASTAs to '{output_dir}'."
  )


if __name__ == "__main__":
  parser = argparse.ArgumentParser(
      description="Batch generate fusion FASTAs from a gene report"
  )
  parser.add_argument(
      "--results_file", required=True, help="Path to the results.tsv file"
  )
  parser.add_argument(
      "--target_gene", required=True, help="Target gene (e.g. BRAF)"
  )
  parser.add_argument(
      "--out_dir", default="runs/batch_fastas", help="Output directory"
  )
  args = parser.parse_args()

  batch_process_gene_report(
      args.results_file, args.out_dir, target_gene=args.target_gene
  )