"""src/cfh/mapping/generate_fasta.py

Generates windowed FASTA files for AlphaFold from JunctionPrediction objects.
"""

from __future__ import annotations

import argparse
import sys
from typing import Any

from cfh.mapping.junction_translation import predict_junction
from cfh.mapping.transcript_models import TranscriptModelSource


def prediction_to_cropped_fasta(
    pred: Any,
    upstream_window: int = 100,
    downstream_window: int | None = 150,
) -> str:
    """Crops a chimeric sequence around the fusion junction and formats as FASTA."""
    # 1. Pull the full translated protein sequence
    full_seq = getattr(pred, "chimeric_protein", "")
    if not full_seq:
        no_product_reason = getattr(pred, "no_product_reason", "Unknown")
        raise ValueError(
            "No chimeric protein sequence found!\n"
            f"Reason: {no_product_reason}\n"
            "Check if your genomic breakpoint coordinates hit an exon/CDS!"
        )

    # 2. Identify the exact junction split point (0-indexed)
    junction_idx = getattr(pred, "five_prime_last_residue", 0)
    if junction_idx == 0:
        raise ValueError(
            "Could not resolve valid junction split index from 5' last residue."
        )

    # 3. Calculate cropping windows around the junction
    start_idx = max(0, junction_idx - upstream_window)
    end_idx = (
        min(len(full_seq), junction_idx + downstream_window)
        if downstream_window is not None
        else len(full_seq)
    )

    # 4. Crop the sequence and find the new local junction index
    cropped_seq = full_seq[start_idx:end_idx]
    local_junction = junction_idx - start_idx

    # 5. Build clean, descriptive header using the exact attributes
    header = (
        f">{pred.five_prime_gene}_{pred.three_prime_gene}_junction"
        f"|junction_aa_idx={local_junction}"
        f"|crop_bounds={start_idx + 1}-{end_idx}"
        f"|frame_status={getattr(pred, 'frame_status', 'unknown')}"
        f"|len={len(cropped_seq)}"
    )

    # 6. Format sequence into standard 60-character FASTA lines
    lines = [header]
    for i in range(0, len(cropped_seq), 60):
        lines.append(cropped_seq[i : i + 60])

    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate cropped FASTA for fusion"
    )
    parser.add_argument("--gene5", required=True, help="5' gene symbol")
    parser.add_argument(
        "--break5", required=True, type=int, help="5' breakpoint coordinate"
    )
    parser.add_argument(
        "--tx5",
        default=None,
        help="Optional 5' transcript accession (e.g. NM_004996)",
    )
    parser.add_argument("--gene3", required=True, help="3' gene symbol")
    parser.add_argument(
        "--break3", required=True, type=int, help="3' breakpoint coordinate"
    )
    parser.add_argument(
        "--tx3",
        default=None,
        help="Optional 3' transcript accession (e.g. NM_004333)",
    )
    parser.add_argument(
        "--upstream",
        type=int,
        default=100,
        help="AA upstream of junction to keep",
    )
    parser.add_argument(
        "--downstream",
        type=int,
        default=150,
        help="AA downstream of junction to keep",
    )
    parser.add_argument(
        "--build",
        default="GRCh37",
        help="Genome build (e.g. GRCh37, GRCh38)",
    )
    parser.add_argument(
        "-o", "--out", default=None, help="Output FASTA path (defaults to stdout)"
    )

    args = parser.parse_args()

    print(f"Initializing TranscriptModelSource for build {args.build}...")
    source = TranscriptModelSource(genome_build=args.build)

    # Step 1: Resolve 5' TranscriptModel
    print(f"Resolving transcript model for 5' partner: {args.gene5}...")
    res_5p = source.resolve(args.gene5, [args.tx5] if args.tx5 else [])
    model_5p, problem_5p = source.model(res_5p)
    if problem_5p or model_5p is None:
        print(
            f"❌ Error loading 5' transcript for {args.gene5}: {problem_5p}",
            file=sys.stderr,
        )
        sys.exit(1)

    # Step 2: Resolve 3' TranscriptModel
    print(f"Resolving transcript model for 3' partner: {args.gene3}...")
    res_3p = source.resolve(args.gene3, [args.tx3] if args.tx3 else [])
    model_3p, problem_3p = source.model(res_3p)
    if problem_3p or model_3p is None:
        print(
            f"❌ Error loading 3' transcript for {args.gene3}: {problem_3p}",
            file=sys.stderr,
        )
        sys.exit(1)

    print(
        f"Predicting junction for {args.gene5}:{args.gene3} at "
        f"({args.break5}, {args.break3})..."
    )

    try:
        pred = predict_junction(
            five_prime_gene=args.gene5,
            five_prime_breakpoint=args.break5,
            five_prime_transcript=model_5p,
            three_prime_gene=args.gene3,
            three_prime_breakpoint=args.break3,
            three_prime_transcript=model_3p,
            genome_build=args.build,
            coordinate_convention="both_breakpoint_bases_retained",
        )

        fasta_str = prediction_to_cropped_fasta(
            pred, upstream_window=args.upstream, downstream_window=args.downstream
        )

        if args.out:
            with open(args.out, "w") as f:
                f.write(fasta_str + "\n")
            print(f"🚀 Success! FASTA written to {args.out}")
        else:
            print("\n" + fasta_str)

    except Exception as e:
        print(f"\n❌ Execution Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()