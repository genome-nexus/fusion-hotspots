#!/usr/bin/env python3
"""
Build the ready-to-run AlphaFold 3 (AF3) Parental ETS-DNA Benchmark package
for FLI1 (parent5), ERG (parent3), and gated FLI1::ERG (chimera).

Outputs under af3_ets_dna_benchmark/:
  - benchmark_spec.json (experimental panel, sequences, and quantitative gating rules)
  - af3_server_stage1_parents.json (14 AlphaFold Server jobs for two parents and seven duplexes)
  - af3_server_stage2_chimera_GATED.json (seven AlphaFold Server jobs for FLI1::ERG)
  - duplex_panel.tsv                  (tabular summary of the 7 DNA duplexes)
"""

from __future__ import annotations

import gzip
import json
import os
from pathlib import Path

import pandas as pd

BASE_RUNS = Path(os.environ.get("CFH_STRUCTURE_RUNS", Path(__file__).resolve().parents[2]))
PRED_DIR = BASE_RUNS / ".domain_structure_work/predictions/set_f6b2876d27c8"
OUT_DIR = Path(__file__).resolve().parents[1] / "af3_ets_dna_benchmark"

AA3TO1 = {
    "ALA": "A",
    "CYS": "C",
    "ASP": "D",
    "GLU": "E",
    "PHE": "F",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LYS": "K",
    "LEU": "L",
    "MET": "M",
    "ASN": "N",
    "PRO": "P",
    "GLN": "Q",
    "ARG": "R",
    "SER": "S",
    "THR": "T",
    "VAL": "V",
    "TRP": "W",
    "TYR": "Y",
}

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def extract_pdb_seq(job_id: str) -> str:
    p = PRED_DIR / job_id / "model.pdb.gz"
    seq = []
    with gzip.open(p, "rt") as f:
        for line in f:
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                seq.append(AA3TO1.get(line[17:20].strip(), "X"))
    return "".join(seq)


def make_af3_server_job(
    name: str, prot_seq: str, dna_fwd: str, dna_rev: str, seeds: list[int]
) -> dict:
    return {
        "name": name,
        "modelSeeds": seeds,
        "sequences": [
            {"proteinChain": {"sequence": prot_seq, "count": 1}},
            {"dnaSequence": {"sequence": dna_fwd, "count": 1}},
            {"dnaSequence": {"sequence": dna_rev, "count": 1}},
        ],
        "dialect": "alphafoldserver",
        "version": 1,
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    proteins = {
        "FLI1_parent5": {
            "model_id": "job_03a94fc9ca22fbb8",
            "uniprot": "Q01543",
            "role": "parent5",
            "full_modeled_seq": extract_pdb_seq("job_03a94fc9ca22fbb8"),
        },
        "ERG_parent3": {
            "model_id": "job_0d8ca49e544398c8",
            "uniprot": "P11308",
            "role": "parent3",
            "full_modeled_seq": extract_pdb_seq("job_0d8ca49e544398c8"),
        },
        "FLI1_ERG_chimera": {
            "model_id": "job_47c289e5003afbfe",
            "uniprot": "Q01543::P11308",
            "role": "chimera",
            "full_modeled_seq": extract_pdb_seq("job_47c289e5003afbfe"),
        },
    }
    # Match the crystallized 4IRI/5JVT span (residues 29–126 in parents, 29–133 in the chimera).
    # This lets users compare the minimal ETS domain with the exact PR #160 flanked construct.
    proteins["FLI1_parent5"]["minimal_ets_seq"] = proteins["FLI1_parent5"]["full_modeled_seq"][
        28:126
    ]
    proteins["ERG_parent3"]["minimal_ets_seq"] = proteins["ERG_parent3"]["full_modeled_seq"][28:126]
    proteins["FLI1_ERG_chimera"]["minimal_ets_seq"] = proteins["FLI1_ERG_chimera"][
        "full_modeled_seq"
    ][28:133]

    duplexes = [
        {
            "duplex_id": "pos_4IRI_12bp_GGAA",
            "class": "positive_high_affinity",
            "core_motif": "ACCGGAAGT",
            "fwd_5to3": "GACCGGAAGTGG",
            "rev_5to3": revcomp("GACCGGAAGTGG"),
            "length_bp": 12,
            "evidence": (
                "Crystal template 4IRI (Regan et al., PNAS 2013); canonical Class I ETS "
                "high-affinity consensus (Kd ~1-5 nM)."
            ),
        },
        {
            "duplex_id": "pos_5JVT_11bp_GGAA",
            "class": "positive_high_affinity",
            "core_motif": "ACCGGAAGT",
            "fwd_5to3": "GACCGGAAGTG",
            "rev_5to3": revcomp("GACCGGAAGTG"),
            "length_bp": 11,
            "evidence": (
                "Crystal template 5JVT (human FLI1 ETS-DNA complex); canonical high-affinity GGAA "
                "duplex."
            ),
        },
        {
            "duplex_id": "weak_GGAT_12bp",
            "class": "weak_point_mutant",
            "core_motif": "ACCGGATGT",
            "fwd_5to3": "GACCGGATGTGG",
            "rev_5to3": revcomp("GACCGGATGTGG"),
            "length_bp": 12,
            "evidence": (
                "A->T substitution at GGAA pos +4 (disrupts alpha3 Tyr354/341 contact); ~10-30x "
                "weaker binding in Wei et al. (Cell 2010) / Hollenhorst et al. PBMs."
            ),
        },
        {
            "duplex_id": "weak_GGTA_12bp",
            "class": "weak_point_mutant",
            "core_motif": "ACCGGTAGT",
            "fwd_5to3": "GACCGGTAGTGG",
            "rev_5to3": revcomp("GACCGGTAGTGG"),
            "length_bp": 12,
            "evidence": (
                "A->T substitution at GGAA pos +3; severe reduction in Class I ETS affinity."
            ),
        },
        {
            "duplex_id": "nonbind_GTAA_12bp",
            "class": "nonbinding_core_mutant",
            "core_motif": "ACCGTAAGT",
            "fwd_5to3": "GACCGTAAGTGG",
            "rev_5to3": revcomp("GACCGTAAGTGG"),
            "length_bp": 12,
            "evidence": (
                "G->T substitution at invariant GGAA pos +2; abolishes conserved alpha3 Arg350/337 "
                "bidentate H-bond to G6 O6/N7 (>100x loss)."
            ),
        },
        {
            "duplex_id": "neg_scrambled_12bp",
            "class": "nonbinding_control",
            "core_motif": "none",
            "fwd_5to3": "GACTCAGTCAGG",
            "rev_5to3": revcomp("GACTCAGTCAGG"),
            "length_bp": 12,
            "evidence": "GC-matched (58.3% GC) scrambled 12-mer lacking any GGA/TCC core.",
        },
        {
            "duplex_id": "neg_ATrich_12bp",
            "class": "nonbinding_control",
            "core_motif": "none",
            "fwd_5to3": "GATATTAATATC",
            "rev_5to3": revcomp("GATATTAATATC"),
            "length_bp": 12,
            "evidence": (
                "AT-rich (16.7% GC) non-ETS control duplex to test non-specific electrostatic DNA "
                "docking."
            ),
        },
    ]

    seeds = [1, 2, 3, 4, 5]
    stage1_jobs = []
    for pname in ("FLI1_parent5", "ERG_parent3"):
        pseq = proteins[pname]["minimal_ets_seq"]
        for d in duplexes:
            stage1_jobs.append(
                make_af3_server_job(
                    name=f"stage1_{pname}__{d['duplex_id']}",
                    prot_seq=pseq,
                    dna_fwd=d["fwd_5to3"],
                    dna_rev=d["rev_5to3"],
                    seeds=seeds,
                )
            )

    stage2_jobs = []
    cseq = proteins["FLI1_ERG_chimera"]["minimal_ets_seq"]
    for d in duplexes:
        stage2_jobs.append(
            make_af3_server_job(
                name=f"stage2_GATED_FLI1_ERG__{d['duplex_id']}",
                prot_seq=cseq,
                dna_fwd=d["fwd_5to3"],
                dna_rev=d["rev_5to3"],
                seeds=seeds,
            )
        )

    spec = {
        "benchmark_name": "AF3_Parental_ETS_DNA_Calibration_Before_FLI1_ERG",
        "rationale": (
            "Before interpreting AlphaFold 3 predictions of the FLI1::ERG chimera bound to DNA, "
            "parental FLI1 ETS and parental ERG ETS must be calibrated against measured "
            "high-affinity "
            "GGAA duplexes, point-mutant weak/nonbinding duplexes, and nonbinding controls. "
            "AF3 can occasionally assign high ipTM to non-specific electrostatic protein-DNA "
            "poses; "
            "Stage 1 gating verifies both geometric fidelity and sequence-specificity "
            "discrimination."
        ),
        "construct_choice": (
            "Minimal ETS domain (98 aa for parents FLI1/ERG, 105 aa for FLI1::ERG including the "
            "7-aa YYYDKNI duplication) "
            "matching the crystallized 4IRI/5JVT boundaries to avoid disordered N/C flanking tails "
            "confounding ipTM. "
            "Full PR #160 flanked sequences (143/150 aa) are also retained in `proteins` for "
            "optional sensitivity checks."
        ),
        "model_seeds": seeds,
        "proteins": proteins,
        "duplex_panel": duplexes,
        "gating_criteria_stage1_must_pass_before_stage2": {
            "gate_1_positive_confidence": {
                "applies_to": ["pos_4IRI_12bp_GGAA", "pos_5JVT_11bp_GGAA"],
                "min_mean_ipTM": 0.70,
                "max_mean_interface_PAE_A": 6.0,
                "min_ranking_score": 0.75,
                "requirement": "Both FLI1_parent5 and ERG_parent3 must pass across 5 seeds.",
            },
            "gate_2_crystal_contact_recovery": {
                "reference_templates": ["4IRI (ERG+12bp)", "5JVT (FLI1+11bp)"],
                "alpha3_Arg1_to_G6_O6_or_N7_max_A": 3.5,
                "alpha3_Arg2_to_G5_O6_or_N7_max_A": 3.5,
                "alpha3_Tyr1_to_A7_N6_max_A": 4.0,
                "max_interface_backbone_rmsd_A": 2.0,
                "requirement": (
                    "Top-ranked seed (and >=4/5 seeds) must recover canonical major-groove GGAA "
                    "readout."
                ),
            },
            "gate_3_positive_vs_nonbinding_separation": {
                "min_delta_ipTM_pos_minus_neg": 0.15,
                "max_delta_interface_PAE_pos_minus_neg_A": -3.0,
                "min_auroc_pos_vs_nonbind": 0.85,
                "failure_mode_guard": (
                    "If neg_scrambled_12bp or neg_ATrich_12bp achieves mean ipTM >= 0.70 with "
                    "<0.15 separation from "
                    "pos_4IRI_12bp_GGAA, AF3 lacks sequence-specificity discrimination here and "
                    "Stage 2 FLI1::ERG "
                    "binding claims must be withheld."
                ),
            },
            "gate_4_core_mutant_sensitivity": {
                "comparison": (
                    "pos_4IRI_12bp_GGAA vs nonbind_GTAA_12bp (and weak_GGAT_12bp / weak_GGTA_12bp)"
                ),
                "requirement": (
                    "Mean ipTM(pos_4IRI) > mean ipTM(nonbind_GTAA) and/or preserved Arg1/Arg2 "
                    "bidentate H-bond "
                    "exclusively on GGAA; weak_GGAT and weak_GGTA should rank intermediate or "
                    "below pos_4IRI."
                ),
            },
        },
        "stage2_chimera_interpretation_protocol": {
            "status": "GATED_ON_STAGE1_PASS",
            "questions_to_test_if_stage1_passes": [
                "Does FLI1::ERG retain ipTM and alpha3 Arg1/Arg2/Tyr1 GGAA readout comparable to "
                "FLI1 and ERG parents on pos_4IRI_12bp_GGAA?",
                "How does the 7-aa YYYDKNI tandem duplication (D95-K96-N97-I98-Y99-Y100-Y101) pack "
                "in the DNA-bound state—does it remain solvent-extruded or refold to restore the "
                "K96/K103 phosphate salt bridge?",
                "Does FLI1::ERG show altered specificity on weak_GGAT_12bp or weak_GGTA_12bp "
                "relative to parents?",
            ],
        },
        "files": {
            "stage1_af3_server_json": str(OUT_DIR / "af3_server_stage1_parents.json"),
            "stage2_af3_server_json_gated": str(OUT_DIR / "af3_server_stage2_chimera_GATED.json"),
            "duplex_panel_tsv": str(OUT_DIR / "duplex_panel.tsv"),
        },
    }

    with open(OUT_DIR / "benchmark_spec.json", "w") as f:
        json.dump(spec, f, indent=2)
    with open(OUT_DIR / "af3_server_stage1_parents.json", "w") as f:
        json.dump(stage1_jobs, f, indent=2)
    with open(OUT_DIR / "af3_server_stage2_chimera_GATED.json", "w") as f:
        json.dump(stage2_jobs, f, indent=2)
    pd.DataFrame(duplexes).to_csv(OUT_DIR / "duplex_panel.tsv", sep="\t", index=False)

    print(
        f"Built AF3 ETS-DNA benchmark: {len(stage1_jobs)} Stage 1 parent jobs, "
        f"{len(stage2_jobs)} gated Stage 2 chimera jobs."
    )


if __name__ == "__main__":
    main()
