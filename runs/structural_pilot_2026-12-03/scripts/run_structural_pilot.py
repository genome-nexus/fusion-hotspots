#!/usr/bin/env python3
"""
Structural pilot analysis for PR #160 (fusion-hotspots) local ColabFold models:
  1. Inventory all 71 local coordinate files + audit all junction-spanning kinase hits.
  2. LPO::MPO heme-pocket geometry vs 5MFA:A (human proMPO) & 2R5L:A (bovine LPO).
  3. PIM3::ULK1 ATP-pocket geometry vs 1YXT:A (human PIM1 + AMP-PNP) & 4WNO:A (human ULK1 + 3RF).
  4. FLI1::ERG ETS-DNA overlay vs 4IRI:A (human ERG + 12 bp DNA) and
     5JVT:A (human FLI1 + 11 bp DNA).

Runs chimera + 5' parent + 3' parent for every system and retains model IDs,
template chains, pairwise alignments, and 1-to-1 residue mappings.
"""

from __future__ import annotations

import glob
import gzip
import json
import os
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

BASE_RUNS = Path(os.environ.get("CFH_STRUCTURE_RUNS", Path(__file__).resolve().parents[2]))
PRED_DIR = BASE_RUNS / ".domain_structure_work/predictions/set_f6b2876d27c8"
STRUCT_DIR = BASE_RUNS / "domain_structure_2026-11-13"
SEQ_DIR = BASE_RUNS / "domain_function_seq_2026-11-11"

OUT_DIR = Path(__file__).resolve().parents[1]
TPL_DIR = OUT_DIR / "templates"
ALN_DIR = OUT_DIR / "alignments"
MAP_DIR = OUT_DIR / "mappings"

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
    "TPO": "T",
    "SEP": "S",
    "PTR": "Y",
    "CSO": "C",
    "MSE": "M",
}

# Standard BLOSUM62 scoring matrix for Needleman-Wunsch alignment
_BLOSUM62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
]
BLOSUM62 = {
    (a, b): _BLOSUM62_ROWS[i][j]
    for i, a in enumerate(_BLOSUM62_ORDER)
    for j, b in enumerate(_BLOSUM62_ORDER)
}


def is_heavy_atom(atom_name: str, element: str) -> bool:
    el = element.strip().upper()
    if el:
        return not el.startswith("H") and el != "D"
    an = atom_name.strip().upper()
    return not (an.startswith("H") or (len(an) >= 2 and an[0].isdigit() and an[1] == "H"))


def parse_pdb_chain(pdb_path: Path, chain_id: str | None = None) -> dict[str, Any]:
    """Parse protein chain residues (heavy atoms + CA + pLDDT/B-factor) and optional ligands/DNA."""
    opener = gzip.open if str(pdb_path).endswith(".gz") else open
    residues: dict[tuple[str, int], dict[str, Any]] = {}
    res_order: list[tuple[str, int]] = []
    dna_atoms: list[dict[str, Any]] = []
    het_atoms: dict[tuple[str, str, int], list[dict[str, Any]]] = defaultdict(list)

    with opener(pdb_path, "rt") as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            alt = line[16]
            if alt not in (" ", "A", "1"):
                continue
            ch = line[21]
            resn = line[17:20].strip()
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            icode = line[26].strip()
            if icode:
                continue
            aname = line[12:16].strip()
            element = line[76:78].strip() if len(line) >= 78 else ""
            if not is_heavy_atom(aname, element):
                continue
            xyz = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64
            )
            bfac = float(line[60:66]) if len(line) >= 66 else 0.0

            if rec == "ATOM" and resn in ("DA", "DT", "DG", "DC", "A", "T", "G", "C"):
                dna_atoms.append(
                    {
                        "chain": ch,
                        "resseq": resseq,
                        "resn": resn,
                        "atom": aname,
                        "xyz": xyz,
                        "bfac": bfac,
                    }
                )
                continue

            if rec == "ATOM" or (rec == "HETATM" and resn in ("TPO", "SEP", "PTR", "CSO", "MSE")):
                if chain_id is not None and ch != chain_id:
                    continue
                key = (ch, resseq)
                if key not in residues:
                    residues[key] = {
                        "chain": ch,
                        "resseq": resseq,
                        "resn": resn,
                        "aa": AA3TO1.get(resn, "X"),
                        "atoms": {},
                        "plddt": bfac,
                    }
                    res_order.append(key)
                if aname not in residues[key]["atoms"]:
                    residues[key]["atoms"][aname] = xyz
                if aname == "CA":
                    residues[key]["plddt"] = bfac
            elif rec == "HETATM" and resn not in ("HOH", "WAT"):
                het_atoms[(ch, resn, resseq)].append(
                    {
                        "chain": ch,
                        "resseq": resseq,
                        "resn": resn,
                        "atom": aname,
                        "xyz": xyz,
                        "bfac": bfac,
                    }
                )

    ordered_res = [residues[k] for k in res_order if "CA" in residues[k]["atoms"]]
    return {
        "residues": ordered_res,
        "seq": "".join(r["aa"] for r in ordered_res),
        "dna_atoms": dna_atoms,
        "het_atoms": het_atoms,
    }


def nw_align_affine(
    seq1: str, seq2: str, gap_open: int = -11, gap_ext: int = -1
) -> tuple[str, str, list[tuple[int, int]]]:
    """Semiglobal/global affine-gap Needleman-Wunsch with BLOSUM62 (free end gaps on seq1/seq2)."""
    n, m = len(seq1), len(seq2)
    NEG = -(10**9)
    M = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    Ix = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    Iy = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    btM = np.zeros((n + 1, m + 1), dtype=np.int8)
    btIx = np.zeros((n + 1, m + 1), dtype=np.int8)
    btIy = np.zeros((n + 1, m + 1), dtype=np.int8)

    M[0, 0] = 0
    # Free terminal gaps for domain-vs-flanked-model alignment
    for i in range(1, n + 1):
        Ix[i, 0] = 0
        btIx[i, 0] = 1
    for j in range(1, m + 1):
        Iy[0, j] = 0
        btIy[0, j] = 2

    for i in range(1, n + 1):
        a = seq1[i - 1]
        for j in range(1, m + 1):
            b = seq2[j - 1]
            s = BLOSUM62.get((a, b), -1)
            # M[i, j]
            c0, c1, c2 = M[i - 1, j - 1], Ix[i - 1, j - 1], Iy[i - 1, j - 1]
            if c0 >= c1 and c0 >= c2:
                M[i, j] = c0 + s
                btM[i, j] = 0
            elif c1 >= c2:
                M[i, j] = c1 + s
                btM[i, j] = 1
            else:
                M[i, j] = c2 + s
                btM[i, j] = 2

            # Ix[i, j] (gap in seq2)
            o1 = M[i - 1, j] + gap_open
            e1 = Ix[i - 1, j] + gap_ext
            if o1 >= e1:
                Ix[i, j] = o1
                btIx[i, j] = 0
            else:
                Ix[i, j] = e1
                btIx[i, j] = 1

            # Iy[i, j] (gap in seq1)
            o2 = M[i, j - 1] + gap_open
            e2 = Iy[i, j - 1] + gap_ext
            if o2 >= e2:
                Iy[i, j] = o2
                btIy[i, j] = 0
            else:
                Iy[i, j] = e2
                btIy[i, j] = 2

    # Semiglobal end: best score on last row or last col
    best_score = NEG
    best_pos = (n, m, 0)
    for i in range(1, n + 1):
        for st, val in ((0, M[i, m]), (1, Ix[i, m]), (2, Iy[i, m])):
            if val > best_score:
                best_score = val
                best_pos = (i, m, st)
    for j in range(1, m + 1):
        for st, val in ((0, M[n, j]), (1, Ix[n, j]), (2, Iy[n, j])):
            if val > best_score:
                best_score = val
                best_pos = (n, j, st)

    i, j, state = best_pos
    aln1, aln2 = [], []
    pairs: list[tuple[int, int]] = []

    # Trailing unaligned tail
    for k in range(n, i, -1):
        aln1.append(seq1[k - 1])
        aln2.append("-")
    for k in range(m, j, -1):
        aln1.append("-")
        aln2.append(seq2[k - 1])

    while i > 0 and j > 0:
        if state == 0:
            prev = int(btM[i, j])
            aln1.append(seq1[i - 1])
            aln2.append(seq2[j - 1])
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
            state = prev
        elif state == 1:
            prev = int(btIx[i, j])
            aln1.append(seq1[i - 1])
            aln2.append("-")
            i -= 1
            state = prev
        else:
            prev = int(btIy[i, j])
            aln1.append("-")
            aln2.append(seq2[j - 1])
            j -= 1
            state = prev

    while i > 0:
        aln1.append(seq1[i - 1])
        aln2.append("-")
        i -= 1
    while j > 0:
        aln1.append("-")
        aln2.append(seq2[j - 1])
        j -= 1

    aln1.reverse()
    aln2.reverse()
    pairs.reverse()
    return "".join(aln1), "".join(aln2), pairs


def kabsch_superpose(
    mobile: np.ndarray, target: np.ndarray
) -> tuple[np.ndarray, np.ndarray, float]:
    """Return rotation R (3x3), translation t (3,), and RMSD such that mobile @ R + t ~ target."""
    c_mob = mobile.mean(axis=0)
    c_tgt = target.mean(axis=0)
    P = mobile - c_mob
    Q = target - c_tgt
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1.0, 1.0, d])
    R = U @ D @ Vt
    t = c_tgt - c_mob @ R
    aligned = mobile @ R + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return R, t, rmsd


def transform_residues(
    residues: list[dict[str, Any]], R: np.ndarray, t: np.ndarray
) -> list[dict[str, Any]]:
    out = []
    for r in residues:
        out.append(
            {
                **r,
                "atoms": {an: xyz @ R + t for an, xyz in r["atoms"].items()},
            }
        )
    return out


def save_alignment_and_mapping(
    tag: str,
    meta: dict[str, Any],
    aln_q: str,
    aln_t: str,
    pairs: list[tuple[int, int]],
    q_res: list[dict[str, Any]],
    t_res: list[dict[str, Any]],
    q_aligned_global: list[dict[str, Any]],
    q_aligned_pocket: list[dict[str, Any]] | None,
    pocket_t_resseqs: set[int],
    junction_model_resseq: int | None,
) -> tuple[str, str]:
    aln_path = ALN_DIR / f"{tag}.aln.txt"
    map_path = MAP_DIR / f"{tag}.mapping.tsv"

    n_id = sum(1 for a, b in zip(aln_q, aln_t) if a == b and a != "-")
    n_aln = len(pairs)
    seq_id = (100.0 * n_id / n_aln) if n_aln else 0.0

    with open(aln_path, "w") as f:
        f.write(f"# {tag}\n")
        for k, v in meta.items():
            f.write(f"# {k}: {v}\n")
        f.write(f"# aligned_columns: {n_aln}, identical: {n_id} ({seq_id:.2f}%)\n\n")
        width = 80
        for s in range(0, len(aln_q), width):
            q_chunk = aln_q[s : s + width]
            t_chunk = aln_t[s : s + width]
            mid = "".join(
                "|"
                if a == b and a != "-"
                else ("." if a != "-" and b != "-" and BLOSUM62.get((a, b), -1) > 0 else " ")
                for a, b in zip(q_chunk, t_chunk)
            )
            f.write(f"QUERY    {q_chunk}\n")
            f.write(f"         {mid}".rstrip() + "\n")
            f.write(f"TEMPLATE {t_chunk}\n")
            if s + width < len(aln_q):
                f.write("\n")

    rows = []
    for qi, ti in pairs:
        qr = q_res[qi]
        tr = t_res[ti]
        d_glob = float(np.linalg.norm(q_aligned_global[qi]["atoms"]["CA"] - tr["atoms"]["CA"]))
        d_pock = (
            float(np.linalg.norm(q_aligned_pocket[qi]["atoms"]["CA"] - tr["atoms"]["CA"]))
            if q_aligned_pocket is not None
            else np.nan
        )
        near_junc = (
            abs(qr["resseq"] - junction_model_resseq) <= 10
            if junction_model_resseq is not None
            else False
        )
        rows.append(
            {
                "model_resseq": qr["resseq"],
                "model_aa": qr["aa"],
                "model_plddt": round(qr["plddt"], 2),
                "template_chain": tr["chain"],
                "template_resseq": tr["resseq"],
                "template_aa": tr["aa"],
                "identical": qr["aa"] == tr["aa"],
                "ca_dist_global_A": round(d_glob, 3),
                "ca_dist_pocket_A": round(d_pock, 3) if not np.isnan(d_pock) else "",
                "in_pocket_or_interface": tr["resseq"] in pocket_t_resseqs,
                "near_junction_pm10": near_junc,
            }
        )
    pd.DataFrame(rows).to_csv(map_path, sep="\t", index=False)
    return str(aln_path.relative_to(OUT_DIR)), str(map_path.relative_to(OUT_DIR))


def min_atom_dist(atoms_a: np.ndarray, atoms_b: np.ndarray) -> tuple[float, int, int]:
    tree = cKDTree(atoms_b)
    dists, idxs = tree.query(atoms_a, k=1)
    i = int(np.argmin(dists))
    return float(dists[i]), i, int(idxs[i])


def count_clashes(
    prot_res: list[dict[str, Any]],
    target_atoms: list[dict[str, Any]],
    cutoff: float = 2.0,
    exclude_resseqs: set[int] | None = None,
) -> dict[str, Any]:
    exclude_resseqs = exclude_resseqs or set()
    tgt_xyz = np.array([a["xyz"] for a in target_atoms], dtype=np.float64)
    tree = cKDTree(tgt_xyz)
    n_atom_clashes = 0
    clashing_res: set[int] = set()
    min_d = 999.0
    min_pair = None
    for r in prot_res:
        if r["resseq"] in exclude_resseqs:
            continue
        for aname, xyz in r["atoms"].items():
            d, idx = tree.query(xyz, k=1)
            if d < min_d:
                min_d = float(d)
                ta = target_atoms[int(idx)]
                min_pair = (
                    f"{r['aa']}{r['resseq']}:{aname}->"
                    f"{ta['chain']}:{ta['resn']}{ta['resseq']}:{ta['atom']}"
                )
            if d < cutoff:
                n_atom_clashes += 1
                clashing_res.add(r["resseq"])
    return {
        "n_clashing_atom_pairs": n_atom_clashes,
        "n_clashing_residues": len(clashing_res),
        "clashing_resseqs": sorted(clashing_res)[:20],
        "min_heavy_atom_dist_A": round(min_d, 3),
        "min_dist_pair": min_pair,
    }


def pocket_heavy_atom_rmsd(
    pairs: list[tuple[int, int]],
    q_aligned: list[dict[str, Any]],
    t_res: list[dict[str, Any]],
    pocket_t_resseqs: set[int],
) -> tuple[float, int]:
    sq = []
    for qi, ti in pairs:
        tr = t_res[ti]
        if tr["resseq"] not in pocket_t_resseqs:
            continue
        qr = q_aligned[qi]
        if qr["aa"] != tr["aa"]:
            # Only backbone atoms if sidechain differs
            shared = [a for a in ("N", "CA", "C", "O") if a in qr["atoms"] and a in tr["atoms"]]
        else:
            shared = [a for a in qr["atoms"] if a in tr["atoms"]]
        for a in shared:
            diff = qr["atoms"][a] - tr["atoms"][a]
            sq.append(float(np.dot(diff, diff)))
    if not sq:
        return float("nan"), 0
    return float(np.sqrt(np.mean(sq))), len(sq)


def build_inventory() -> dict[str, Any]:
    with open(STRUCT_DIR / "run_manifest.json") as f:
        man = json.load(f)
    df_struct = pd.read_csv(STRUCT_DIR / "domain_structure_metrics.tsv.gz", sep="\t")
    pred_files = sorted(glob.glob(str(PRED_DIR / "job_*/model.pdb.gz")))
    pred_by_id = {Path(p).parent.name: p for p in pred_files}

    inv_rows = []
    for jid, m in sorted(man["models"].items()):
        p = pred_by_id.get(jid, "")
        inv_rows.append(
            {
                "job_id": jid,
                "roles": ";".join(m["roles"]),
                "length": m["length"],
                "model_name": m["model_name"],
                "exported_in_run_dir": m["exported"],
                "local_pdb_exists": bool(p),
                "local_pdb_path": str(Path(p).relative_to(BASE_RUNS)) if p else "",
            }
        )
    inv_df = pd.DataFrame(inv_rows)
    inv_df.to_csv(OUT_DIR / "inventory_71_models.tsv", sep="\t", index=False)

    # Audit all kinase hits in PR #1 and PR #160
    df_seq = pd.read_csv(SEQ_DIR / "domain_function_metrics.tsv.gz", sep="\t")
    kin_pfams = {"PF00069", "PF07714", "PF00454", "PF01633", "PF03109"}
    kin_seq = df_seq[df_seq["pfam_family"].isin(kin_pfams)].copy()
    in_160 = set(df_struct["record_id"])
    kin_seq["modeled_in_pr160"] = kin_seq["record_id"].isin(in_160)
    kin_seq = kin_seq.sort_values(by=["modeled_in_pr160", "n_samples"], ascending=[False, False])
    kin_cols = [
        c
        for c in [
            "record_id",
            "fusion",
            "pfam_family",
            "junction_class",
            "tier",
            "n_samples",
            "chimeric_domain_length",
            "junction_index",
            "modeled_in_pr160",
            "cohorts",
        ]
        if c in kin_seq.columns
    ]
    kin_seq[kin_cols].to_csv(OUT_DIR / "kinase_hits_audit.tsv", sep="\t", index=False)

    return {
        "n_local_coordinate_files": len(pred_files),
        "n_manifest_models": len(man["models"]),
        "n_pr160_chimeras": len(df_struct),
        "n_pr160_kinase_chimeras": int(df_struct["pfam_family"].isin(kin_pfams).sum()),
        "pr160_kinase_fusions": df_struct[df_struct["pfam_family"].isin(kin_pfams)][
            "fusion"
        ].tolist(),
        "n_pr1_upstream_kinase_hits": len(kin_seq),
        "top_unmodeled_pr1_clean_kinase_hits": kin_seq[
            (~kin_seq["modeled_in_pr160"]) & (kin_seq["junction_class"] == "clean_reconstitution")
        ][["fusion", "pfam_family", "n_samples", "tier"]]
        .head(10)
        .to_dict(orient="records"),
    }


def run_lpo_mpo_pilot(df_struct: pd.DataFrame) -> list[dict[str, Any]]:
    row = df_struct[df_struct["fusion"] == "LPO::MPO"].iloc[0]
    junc_model = (
        262  # verified: domain_start=138, flank=30 -> offset 107; junction_index=369 -> 262 (G)
    )
    models = [
        ("chimera", "LPO::MPO", row["chimera_job"], junc_model),
        ("parent5", "LPO", row["parent5_job"], None),
        ("parent3", "MPO", row["parent3_job"], None),
    ]
    templates = [
        {
            "pdb": "5MFA",
            "chain": "A",
            "label": "human_proMPO_1.20A",
            "hem_key": ("A", "HEM", 812),
            "ca_key": ("A", "CA", 813),
            "key_res": {
                "proximal_His": (502, "NE2"),
                "distal_His": (261, "NE2"),
                "distal_Gln": (257, "NE2"),
                "distal_Arg": (405, "CZ"),
                "ester_Asp": (260, "OD1"),
                "ester_Glu": (408, "OE2"),
                "sulfonium_Met_or_LPO_Gln": (409, "SD"),
            },
            "ca_loop_res": [262, 334, 336, 338, 340],
        },
        {
            "pdb": "2R5L",
            "chain": "A",
            "label": "bovine_LPO_2.40A",
            "hem_key": ("A", "HEM", 618),
            "ca_key": ("A", "CA", 607),
            "key_res": {
                "proximal_His": (351, "NE2"),
                "distal_His": (109, "NE2"),
                "distal_Gln": (105, "NE2"),
                "distal_Arg": (255, "CZ"),
                "ester_Asp": (108, "OD1"),
                "ester_Glu": (258, "OE2"),
                "sulfonium_Met_or_LPO_Gln": (259, "CD"),
            },
            "ca_loop_res": [110, 184, 186, 188, 190],
        },
    ]

    results = []
    for tpl in templates:
        t_data = parse_pdb_chain(TPL_DIR / f"{tpl['pdb']}.pdb", tpl["chain"])
        t_res = t_data["residues"]
        t_by_resseq = {r["resseq"]: i for i, r in enumerate(t_res)}
        hem_atoms = t_data["het_atoms"][tpl["hem_key"]]
        ca_atoms = t_data["het_atoms"][tpl["ca_key"]]
        fe_xyz = [a["xyz"] for a in hem_atoms if a["atom"] == "FE"][0]
        ca_xyz = ca_atoms[0]["xyz"]
        hem_xyz = np.array([a["xyz"] for a in hem_atoms])

        # Pocket = template residues with any heavy atom within 8.0 A of HEM
        pocket_t = set()
        for r in t_res:
            r_xyz = np.array(list(r["atoms"].values()))
            d, _, _ = min_atom_dist(r_xyz, hem_xyz)
            if d <= 8.0:
                pocket_t.add(r["resseq"])

        for role, name, jid, j_res in models:
            pdb_path = PRED_DIR / jid / "model.pdb.gz"
            q_data = parse_pdb_chain(pdb_path)
            q_res = q_data["residues"]
            aln_q, aln_t, pairs = nw_align_affine(q_data["seq"], t_data["seq"])

            mob_all = np.array([q_res[qi]["atoms"]["CA"] for qi, _ in pairs])
            tgt_all = np.array([t_res[ti]["atoms"]["CA"] for _, ti in pairs])
            Rg, tg, rmsd_glob = kabsch_superpose(mob_all, tgt_all)
            q_glob = transform_residues(q_res, Rg, tg)

            p_pairs = [(qi, ti) for qi, ti in pairs if t_res[ti]["resseq"] in pocket_t]
            mob_p = np.array([q_res[qi]["atoms"]["CA"] for qi, _ in p_pairs])
            tgt_p = np.array([t_res[ti]["atoms"]["CA"] for _, ti in p_pairs])
            Rp, tp, rmsd_pock = kabsch_superpose(mob_p, tgt_p)
            q_pock = transform_residues(q_res, Rp, tp)

            pock_heavy_rmsd, n_heavy_atoms = pocket_heavy_atom_rmsd(
                p_pairs, q_pock, t_res, pocket_t
            )

            # Map template resseq -> aligned model residue (in pocket-superposed frame)
            t2q = {t_res[ti]["resseq"]: qi for qi, ti in pairs}

            key_metrics = {}
            covalent_q_resseqs = set()
            for kname, (tres, preferred_atom) in tpl["key_res"].items():
                qi = t2q.get(tres)
                if qi is None:
                    key_metrics[kname] = None
                    continue
                qr = q_pock[qi]
                tr = t_res[t_by_resseq[tres]]
                if kname in ("proximal_His", "ester_Asp", "ester_Glu", "sulfonium_Met_or_LPO_Gln"):
                    covalent_q_resseqs.add(qr["resseq"])
                # Pick functional atom
                cand_atoms = [
                    preferred_atom,
                    "NE2",
                    "OD1",
                    "OD2",
                    "OE1",
                    "OE2",
                    "SD",
                    "CG",
                    "CD",
                    "CZ",
                    "CA",
                ]
                q_an = next((a for a in cand_atoms if a in qr["atoms"]), "CA")
                t_an = next((a for a in cand_atoms if a in tr["atoms"]), "CA")
                d_fe_q = float(np.linalg.norm(qr["atoms"][q_an] - fe_xyz))
                d_fe_t = float(np.linalg.norm(tr["atoms"][t_an] - fe_xyz))
                # Min distance from residue heavy atoms to HEM
                d_hem_q, _, _ = min_atom_dist(np.array(list(qr["atoms"].values())), hem_xyz)
                d_hem_t, _, _ = min_atom_dist(np.array(list(tr["atoms"].values())), hem_xyz)
                ca_shift = float(np.linalg.norm(qr["atoms"]["CA"] - tr["atoms"]["CA"]))
                origin = None
                if role == "chimera":
                    origin = (
                        "LPO_5p"
                        if qr["resseq"] < j_res
                        else ("hybrid" if qr["resseq"] == j_res else "MPO_3p")
                    )
                key_metrics[kname] = {
                    "model_res": f"{qr['aa']}{qr['resseq']}",
                    "template_res": f"{tr['aa']}{tr['resseq']}",
                    "origin": origin,
                    "plddt": round(qr["plddt"], 2),
                    "ca_shift_A": round(ca_shift, 3),
                    "atom_to_FE_model_A": round(d_fe_q, 3),
                    "atom_to_FE_template_A": round(d_fe_t, 3),
                    "min_to_HEM_model_A": round(d_hem_q, 3),
                    "min_to_HEM_template_A": round(d_hem_t, 3),
                }

            # Ca2+ loop RMSD and distances
            ca_ca_shifts = []
            ca_min_dists = []
            for tres in tpl["ca_loop_res"]:
                qi = t2q.get(tres)
                if qi is not None:
                    qr = q_pock[qi]
                    tr = t_res[t_by_resseq[tres]]
                    ca_ca_shifts.append(
                        float(np.linalg.norm(qr["atoms"]["CA"] - tr["atoms"]["CA"]))
                    )
                    oxy = [v for k, v in qr["atoms"].items() if k.startswith("O")]
                    if oxy:
                        ca_min_dists.append(min(float(np.linalg.norm(x - ca_xyz)) for x in oxy))

            clashes_all = count_clashes(q_pock, hem_atoms, cutoff=2.0)
            clashes_noncov = count_clashes(
                q_pock, hem_atoms, cutoff=2.0, exclude_resseqs=covalent_q_resseqs
            )

            junc_fe_dist = None
            junc_hem_dist = None
            if j_res is not None:
                jr = next(r for r in q_pock if r["resseq"] == j_res)
                junc_fe_dist = round(float(np.linalg.norm(jr["atoms"]["CA"] - fe_xyz)), 3)
                d_jh, _, _ = min_atom_dist(np.array(list(jr["atoms"].values())), hem_xyz)
                junc_hem_dist = round(d_jh, 3)

            tag = f"LPO_MPO_{role}_{jid}_vs_{tpl['pdb']}_{tpl['chain']}"
            aln_path, map_path = save_alignment_and_mapping(
                tag,
                {
                    "system": "LPO::MPO",
                    "role": role,
                    "protein": name,
                    "model_id": jid,
                    "source_pdb": str(pdb_path.relative_to(BASE_RUNS)),
                    "template_pdb": tpl["pdb"],
                    "template_chain": tpl["chain"],
                    "ligand_ids": f"{tpl['hem_key']}; {tpl['ca_key']}",
                    "junction_model_resseq": j_res,
                },
                aln_q,
                aln_t,
                pairs,
                q_res,
                t_res,
                q_glob,
                q_pock,
                pocket_t,
                j_res,
            )

            n_id = sum(1 for qi, ti in pairs if q_res[qi]["aa"] == t_res[ti]["aa"])
            results.append(
                {
                    "system": "LPO::MPO",
                    "role": role,
                    "protein": name,
                    "model_id": jid,
                    "source_pdb": str(pdb_path.relative_to(BASE_RUNS)),
                    "model_length": len(q_res),
                    "junction_model_resseq": j_res,
                    "template_pdb": tpl["pdb"],
                    "template_chain": tpl["chain"],
                    "template_label": tpl["label"],
                    "ligand_or_dna_chains": (
                        f"HEM:{tpl['hem_key'][0]}:{tpl['hem_key'][2]}, "
                        f"CA:{tpl['ca_key'][0]}:{tpl['ca_key'][2]}"
                    ),
                    "n_aligned": len(pairs),
                    "seq_identity_pct": round(100.0 * n_id / len(pairs), 2),
                    "global_ca_rmsd_A": round(rmsd_glob, 3),
                    "pocket_n_res": len(p_pairs),
                    "pocket_ca_rmsd_A": round(rmsd_pock, 3),
                    "pocket_heavy_atom_rmsd_A": round(pock_heavy_rmsd, 3),
                    "pocket_heavy_atoms_n": n_heavy_atoms,
                    "ca_loop_mean_ca_shift_A": round(float(np.mean(ca_ca_shifts)), 3)
                    if ca_ca_shifts
                    else None,
                    "ca_loop_mean_O_to_CA_A": round(float(np.mean(ca_min_dists)), 3)
                    if ca_min_dists
                    else None,
                    "clashes_hem_all_lt2A": clashes_all,
                    "clashes_hem_noncov_lt2A": clashes_noncov,
                    "junction_ca_to_FE_A": junc_fe_dist,
                    "junction_min_to_HEM_A": junc_hem_dist,
                    "key_residues": key_metrics,
                    "alignment_file": aln_path,
                    "mapping_file": map_path,
                }
            )
    return results


def find_motif_in_seq(seq: str, motif: str) -> list[int]:
    hits = []
    start = 0
    while True:
        idx = seq.find(motif, start)
        if idx == -1:
            break
        hits.append(idx)
        start = idx + 1
    return hits


def run_pim3_ulk1_pilot(df_struct: pd.DataFrame) -> list[dict[str, Any]]:
    row = df_struct[df_struct["fusion"] == "PIM3::ULK1"].iloc[0]
    junc_model = 197  # verified: 1..196 PIM3 (ends TDFD), 197..399 ULK1 (starts AMRTL...)
    models = [
        ("chimera", "PIM3::ULK1", row["chimera_job"], junc_model),
        ("parent5", "PIM3", row["parent5_job"], None),
        ("parent3", "ULK1", row["parent3_job"], None),
    ]
    templates = [
        {
            "pdb": "1YXT",
            "chain": "A",
            "label": "human_PIM1_AMPPNP_2.00A",
            "lig_key": ("A", "ANP", 322),
            "motifs": {
                "P_loop": list(range(45, 51)),  # GSGGFG
                "VAIK_Lys": 67,
                "alphaC_Glu": 89,
                "gatekeeper": 120,  # L120
                "hinge": [121, 122, 123, 124],  # ERPE
                "HRD_Asp": 167,
                "DFG_Asp": 186,
                "n_lobe_end": 122,
            },
        },
        {
            "pdb": "4WNO",
            "chain": "A",
            "label": "human_ULK1_3RF_1.56A",
            "lig_key": ("A", "3RF", 401),
            "motifs": {
                "P_loop": list(range(23, 29)),  # GHGAFA
                "VAIK_Lys": 46,
                "alphaC_Glu": 63,
                "gatekeeper": 92,  # M92
                "hinge": [93, 94, 95, 96],  # EYCN
                "HRD_Asp": 138,
                "DFG_Asp": 165,
                "n_lobe_end": 94,
            },
        },
    ]

    results = []
    for tpl in templates:
        t_data = parse_pdb_chain(TPL_DIR / f"{tpl['pdb']}.pdb", tpl["chain"])
        t_res = t_data["residues"]
        t_by_resseq = {r["resseq"]: i for i, r in enumerate(t_res)}
        lig_atoms = t_data["het_atoms"][tpl["lig_key"]]
        lig_xyz = np.array([a["xyz"] for a in lig_atoms])

        pocket_t = set()
        for r in t_res:
            r_xyz = np.array(list(r["atoms"].values()))
            d, _, _ = min_atom_dist(r_xyz, lig_xyz)
            if d <= 8.0:
                pocket_t.add(r["resseq"])

        for role, name, jid, j_res in models:
            pdb_path = PRED_DIR / jid / "model.pdb.gz"
            q_data = parse_pdb_chain(pdb_path)
            q_res = q_data["residues"]
            aln_q, aln_t, pairs = nw_align_affine(q_data["seq"], t_data["seq"])

            mob_all = np.array([q_res[qi]["atoms"]["CA"] for qi, _ in pairs])
            tgt_all = np.array([t_res[ti]["atoms"]["CA"] for _, ti in pairs])
            Rg, tg, rmsd_glob = kabsch_superpose(mob_all, tgt_all)
            q_glob = transform_residues(q_res, Rg, tg)

            p_pairs = [(qi, ti) for qi, ti in pairs if t_res[ti]["resseq"] in pocket_t]
            mob_p = np.array([q_res[qi]["atoms"]["CA"] for qi, _ in p_pairs])
            tgt_p = np.array([t_res[ti]["atoms"]["CA"] for _, ti in p_pairs])
            Rp, tp, rmsd_pock = kabsch_superpose(mob_p, tgt_p)
            q_pock = transform_residues(q_res, Rp, tp)
            pock_heavy_rmsd, n_heavy = pocket_heavy_atom_rmsd(p_pairs, q_pock, t_res, pocket_t)

            # Separate N-lobe and C-lobe RMSDs (critical for fold_doubtful / non-packed halves!)
            nlobe_pairs = [
                (qi, ti) for qi, ti in pairs if t_res[ti]["resseq"] <= tpl["motifs"]["n_lobe_end"]
            ]
            clobe_pairs = [
                (qi, ti) for qi, ti in pairs if t_res[ti]["resseq"] > tpl["motifs"]["n_lobe_end"]
            ]
            nlobe_rmsd = (
                kabsch_superpose(
                    np.array([q_res[qi]["atoms"]["CA"] for qi, _ in nlobe_pairs]),
                    np.array([t_res[ti]["atoms"]["CA"] for _, ti in nlobe_pairs]),
                )[2]
                if len(nlobe_pairs) >= 10
                else None
            )
            clobe_rmsd = (
                kabsch_superpose(
                    np.array([q_res[qi]["atoms"]["CA"] for qi, _ in clobe_pairs]),
                    np.array([t_res[ti]["atoms"]["CA"] for _, ti in clobe_pairs]),
                )[2]
                if len(clobe_pairs) >= 10
                else None
            )

            t2q = {t_res[ti]["resseq"]: qi for qi, ti in pairs}
            mot = tpl["motifs"]

            # Measure Lys-Glu salt bridge in model (internal distance, invariant to superposition!)
            k_qi = t2q.get(mot["VAIK_Lys"])
            e_qi = t2q.get(mot["alphaC_Glu"])
            ke_dist_model = None
            ke_dist_tpl = None
            if k_qi is not None and e_qi is not None:
                kr, er = q_res[k_qi], q_res[e_qi]
                if "NZ" in kr["atoms"] and ("OE1" in er["atoms"] or "OE2" in er["atoms"]):
                    oes = [er["atoms"][a] for a in ("OE1", "OE2") if a in er["atoms"]]
                    ke_dist_model = round(
                        min(float(np.linalg.norm(kr["atoms"]["NZ"] - o)) for o in oes), 3
                    )
            tk = t_res[t_by_resseq[mot["VAIK_Lys"]]]
            te = t_res[t_by_resseq[mot["alphaC_Glu"]]]
            if "NZ" in tk["atoms"] and ("OE1" in te["atoms"] or "OE2" in te["atoms"]):
                oes = [te["atoms"][a] for a in ("OE1", "OE2") if a in te["atoms"]]
                ke_dist_tpl = round(
                    min(float(np.linalg.norm(tk["atoms"]["NZ"] - o)) for o in oes), 3
                )

            # Check motif mapping & shifts
            motif_summary = {}
            for mname, mval in [
                ("VAIK_Lys", mot["VAIK_Lys"]),
                ("alphaC_Glu", mot["alphaC_Glu"]),
                ("gatekeeper", mot["gatekeeper"]),
                ("HRD_Asp", mot["HRD_Asp"]),
                ("DFG_Asp", mot["DFG_Asp"]),
            ]:
                qi = t2q.get(mval)
                tr = t_res[t_by_resseq[mval]]
                if qi is None:
                    motif_summary[mname] = {
                        "mapped": False,
                        "template_res": f"{tr['aa']}{tr['resseq']}",
                    }
                else:
                    qr = q_pock[qi]
                    origin = None
                    if role == "chimera":
                        origin = (
                            "PIM3_5p"
                            if qr["resseq"] < j_res
                            else ("hybrid" if qr["resseq"] == j_res else "ULK1_3p")
                        )
                    motif_summary[mname] = {
                        "mapped": True,
                        "model_res": f"{qr['aa']}{qr['resseq']}",
                        "template_res": f"{tr['aa']}{tr['resseq']}",
                        "origin": origin,
                        "plddt": round(qr["plddt"], 2),
                        "ca_shift_pocket_A": round(
                            float(np.linalg.norm(qr["atoms"]["CA"] - tr["atoms"]["CA"])), 3
                        ),
                        "ca_shift_global_A": round(
                            float(np.linalg.norm(q_glob[qi]["atoms"]["CA"] - tr["atoms"]["CA"])), 3
                        ),
                    }

            # Check P-loop and hinge mean shifts
            ploop_shifts = [
                float(
                    np.linalg.norm(
                        q_pock[t2q[tr_id]]["atoms"]["CA"] - t_res[t_by_resseq[tr_id]]["atoms"]["CA"]
                    )
                )
                for tr_id in mot["P_loop"]
                if tr_id in t2q
            ]
            hinge_shifts = [
                float(
                    np.linalg.norm(
                        q_pock[t2q[tr_id]]["atoms"]["CA"] - t_res[t_by_resseq[tr_id]]["atoms"]["CA"]
                    )
                )
                for tr_id in mot["hinge"]
                if tr_id in t2q
            ]

            # Count all HRD/HLD and DFG occurrences in the model sequence (detects duplication!)
            seq = q_data["seq"]
            seq_motifs = {
                "HRD_positions": [q_res[i]["resseq"] for i in find_motif_in_seq(seq, "HRD")],
                "DFG_positions": [q_res[i]["resseq"] for i in find_motif_in_seq(seq, "DFG")],
                "VAIK_VAVK_positions": [
                    q_res[i]["resseq"]
                    for pat in ("VAIK", "VAVK")
                    for i in find_motif_in_seq(seq, pat)
                ],
            }

            clashes = count_clashes(q_pock, lig_atoms, cutoff=2.0)

            # For chimera, also check PIM3-half (1..196) alone vs 1YXT and ULK1-half (197..399)
            # alone vs 4WNO
            half_fit = None
            if role == "chimera":
                if tpl["pdb"] == "1YXT":
                    h_pairs = [(qi, ti) for qi, ti in pairs if q_res[qi]["resseq"] < j_res]
                    h_label = "PIM3_5p_half_1_196"
                else:
                    h_pairs = [(qi, ti) for qi, ti in pairs if q_res[qi]["resseq"] >= j_res]
                    h_label = "ULK1_3p_half_197_399"
                if len(h_pairs) >= 15:
                    Rh, th, h_rmsd = kabsch_superpose(
                        np.array([q_res[qi]["atoms"]["CA"] for qi, _ in h_pairs]),
                        np.array([t_res[ti]["atoms"]["CA"] for _, ti in h_pairs]),
                    )
                    q_half = transform_residues(q_res, Rh, th)
                    half_clashes = count_clashes(q_half, lig_atoms, cutoff=2.0)
                    half_fit = {
                        "half": h_label,
                        "n_aligned": len(h_pairs),
                        "ca_rmsd_A": round(h_rmsd, 3),
                        "clashes_lt2A_with_lig": half_clashes,
                    }

            junc_lig_dist = None
            if j_res is not None:
                jr = next(r for r in q_pock if r["resseq"] == j_res)
                d_jl, _, _ = min_atom_dist(np.array(list(jr["atoms"].values())), lig_xyz)
                junc_lig_dist = round(d_jl, 3)

            tag = f"PIM3_ULK1_{role}_{jid}_vs_{tpl['pdb']}_{tpl['chain']}"
            aln_path, map_path = save_alignment_and_mapping(
                tag,
                {
                    "system": "PIM3::ULK1",
                    "role": role,
                    "protein": name,
                    "model_id": jid,
                    "source_pdb": str(pdb_path.relative_to(BASE_RUNS)),
                    "template_pdb": tpl["pdb"],
                    "template_chain": tpl["chain"],
                    "ligand_ids": str(tpl["lig_key"]),
                    "junction_model_resseq": j_res,
                },
                aln_q,
                aln_t,
                pairs,
                q_res,
                t_res,
                q_glob,
                q_pock,
                pocket_t,
                j_res,
            )

            n_id = sum(1 for qi, ti in pairs if q_res[qi]["aa"] == t_res[ti]["aa"])
            results.append(
                {
                    "system": "PIM3::ULK1",
                    "role": role,
                    "protein": name,
                    "model_id": jid,
                    "source_pdb": str(pdb_path.relative_to(BASE_RUNS)),
                    "model_length": len(q_res),
                    "junction_model_resseq": j_res,
                    "template_pdb": tpl["pdb"],
                    "template_chain": tpl["chain"],
                    "template_label": tpl["label"],
                    "ligand_or_dna_chains": (
                        f"{tpl['lig_key'][1]}:{tpl['lig_key'][0]}:{tpl['lig_key'][2]}"
                    ),
                    "n_aligned": len(pairs),
                    "seq_identity_pct": round(100.0 * n_id / len(pairs), 2),
                    "global_ca_rmsd_A": round(rmsd_glob, 3),
                    "nlobe_ca_rmsd_A": round(nlobe_rmsd, 3) if nlobe_rmsd is not None else None,
                    "clobe_ca_rmsd_A": round(clobe_rmsd, 3) if clobe_rmsd is not None else None,
                    "pocket_n_res": len(p_pairs),
                    "pocket_ca_rmsd_A": round(rmsd_pock, 3),
                    "pocket_heavy_atom_rmsd_A": round(pock_heavy_rmsd, 3),
                    "pocket_heavy_atoms_n": n_heavy,
                    "ploop_mean_ca_shift_A": round(float(np.mean(ploop_shifts)), 3)
                    if ploop_shifts
                    else None,
                    "hinge_mean_ca_shift_A": round(float(np.mean(hinge_shifts)), 3)
                    if hinge_shifts
                    else None,
                    "lys_glu_salt_bridge_model_A": ke_dist_model,
                    "lys_glu_salt_bridge_template_A": ke_dist_tpl,
                    "clashes_lig_lt2A": clashes,
                    "junction_min_to_lig_A": junc_lig_dist,
                    "motifs": motif_summary,
                    "sequence_motif_occurrences": seq_motifs,
                    "chimera_half_fit": half_fit,
                    "alignment_file": aln_path,
                    "mapping_file": map_path,
                }
            )
    return results


def run_fli1_erg_pilot(df_struct: pd.DataFrame) -> list[dict[str, Any]]:
    row = df_struct[df_struct["fusion"] == "FLI1::ERG"].iloc[0]
    junc_model = 98  # verified: 1..98 FLI1 (ends ALRYYYDKNI), 99..150 ERG (starts YYYDKNIMTK)
    dup_range = set(range(99, 106))  # 7-aa duplicated YYYDKNI (99..105)
    models = [
        ("chimera", "FLI1::ERG", row["chimera_job"], junc_model),
        ("parent5", "FLI1", row["parent5_job"], None),
        ("parent3", "ERG", row["parent3_job"], None),
    ]
    templates = [
        {
            "pdb": "4IRI",
            "chain": "A",
            "dna_chains": ("B", "C"),
            "label": "human_ERG_12bpDNA_2.77A",
            "alpha3_range": list(range(346, 360)),  # GLSRALRYYYDKNI (347..360)
            "key_res": {
                "alpha3_Arg1_GGAA": (350, "NE", ("B", 6, "O6")),
                "alpha3_Arg2_GGAA": (353, "NH1", ("B", 5, "O6")),
                "alpha3_Tyr1_GGAA": (354, "OH", ("B", 7, "N6")),
                "alpha3_Tyr2_PO4": (355, "OH", ("C", 16, "OP2")),
                "alpha3_Tyr3_PO4": (356, "OH", ("B", 4, "OP2")),
                "alpha3_Lys_PO4": (358, "NZ", ("C", 15, "OP2")),
                "wing_Trp_PO4": (334, "NE1", ("C", 17, "OP2")),
                "wing_Tyr_PO4": (369, "OH", ("B", 2, "OP1")),
            },
        },
        {
            "pdb": "5JVT",
            "chain": "A",
            "dna_chains": ("B", "C"),
            "label": "human_FLI1_11bpDNA_3.10A",
            "alpha3_range": list(range(333, 347)),
            "key_res": {
                "alpha3_Arg1_GGAA": (337, "NE", ("B", 6, "O6")),
                "alpha3_Arg2_GGAA": (340, "NH2", ("B", 5, "O6")),
                "alpha3_Tyr1_GGAA": (341, "OH", ("B", 7, "N6")),
                "alpha3_Tyr2_PO4": (342, "OH", ("C", 16, "OP2")),
                "alpha3_Tyr3_PO4": (343, "OH", ("B", 4, "OP2")),
                "alpha3_Lys_PO4": (345, "NZ", ("C", 15, "OP2")),
                "wing_Trp_PO4": (321, "NE1", ("C", 17, "OP2")),
                "wing_Tyr_PO4": (356, "OH", ("B", 2, "OP1")),
            },
        },
    ]

    results = []
    for tpl in templates:
        t_data = parse_pdb_chain(TPL_DIR / f"{tpl['pdb']}.pdb", tpl["chain"])
        t_res = t_data["residues"]
        t_by_resseq = {r["resseq"]: i for i, r in enumerate(t_res)}
        dna_atoms = [a for a in t_data["dna_atoms"] if a["chain"] in tpl["dna_chains"]]
        dna_xyz = np.array([a["xyz"] for a in dna_atoms])
        dna_lookup = {(a["chain"], a["resseq"], a["atom"]): a["xyz"] for a in dna_atoms}

        # DNA interface = template residues within 6.0 A of DNA
        iface_t = set()
        for r in t_res:
            r_xyz = np.array(list(r["atoms"].values()))
            d, _, _ = min_atom_dist(r_xyz, dna_xyz)
            if d <= 6.0:
                iface_t.add(r["resseq"])

        for role, name, jid, j_res in models:
            pdb_path = PRED_DIR / jid / "model.pdb.gz"
            q_data = parse_pdb_chain(pdb_path)
            q_res = q_data["residues"]
            aln_q, aln_t, pairs = nw_align_affine(q_data["seq"], t_data["seq"])

            mob_all = np.array([q_res[qi]["atoms"]["CA"] for qi, _ in pairs])
            tgt_all = np.array([t_res[ti]["atoms"]["CA"] for _, ti in pairs])
            Rg, tg, rmsd_glob = kabsch_superpose(mob_all, tgt_all)
            q_glob = transform_residues(q_res, Rg, tg)

            i_pairs = [(qi, ti) for qi, ti in pairs if t_res[ti]["resseq"] in iface_t]
            mob_i = np.array([q_res[qi]["atoms"]["CA"] for qi, _ in i_pairs])
            tgt_i = np.array([t_res[ti]["atoms"]["CA"] for _, ti in i_pairs])
            Ri, ti_vec, rmsd_iface = kabsch_superpose(mob_i, tgt_i)
            q_iface = transform_residues(q_res, Ri, ti_vec)

            a3_set = set(tpl["alpha3_range"])
            a3_pairs = [(qi, ti) for qi, ti in pairs if t_res[ti]["resseq"] in a3_set]
            a3_rmsd_in_global = (
                float(
                    np.sqrt(
                        np.mean(
                            [
                                np.sum((q_glob[qi]["atoms"]["CA"] - t_res[ti]["atoms"]["CA"]) ** 2)
                                for qi, ti in a3_pairs
                            ]
                        )
                    )
                )
                if a3_pairs
                else None
            )
            a3_rmsd_local = (
                kabsch_superpose(
                    np.array([q_res[qi]["atoms"]["CA"] for qi, _ in a3_pairs]),
                    np.array([t_res[ti]["atoms"]["CA"] for _, ti in a3_pairs]),
                )[2]
                if len(a3_pairs) >= 4
                else None
            )

            t2q = {t_res[ti]["resseq"]: qi for qi, ti in pairs}
            key_metrics = {}
            for kname, (tres, q_aname, dna_target) in tpl["key_res"].items():
                qi = t2q.get(tres)
                tr = t_res[t_by_resseq[tres]]
                if qi is None:
                    key_metrics[kname] = None
                    continue
                qr = q_glob[qi]
                tgt_pt = dna_lookup.get(dna_target)
                d_dna_q = None
                d_dna_t = None
                if tgt_pt is not None:
                    if q_aname in qr["atoms"]:
                        d_dna_q = round(float(np.linalg.norm(qr["atoms"][q_aname] - tgt_pt)), 3)
                    if q_aname in tr["atoms"]:
                        d_dna_t = round(float(np.linalg.norm(tr["atoms"][q_aname] - tgt_pt)), 3)
                d_any_q, _, _ = min_atom_dist(np.array(list(qr["atoms"].values())), dna_xyz)
                d_any_t, _, _ = min_atom_dist(np.array(list(tr["atoms"].values())), dna_xyz)
                key_metrics[kname] = {
                    "model_res": f"{qr['aa']}{qr['resseq']}",
                    "template_res": f"{tr['aa']}{tr['resseq']}",
                    "plddt": round(qr["plddt"], 2),
                    "ca_shift_global_A": round(
                        float(np.linalg.norm(qr["atoms"]["CA"] - tr["atoms"]["CA"])), 3
                    ),
                    "contact_atom_to_DNA_model_A": d_dna_q,
                    "contact_atom_to_DNA_template_A": d_dna_t,
                    "min_to_DNA_model_A": round(d_any_q, 3),
                    "min_to_DNA_template_A": round(d_any_t, 3),
                }

            # Clashes with DNA in global ETS-domain superposition (only ETS core + flank within
            # modeled domain)
            # Restrict to ETS domain + flanking residues aligned or within +/-15 of aligned span so
            # disordered N/C tails don't dominate,
            # AND also report full-model clashes separately.
            aln_q_min = min(q_res[qi]["resseq"] for qi, _ in pairs)
            aln_q_max = max(q_res[qi]["resseq"] for qi, _ in pairs)
            core_q_glob = [r for r in q_glob if aln_q_min <= r["resseq"] <= aln_q_max]
            clashes_core_20 = count_clashes(core_q_glob, dna_atoms, cutoff=2.0)
            clashes_core_25 = count_clashes(core_q_glob, dna_atoms, cutoff=2.5)

            dup_info = None
            junc_dna_dist = None
            if j_res is not None:
                jr = next(r for r in q_glob if r["resseq"] == j_res)
                d_jd, _, _ = min_atom_dist(np.array(list(jr["atoms"].values())), dna_xyz)
                junc_dna_dist = round(d_jd, 3)
                dup_res = [r for r in q_glob if r["resseq"] in dup_range]
                dup_clashes_20 = count_clashes(dup_res, dna_atoms, cutoff=2.0)
                dup_clashes_25 = count_clashes(dup_res, dna_atoms, cutoff=2.5)
                dup_info = {
                    "duplicated_segment": "".join(r["aa"] for r in dup_res),
                    "model_resseqs": sorted(dup_range),
                    "mean_plddt": round(float(np.mean([r["plddt"] for r in dup_res])), 2),
                    "clashes_lt2A": dup_clashes_20,
                    "clashes_lt25A": dup_clashes_25,
                }
                # 3D-register-aware superposition excluding the duplicated 7-aa segment (92..105)
                # to resolve which copy (Copy 1: 92..98 vs Copy 2: 99..105) occupies helix alpha3
                t_by_r = {r["resseq"]: r for r in t_res}
                core_pairs_3d = [
                    (q_res[qi], t_res[ti])
                    for qi, ti in pairs
                    if not (92 <= q_res[qi]["resseq"] <= 105)
                ]
                Rc, tc, rmsd_core_nodup = kabsch_superpose(
                    np.array([p[0]["atoms"]["CA"] for p in core_pairs_3d]),
                    np.array([p[1]["atoms"]["CA"] for p in core_pairs_3d]),
                )
                q_core_al = {r["resseq"]: r for r in transform_residues(q_res, Rc, tc)}
                t_y1 = 354 if tpl["pdb"] == "4IRI" else 341
                copy_cmp = {}
                for cname, start_r in (("copy1_FLI1_92_98", 92), ("copy2_ERG_99_105", 99)):
                    rows_c = []
                    for k in range(7):
                        qr = q_core_al[start_r + k]
                        tr = t_by_r[t_y1 + k]
                        ca_s = float(np.linalg.norm(qr["atoms"]["CA"] - tr["atoms"]["CA"]))
                        d_dna, _, _ = min_atom_dist(np.array(list(qr["atoms"].values())), dna_xyz)
                        rows_c.append(
                            {
                                "model_res": f"{qr['aa']}{qr['resseq']}",
                                "template_res": f"{tr['aa']}{tr['resseq']}",
                                "plddt": round(qr["plddt"], 2),
                                "ca_shift_core_superposed_A": round(ca_s, 3),
                                "min_to_DNA_A": round(d_dna, 3),
                            }
                        )
                    copy_cmp[cname] = rows_c
                dup_info["core_excl_dup_ca_rmsd_A"] = round(rmsd_core_nodup, 3)
                dup_info["core_excl_dup_n_res"] = len(core_pairs_3d)
                dup_info["copy1_vs_copy2_3d_register"] = copy_cmp

            tag = f"FLI1_ERG_{role}_{jid}_vs_{tpl['pdb']}_{tpl['chain']}"
            aln_path, map_path = save_alignment_and_mapping(
                tag,
                {
                    "system": "FLI1::ERG",
                    "role": role,
                    "protein": name,
                    "model_id": jid,
                    "source_pdb": str(pdb_path.relative_to(BASE_RUNS)),
                    "template_pdb": tpl["pdb"],
                    "template_chain": tpl["chain"],
                    "dna_chains": ",".join(tpl["dna_chains"]),
                    "junction_model_resseq": j_res,
                },
                aln_q,
                aln_t,
                pairs,
                q_res,
                t_res,
                q_glob,
                q_iface,
                iface_t,
                j_res,
            )

            n_id = sum(1 for qi, ti in pairs if q_res[qi]["aa"] == t_res[ti]["aa"])
            results.append(
                {
                    "system": "FLI1::ERG",
                    "role": role,
                    "protein": name,
                    "model_id": jid,
                    "source_pdb": str(pdb_path.relative_to(BASE_RUNS)),
                    "model_length": len(q_res),
                    "junction_model_resseq": j_res,
                    "template_pdb": tpl["pdb"],
                    "template_chain": tpl["chain"],
                    "template_label": tpl["label"],
                    "ligand_or_dna_chains": f"DNA:{','.join(tpl['dna_chains'])}",
                    "n_aligned": len(pairs),
                    "seq_identity_pct": round(100.0 * n_id / len(pairs), 2),
                    "global_ca_rmsd_A": round(rmsd_glob, 3),
                    "interface_n_res": len(i_pairs),
                    "interface_ca_rmsd_A": round(rmsd_iface, 3),
                    "alpha3_ca_rmsd_in_global_A": round(a3_rmsd_in_global, 3)
                    if a3_rmsd_in_global is not None
                    else None,
                    "alpha3_ca_rmsd_local_A": round(a3_rmsd_local, 3)
                    if a3_rmsd_local is not None
                    else None,
                    "clashes_core_dna_lt2A": clashes_core_20,
                    "clashes_core_dna_lt25A": clashes_core_25,
                    "junction_min_to_DNA_A": junc_dna_dist,
                    "duplication_segment_analysis": dup_info,
                    "key_residues": key_metrics,
                    "alignment_file": aln_path,
                    "mapping_file": map_path,
                }
            )
    return results


def main() -> None:
    if not PRED_DIR.is_dir():
        raise SystemExit(f"Missing prediction cache at {PRED_DIR}. Set CFH_STRUCTURE_RUNS.")
    if not TPL_DIR.is_dir():
        raise SystemExit(f"Missing reference structures at {TPL_DIR}. See REPORT.md.")
    ALN_DIR.mkdir(parents=True, exist_ok=True)
    MAP_DIR.mkdir(parents=True, exist_ok=True)

    inv = build_inventory()
    df_struct = pd.read_csv(STRUCT_DIR / "domain_structure_metrics.tsv.gz", sep="\t")

    lpo_mpo = run_lpo_mpo_pilot(df_struct)
    pim3_ulk1 = run_pim3_ulk1_pilot(df_struct)
    fli1_erg = run_fli1_erg_pilot(df_struct)

    all_res = lpo_mpo + pim3_ulk1 + fli1_erg
    summary = {
        "inventory": inv,
        "LPO::MPO": lpo_mpo,
        "PIM3::ULK1": pim3_ulk1,
        "FLI1::ERG": fli1_erg,
    }
    with open(OUT_DIR / "pilot_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    flat_rows = []
    for r in all_res:
        flat_rows.append(
            {
                "system": r["system"],
                "role": r["role"],
                "protein": r["protein"],
                "model_id": r["model_id"],
                "model_length": r["model_length"],
                "junction_model_resseq": r["junction_model_resseq"] or "",
                "template_pdb": r["template_pdb"],
                "template_chain": r["template_chain"],
                "ligand_or_dna_chains": r["ligand_or_dna_chains"],
                "n_aligned": r["n_aligned"],
                "seq_identity_pct": r["seq_identity_pct"],
                "global_ca_rmsd_A": r["global_ca_rmsd_A"],
                "pocket_or_interface_ca_rmsd_A": r.get(
                    "pocket_ca_rmsd_A", r.get("interface_ca_rmsd_A")
                ),
                "alignment_file": r["alignment_file"],
                "mapping_file": r["mapping_file"],
            }
        )
    pd.DataFrame(flat_rows).to_csv(OUT_DIR / "pilot_metrics.tsv", sep="\t", index=False)
    print(
        "DONE! Wrote pilot_summary.json, pilot_metrics.tsv, "
        "inventory_71_models.tsv, kinase_hits_audit.tsv"
    )
    print(f"Total superpositions saved: {len(all_res)}")


if __name__ == "__main__":
    main()
