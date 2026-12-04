# Structural Pilot Report: PR #160 (`fusion-hotspots`) Local ColabFold Models

**Run directory** `runs/structural_pilot_2026-12-03/`

**Source models:** PR #160 (`runs/.domain_structure_work/predictions/set_f6b2876d27c8/`, 71 local ColabFold `model.pdb.gz` files)
**Scope:** Active-site and interface geometry for `LPO::MPO` (heme pocket), `PIM3::ULK1` (ATP pocket + junction-spanning kinase audit), and `FLI1::ERG` (ETS–DNA template overlay), each benchmarked directly alongside its 5' and 3' parental ColabFold models, plus a gated AlphaFold 3 (AF3) parental ETS–DNA benchmark specification.

---

## 1. Inventory & Target Mapping

- **Local coordinate inventory verified:** Exactly **71** `job_*/model.pdb.gz` files under `.domain_structure_work/predictions/set_f6b2876d27c8/` matching all **71** unique jobs in `domain_structure_2026-11-13/run_manifest.json` and `domain_structure_metrics.tsv.gz` (27 shortlisted chimeras + 44 unique parental models; difference = `∅`). Full table: `inventory_71_models.tsv`.
- **Junction-spanning kinase audit:** Across the 27 structured chimeras in PR #160, **`PIM3::ULK1` (`PF00069`) is the sole modeled kinase domain** (`n = 1/27`). Upstream in PR #1 (`domain_function_seq_2026-11-11/domain_function_metrics.tsv.gz`), there are **112** junction-spanning kinase hits (`PF00069` / `PF07714`), including high-recurrence `clean_reconstitution` (`likely_intact`) fusions not yet modeled in #160 (e.g., `ERBB3::EGFR` [n=104], `MAP4K4::MINK1` [n=70], `PRKAA2::PRKAA1` [n=48], `RPS6KA2::RPS6KA1` [n=44], `EGFR::ERBB3` [n=43], `PIM1::PIM3` [n=38], `MAST1::MAST2` [n=24], `MAPK12::MAPK11` [n=22], `YES1::FYN` [n=14]). Full audit: `kinase_hits_audit.tsv`.

| System | Pfam | Junction Class | PR #160 Flag | Chimera Model ID (len, junc res) | 5' Parent Model ID (len) | 3' Parent Model ID (len) | Chimera pLDDT / Junc pLDDT / PAE / Interhalf PAE |
|---|---|---|---|---|---|---|---|
| **LPO::MPO** | PF03098 | `clean_reconstitution` (0 indel) | `fold_supported` (`S1_all_pass`) | `job_00c5c3adbcd93664` (605, G262) | `job_fe3b0ecb1dda3597` (605, LPO) | `job_0fc9e48fd4c19caf` (603, MPO) | 92.93 / 93.32 (min 86.94) / 4.43 / 4.88 |
| **PIM3::ULK1** | PF00069 | `tandem_duplication_or_insertion` (+77 aa) | `fold_doubtful` (`D3;D4;D5`) | `job_a67cb310a36ae844` (399, A197) | `job_763ed499d54530e8` (314, PIM3) | `job_e02959dbabb139d4` (308, ULK1) | 88.08 / 78.93 (min 39.12) / 14.68 / 24.56 |
| **FLI1::ERG** | PF00178 | `tandem_duplication_or_insertion` (+7 aa) | `fold_doubtful` (`D4`) | `job_47c289e5003afbfe` (150, I98) | `job_03a94fc9ca22fbb8` (143, FLI1) | `job_0d8ca49e544398c8` (143, ERG) | 89.60 / 77.65 (min 50.59) / 4.48 / 5.76 |

---

## 2. Pilot 1: `LPO::MPO` — Heme-Pocket Geometry

**Templates cached:** `5MFA:A` (1.20 Å human proMPO, single continuous chain, `HEM:A:812`, `CA:A:813`) and `2R5L:A` (2.40 Å bovine LPO, single continuous chain, `HEM:A:618`, `CA:A:607`). *(Mature cleaved human MPO `1CXP` was also cached for reference; single-chain `5MFA:A` avoids proteolytic chain-break artifacts.)*

### 2.1 Superposition Summary (Chimera + Both Parents)

| Model | Role | Template | Seq ID | Global Cα RMSD | Pocket Cα RMSD (≤8 Å HEM) | Pocket Heavy-Atom RMSD | Ca²⁺ Loop Cα Shift (mean O–Ca²⁺) | Non-cov HEM Clashes (<2.0 Å) | Junction Cα to Fe |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `job_00c5c3adbcd93664` | **LPO::MPO** | `5MFA:A` | 81.57% | 2.235 Å | **0.471 Å** | **0.971 Å** | 0.638 Å (2.524 Å) | 2 (min 0.667 Å) | 17.348 Å |
| `job_fe3b0ecb1dda3597` | LPO (5') | `5MFA:A` | 57.19% | 2.106 Å | 0.567 Å | 1.020 Å | 0.598 Å (2.552 Å) | 2 (min 1.048 Å) | — |
| `job_0fc9e48fd4c19caf` | MPO (3') | `5MFA:A` | 100.00% | 1.410 Å | 0.392 Å | 0.902 Å | 0.578 Å (2.483 Å) | 2 (min 0.974 Å) | — |
| `job_00c5c3adbcd93664` | **LPO::MPO** | `2R5L:A` | 68.80% | 2.550 Å | 1.365 Å | 1.583 Å | 0.454 Å (2.496 Å) | 3 (min 0.317 Å) | 17.106 Å |
| `job_fe3b0ecb1dda3597` | LPO (5') | `2R5L:A` | 84.20% | 2.551 Å | 1.328 Å | 1.984 Å | 0.369 Å (2.574 Å) | 2 (min 0.633 Å) | — |
| `job_0fc9e48fd4c19caf` | MPO (3') | `2R5L:A` | 56.78% | 2.649 Å | 1.333 Å | 1.556 Å | 0.609 Å (2.471 Å) | 3 (min 0.769 Å) | — |

### 2.2 Hybrid Active-Site Decomposition (`LPO::MPO` vs `5MFA:A`)

| Functional Role | Chimera Residue | Parent Origin | Template (`5MFA:A`) | pLDDT | Cα Shift | Functional Atom–Fe (Model / Crystal) | Min Heavy–HEM (Model / Crystal) |
|---|---|---|---|---:|---:|---:|---:|
| Proximal Fe ligand | **H362** | **MPO (3')** | H502 | 94.7 | 0.33 Å | 1.59 / 2.10 Å | 1.59 / 2.10 Å |
| Distal catalytic His | **H119** | **LPO (5')** | H261 | 95.4 | 0.61 Å | 5.66 / 5.67 Å | 5.35 / 5.30 Å |
| Distal Gln | **Q115** | **LPO (5')** | Q257 | 97.0 | 0.29 Å | 5.36 / 5.09 Å | 3.00 / 3.22 Å |
| Distal catalytic Arg | **R265** | **MPO (3')** | R405 | 90.1 | 0.91 Å | 7.80 / 7.92 Å | 4.08 / 3.36 Å |
| Covalent ester Asp | **D118** | **LPO (5')** | D260 | 96.3 | 0.42 Å | 6.58 / 6.04 Å | 1.48 / 1.58 Å |
| Covalent ester Glu | **E268** | **MPO (3')** | E408 | 93.2 | 0.98 Å | 6.88 / 6.27 Å | 2.95 / 1.42 Å |
| **MPO sulfonium Met** | **M269** | **MPO (3')** | M409 *(LPO: H269/Q259)* | 94.8 | 1.00 Å | 8.62 / 8.23 Å | 2.13 / 1.74 Å |

**Interpretation:** `LPO::MPO` is **geometrically compatible with the transferred heme pose**. Its pocket Cα RMSD (`0.471 Å`) and pocket heavy-atom RMSD (`0.971 Å`) to human proMPO (`5MFA:A`) sit squarely between the MPO (`0.392 Å`) and LPO (`0.567 Å`) parents, with identical apo-model side-chain overlap counts (`2` non-covalent residues <2.0 Å, matching both parents) and an intact Ca²⁺-binding loop (mean O–Ca²⁺ `2.524 Å`). The clean junction at `G262` (`17.35 Å` from heme Fe) creates a **true hybrid active site**: 5' LPO supplies the distal pocket (`Q115`, `D118`, `H119`) and Ca²⁺ loop, while 3' MPO supplies the proximal Fe ligand (`H362`), distal `R265`, ester `E268`, and—critically—the **MPO-specific sulfonium-forming `M269`** (which is `H269` in human LPO and confers MPO's distinctive chlorinating redox potential).

---

## 3. Pilot 2: `PIM3::ULK1` — ATP-Pocket Geometry & Kinase Audit

**Templates cached:** `1YXT:A` (2.00 Å human PIM1 + AMP-PNP `ANP:A:322`; PIM3 has no experimental PDB structure and shares 73.5% identity with PIM1) and `4WNO:A` (1.56 Å human ULK1 + ATP-site inhibitor `3RF:A:401`).

### 3.1 Superposition Summary (Chimera + Both Parents)

| Model | Role | Template | Seq ID | Global Cα RMSD | N-lobe Cα RMSD | C-lobe Cα RMSD | Pocket Cα RMSD | Lys–Glu Salt Bridge (Model / Crystal) | Clashes <2.0 Å (min dist) | HRD / DFG Counts |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `job_a67cb310a36ae844` | **PIM3::ULK1** | `1YXT:A` | 56.67% | **15.710 Å** | 1.440 Å | **17.404 Å** | **4.189 Å** | 2.875 / 2.894 Å (K60–E81) | 0 (2.18 Å) | **2× HRD (159, 227); 2× DFG (180, 256)** |
| `job_763ed499d54530e8` | PIM3 (5') | `1YXT:A` | 73.53% | 1.788 Å | 1.354 Å | 1.878 Å | **0.674 Å** | 2.960 / 2.894 Å (K60–E81) | 2 (1.17 Å) | 1× HRD (159); 1× DFG (180) |
| `job_e02959dbabb139d4` | ULK1 (3') | `1YXT:A` | 28.14% | 5.688 Å | 4.519 Å | 5.937 Å | 1.358 Å | 3.530 / 2.894 Å (K46–E63) | 2 (1.38 Å) | 1× HRD (136); 1× DFG (165) |
| `job_a67cb310a36ae844` | **PIM3::ULK1** | `4WNO:A` | 75.28% | **14.718 Å** | 5.352 Å | 5.641 Å | **13.976 Å** | 2.875 / 2.770 Å (K60–E81) | **6 (0.196 Å)** | **2× HRD (159, 227); 2× DFG (180, 256)** |
| `job_763ed499d54530e8` | PIM3 (5') | `4WNO:A` | 30.43% | 3.713 Å | 4.901 Å | 2.670 Å | 2.540 Å | 2.960 / 2.770 Å | 0 (2.75 Å) | 1× HRD; 1× DFG |
| `job_e02959dbabb139d4` | ULK1 (3') | `4WNO:A` | 99.27% | 1.485 Å | 1.933 Å | 1.063 Å | **0.682 Å** | 3.530 / 2.770 Å (K46–E63) | 0 (2.37 Å) | 1× HRD; 1× DFG |

### 3.2 Structural Mechanism of ATP-Pocket Disruption

- **Duplicated catalytic core:** The junction (`A197`, `8.28 Å` from `3RF` / `12.46 Å` from `ANP`) splices 5' PIM3 (`1..196`, containing the P-loop, `VAIK` K60, αC E81, hinge L114, `HRD` 159–161, `DFG` 180–182, and activation loop start) into 3' ULK1 (`197..399`) **upstream of ULK1's own `HRD` (227–229) and `DFG` (256–258)**, creating a **77-aa tandem duplication of the catalytic-loop/DFG segment**.
- **Unpacked split lobes:** Individually, the 5' PIM3 half (`1..196`) aligns to `1YXT:A` at `1.267 Å` Cα RMSD (169 res) with an intact `K60–E81` salt bridge (`2.875 Å`), and the 3' ULK1 half (`197..399`) aligns to `4WNO:A` at `1.201 Å` Cα RMSD (175 res). However, the two halves **fail to pack into a unified kinase fold** (`interhalf_pae = 24.56 Å`, `pTM = 0.50`, global RMSD `14.7–15.7 Å`, pocket RMSD `4.19 Å` vs `1YXT` and `13.98 Å` vs `4WNO`). In the 5' half alone, `HRD` D161 (`2.83 Å` pocket shift) and `DFG` D180 (`1.55 Å` shift, clashing at `1.11 Å` with `ANP:O2G`) lack the stabilizing C-lobe αF–αI core.
- **Verdict:** **The `PIM3::ULK1` model shows ATP-pocket distortion** relative to both templates. To test ATP-pocket competence in clean-reconstitution chimeric kinases, modeling should be expanded to the top unmodeled PR #1 `clean_reconstitution` kinase hits in `kinase_hits_audit.tsv` (e.g., `PIM1::PIM3`, `EGFR::ERBB3`, `YES1::FYN`, `MAP4K4::MINK1`).

---

## 4. Pilot 3: `FLI1::ERG` — ETS–DNA Template Overlay

**Templates cached:** `4IRI:A` (2.77 Å human ERG ETS + 12-bp `GACCGGAAGTGG` duplex, chains `B,C`) and `5JVT:A` (3.10 Å human FLI1 ETS + 11-bp `GACCGGAAGTG` duplex, chains `B,C`).

### 4.1 Superposition Summary (Chimera + Both Parents)

| Model | Role | Template | Seq ID | Global Cα RMSD | Core-excl-Dup Cα RMSD | Interface Cα RMSD (≤6 Å DNA) | α3 Cα RMSD (global) | Core Clashes <2.0 Å (min dist) |
|---|---|---|---:|---:|---:|---:|---:|---|
| `job_47c289e5003afbfe` | **FLI1::ERG** | `4IRI:A` | 97.87% | 2.675 Å | **1.384 Å** (87 res) | 3.916 Å | 5.978 Å *(seq-aln)* | 7 (1.062 Å, R88:NH2–DG6:O6) |
| `job_03a94fc9ca22fbb8` | FLI1 (5') | `4IRI:A` | 97.87% | **0.642 Å** | — | **0.462 Å** | **0.274 Å** | 2 (1.384 Å, R91:NH1–DG5:N7) |
| `job_0d8ca49e544398c8` | ERG (3') | `4IRI:A` | 100.00% | **0.676 Å** | — | **0.559 Å** | **0.285 Å** | 3 (1.621 Å, R91:NH1–DG5:N7) |
| `job_47c289e5003afbfe` | **FLI1::ERG** | `5JVT:A` | 98.96% | 3.106 Å | **1.662 Å** (89 res) | 3.933 Å | 6.026 Å *(seq-aln)* | 3 (1.278 Å, R91:NH1–DG5:O6) |
| `job_03a94fc9ca22fbb8` | FLI1 (5') | `5JVT:A` | 100.00% | 1.183 Å | — | **0.327 Å** | 0.625 Å | 2 (0.917 Å, R91:NH1–DG5:N7) |
| `job_0d8ca49e544398c8` | ERG (3') | `5JVT:A` | 96.88% | 1.419 Å | — | **0.330 Å** | 0.692 Å | 3 (1.054 Å, R91:NH1–DG5:N7) |

### 4.2 3D-Register Analysis of the 7-aa `YYYDKNI` Tandem Duplication

The junction at `I98` duplicates the 7-residue C-terminal half of recognition helix α3 (`ALR-YYYDKNI | YYYDKNI-MTK`). A naive sequence alignment shifts the gap and artificially inflates α3 RMSD (`5.98 Å`). Superposing on the conserved non-duplicated ETS core (`87` residues, Cα RMSD `1.384 Å` to `4IRI:A`) resolves the actual 3D register:

| Template (`4IRI:A`) | Copy 1 (5' FLI1, 92–98): Res (pLDDT) / Cα Shift / min DNA | Copy 2 (3' ERG, 99–105): Res (pLDDT) / Cα Shift / min DNA | Structural Assignment in Chimera |
|---|---|---|---|
| **Y354** (`GGAA` A7) | **Y92 (85.2) / 0.89 Å** / 1.48 Å | Y99 (56.0) / 13.99 Å / 9.75 Å | **Copy 1 occupies canonical α3** |
| **Y355** (`PO4` C16) | **Y93 (82.4) / 0.77 Å** / 2.02 Å | Y100 (50.8) / 12.67 Å / 10.52 Å | **Copy 1 occupies canonical α3** |
| **Y356** (`PO4` C4) | **Y94 (78.2) / 0.74 Å** / 2.10 Å | Y101 (52.0) / 11.14 Å / 11.93 Å | **Copy 1 occupies canonical α3** |
| D357 | D95 (71.7) / 4.96 Å / 2.18 Å | D102 (56.1) / 6.92 Å / 8.39 Å | **Extruded solvent bulge (D95–D102)** |
| **K358** (`PO4` A15) | K96 (61.0) / 6.22 Å / 5.69 Å | K103 (59.2) / 2.74 Å / 5.75 Å | **Phosphate-contacting Lys displaced** |
| N359 | N97 (50.6) / 10.04 Å / 5.43 Å | **N104 (69.6) / 0.70 Å** / 9.40 Å | **Copy 2 re-enters canonical ETS fold** |
| I360 | I98 (56.7) / 13.23 Å / 7.59 Å | **I105 (82.8) / 0.70 Å** / 6.78 Å | **Copy 2 re-enters canonical ETS fold** |

- **Key finding:** `FLI1::ERG` **retains the canonical ETS core and DNA-reading α3 register** (`R88`, `R91`, `Y92`, `Y93`, `Y94`, plus wing contacts `W72` [0.96 Å] and `Y114` [0.45 Å]) and **extrudes the 7-aa duplication (`D95–D102`, mean pLDDT `60.93`) away from the DNA duplex with ZERO steric clashes** (duplicated segment min distance to DNA = `5.27 Å` in `4IRI`, `4.92 Å` in `5JVT`).
- **Key caveat:** Both copies of the α3 C-terminal phosphate-contacting lysine (`K96` / `K103`, corresponding to `4IRI K358`, `3.00 Å` to `C:DA15 OP2`) are displaced (`5.69–5.75 Å` from DNA), and apo ColabFold cannot determine whether DNA binding stabilizes this extruded bulge or alters `GGAA` affinity/specificity.

---

## 5. AlphaFold 3 (AF3) Parental ETS–DNA Benchmark (Gated Before Fusion Interpretation)

To prevent over-interpreting AF3 protein–DNA predictions (which can suffer from high-`ipTM` non-specific electrostatic DNA docking), we built a **two-stage, ready-to-run AF3 benchmark package** under `af3_ets_dna_benchmark/`:

- **Constructs:** Minimal ETS domains matching crystallized `4IRI`/`5JVT` boundaries (`98 aa` for parental FLI1 and ERG; `105 aa` for `FLI1::ERG`) across 5 seeds (`[1, 2, 3, 4, 5]`), with full PR #160 flanked sequences also archived in `benchmark_spec.json`.
- **7-Duplex Experimental Panel (`duplex_panel.tsv`):**
  1. `pos_4IRI_12bp_GGAA` (`GACCGGAAGTGG`) — crystallized ERG–DNA high-affinity consensus (`4IRI`).
  2. `pos_5JVT_11bp_GGAA` (`GACCGGAAGTG`) — crystallized FLI1–DNA high-affinity consensus (`5JVT`).
  3. `weak_GGAT_12bp` (`GACCGGATGTGG`) — A→T at `GGAA` +4 (disrupts α3 Tyr354/341 contact; ~10–30× weaker).
  4. `weak_GGTA_12bp` (`GACCGGTAGTGG`) — A→T at `GGAA` +3 (weak core mutant).
  5. `nonbind_GTAA_12bp` (`GACCGTAAGTGG`) — G→T at invariant `GGAA` +2 (abolishes α3 Arg350/337 H-bond; >100× loss).
  6. `neg_scrambled_12bp` (`GACTCAGTCAGG`) — GC-matched (58.3%) non-ETS control.
  7. `neg_ATrich_12bp` (`GATATTAATATC`) — AT-rich (16.7% GC) electrostatic control.
- **Stage 1 (`af3_server_stage1_parents.json`, 14 jobs: FLI1 & ERG × 7 duplexes) — Mandatory Gating Criteria:**
  1. **Positive confidence:** Both parents on `pos_4IRI` & `pos_5JVT` achieve mean `ipTM >= 0.70`, mean `interface_PAE <= 6.0 Å`, `ranking_score >= 0.75`.
  2. **Crystal contact recovery:** ≥4/5 seeds recover `Arg1–G6(O6/N7) <= 3.5 Å`, `Arg2–G5(O6/N7) <= 3.5 Å`, `Tyr1–A7(N6) <= 4.0 Å`, and interface backbone RMSD `<= 2.0 Å` to `4IRI`/`5JVT`.
  3. **Positive-vs-nonbinding separation:** Mean `ipTM(pos) - ipTM(neg_controls) >= 0.15` AND `Delta_interface_PAE <= -3.0 Å` (AUROC `>= 0.85`). If scrambled/AT-rich controls score `ipTM >= 0.70` with `<0.15` separation, **Stage 2 `FLI1::ERG` binding claims must be withheld**.
  4. **Core-mutant sensitivity:** `pos_4IRI_12bp_GGAA` must outperform `nonbind_GTAA_12bp` in `ipTM` and/or canonical Arg–G readout.
- **Stage 2 (`af3_server_stage2_chimera_GATED.json`, 7 jobs: `FLI1::ERG` × 7 duplexes):** Executed and interpreted **only after Stage 1 passes all 4 gates**.

---

## 6. Exploratory Dynamics Note

> **Status: Explicitly Exploratory.** All structural inferences above are derived from static apo ColabFold models and rigid-body holo/DNA template overlays. Any flexibility or dynamics discussion below is hypothesis-generating only and must not be treated as confirmatory evidence of activity or binding.

- **`LPO::MPO`:** High pLDDT (`90.1–97.0` at the reported active-site and junction residues; `PAE = 4.43 Å`) supports the modeled scaffold geometry. Exploratory holo-heme MD (with explicit Fe(III)-heme, Ca²⁺, and covalent Asp118/Glu268/Met269 linkages modeled alongside LPO and MPO parents) could probe whether the hybrid LPO-distal / MPO-proximal pocket alters active-site water access or halide channel geometry.
- **`PIM3::ULK1`:** Very high inter-half PAE (`24.56 Å`) and low junction pLDDT (`min 39.12`) indicate two largely decoupled structural halves tethered by a flexible linker; exploratory MD is **low priority** here because the primary defect is a 77-aa catalytic-core duplication rather than subtle loop dynamics.
- **`FLI1::ERG`:** The extruded 7-aa `YYYDKNI` bulge (`D95–D102`, pLDDT `50.6–71.7`) is the primary flexible element. Only *after* Stage 1/2 AF3 ETS–DNA benchmarking passes, short exploratory MD of `FLI1::ERG`–`GGAA` vs parental FLI1/ERG–`GGAA` complexes could test whether the `D95–D102` bulge samples conformations that restore the `K96`/`K103` phosphate contact or destabilize α3.

---

## 7. Output Manifest & Reproducibility

The pilot directory contains the following files.
- **Scripts:** `scripts/run_structural_pilot.py`, `scripts/build_af3_ets_benchmark.py`
- **Inventory & Audits:** `inventory_71_models.tsv`, `kinase_hits_audit.tsv`
- **Master Metrics:** `pilot_summary.json`, `pilot_metrics.tsv`
- **Cached RCSB Templates:** `templates/{5MFA,1CXP,2R5L,4WNO,1YXT,4IRI,5JVT}.pdb`
- **Retained Pairwise Alignments (18 files):** `alignments/<system>_<role>_<job_id>_vs_<pdb>_<chain>.aln.txt`
- **Retained 1-to-1 Residue Mappings (18 files):** `mappings/<system>_<role>_<job_id>_vs_<pdb>_<chain>.mapping.tsv`
- **AF3 Parental ETS–DNA Benchmark:** `af3_ets_dna_benchmark/{benchmark_spec.json,duplex_panel.tsv,af3_server_stage1_parents.json,af3_server_stage2_chimera_GATED.json}`

## 8. Scoring parental AF3 confidence

After the 14 Stage 1 jobs have run, place their extracted **local AF3**
output directories under one results directory. Preserve the job names
from the Stage 1 input batch and the `seed-*_sample-*` subdirectories.

```sh
python3 runs/structural_pilot_2026-12-03/scripts/score_af3_ets_confidence.py \
  /path/to/af3/results --chains A B C > ets_parent_confidence.json
```

Supply the protein, forward DNA, and reverse DNA chain IDs in that
order. When the summary omits chain IDs, this order must also match
the summary matrix. The script selects the highest-ranking available
sample within each seed and averages the two protein–DNA pairwise
ipTM values. It retains the individual strand scores and marks jobs
with missing seeds as incomplete.

The confidence comparison uses the 12-bp duplexes and averages seeds
within each duplex before calculating AUROC. The 11-bp positive is
reported with the other jobs and excluded from that comparison.
Each parent has one matched-length positive, so AUROC is descriptive
for this small panel. The weak mutants are reported individually.
Control labels in the input specification are hypotheses wherever
binding measurements for the exact construct and duplex are unavailable.

This report leaves Stage 2 unresolved. Interfacial PAE, crystal-contact
recovery, pose agreement, and independent support for control labels
still need evaluation. For a Server-only rerun, first confirm that the
returned outputs identify separate seeds. Ranked samples from one seed
cannot stand in for five seeds.

## Re-running the static pilot

The tables and overlays were generated from the #160 prediction cache.
Set `CFH_STRUCTURE_RUNS` to the directory containing the cache and the
`domain_structure_2026-11-13` and `domain_function_seq_2026-11-11` runs.
The scripts use the repository's Python dependencies.

From this pilot directory, download the original experimental templates
and verify their checksums before running the analysis.

```sh
mkdir -p templates
for id in 1CXP 1YXT 2R5L 4IRI 4WNO 5JVT 5MFA; do
  curl --fail --location "https://files.rcsb.org/download/${id}.pdb" --output "templates/${id}.pdb"
done
shasum -a 256 -c template_checksums.sha256
CFH_STRUCTURE_RUNS=/path/to/source/runs python scripts/run_structural_pilot.py
CFH_STRUCTURE_RUNS=/path/to/source/runs python scripts/build_af3_ets_benchmark.py
```

Pocket and interface values describe static template overlays. Binding,
cofactor incorporation, and activity remain unassessed.

## Foldseek structural neighbors

Run the nine pilot models against a local Foldseek database. For a
reference-panel check, use the `templates` directory from the static pilot.
Use Python 3.10 or later and a Foldseek executable on PATH.

```sh
python scripts/run_foldseek_pilot.py templates new_reference_panel_run \
  --database-label "Seven pilot RCSB reference structures"
```

The runner saves raw alignments, a per-model summary, and
`record_evidence.tsv`. The evidence table joins to #160 by `record_id`
after validating the fusion and its exact chimera and parent model IDs.
The default E-value cutoff is 0.001. A junction-spanning hit must pair
five query residues immediately before the reported junction index and
five starting at that index. Query residues opposite target gaps do
not count.

The checked-in reference-panel run used the same seven structures as
the template-overlay pilot. LPO::MPO's top hit was human proMPO
(`5MFA_A`, 94.7% query paired; 5/5 residues paired on each side).
PIM3::ULK1's top hit was ULK1 (`4WNO`, 66.7% query paired; 0/5 and 5/5).
FLI1::ERG's top hit was FLI1 (`5JVT_A`, 63.3% query paired; 5/5 and 0/5).
The accepted PIM3::ULK1 and FLI1::ERG hits all missed the strict junction
criterion. Foldseek can skip insertions even when the aligned core
remains similar. Interpret these results alongside the template overlays.

A search against a release-labeled experimental PDB database is still
needed to compare the expected families with alternatives. The reference
panel was selected to represent the expected families.
