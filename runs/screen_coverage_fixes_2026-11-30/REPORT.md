# Screen coverage fixes: before / after

**Headline unchanged.** No cohort gains a convincing clean domain-completing
fusion. Every row the fixes newly put in a translated class (or in one under the
alternative coordinate convention) was run through the pilot's artefact flags
and strict test. **0 of 1,576 such rows are strict and clean** in any of the four
open RNA tables. MSK-IMPACT has no clean row before or after. The PCAWG DNA screen
still has 0 clean rows, and all 16 of its non-trivial rows stay `not_assessed`.

BEFORE comes from three places:

- **Open RNA tables:** the committed pilot outputs (`runs/domain_screen_pilot_2026-11-10`). Their normalized inputs are SHA-256-identical to the pilot's.
- **MSK-IMPACT:** re-run at `origin/main` on the re-downloaded archive. It reproduces the pilot's 90 rows and class counts exactly.
- **PCAWG:** re-run at `origin/main`. It matches #161 except for one Genome Nexus annotation row (482 → 481).

AFTER is this branch. The screens ran at `427a40e`. `src/` was unchanged after that except `uniprot.py`, which only the sequence passes use. Full tables are in `report_tables.md`; per-row changes are in `changed_rows/`. Commands, input hashes and caches are in `run_manifest.json`.

## What each fix recovered

| Fix | MSK | TARGET SF | TARGET cons. | DepMap | TCGA+GTEx | PCAWG |
|---|---:|---:|---:|---:|---:|---:|
| 1. ambiguous-breakpoint rows, before → after | 2 → 2 | 3,728 → 0 | 3,970 → 0 | 202 → 0 | 35,623 → 2 | 807 → 47 |
| 1. … resolved by gene name, now a real call | 0 | 5 | 5 | 63 | 547 | 3 |
| 1. … resolved, but the product reuses a shared cluster exon (counted not_assessed) | 0 | 3,717 | 3,959 | 139 | 35,071 | 716 |
| 2. out_of_frame but in frame under the other convention → `frame_convention_dependent` | 1 | 25 | 52 | 476 (+4 via fix 3) | 733 | 0 |
| 3. rows snapped ≤3 nt onto a splice site | 2 | 0 | 25 | 986 | 1 | 0 |
| 4. RNA `mid_exon_dna` → `splice_mediated` (label only) | — | 2,766 | 5,509 | 29,463 | 82,248 | — |
| 5. input rows whose partner now resolves via its current symbol | 22 | 689 | 791 | 332 | 461 | 34 |
| 5. events whose retired symbol resolves under neither name (counted) | 1 | 35 | 35 | 695 | 19,501 | 2 |
| 7. PCAWG `breakpoint_repeat_flag` not_assessed | | | | | | 161 → 0 |

**1. Gene clusters.**
- **Scale.** 44,332 rows were "ambiguous genomic breakpoints" before (the investigation estimated ~48,408; I could not reproduce that definition). 44,317 are now assigned from the partner the row names, provided the named position lies in that gene's own locus and the other position in the other partner's.
- **Shared exons.** Protocadherin and UGT1A genes share their constant exons, so 43,602 of those products are just the 5' gene's own isoform (variable exon 1 spliced to the shared exons). They are now an explicit `no_transcript_model` row ("shared cluster exon; not assessed"), never a domain call.
- **Real recoveries:** 209 clean, 414 `not_split_on_both`, plus 92 other `no_transcript_model` reasons. The clean rows are HIF3A::EPAS1 (202) and EPAS1::HIF3A (1), which were "ambiguous" only because the positional check ignores chromosomes (HIF3A's chr19 coordinate falls inside EPAS1's chr2 locus), plus NME1-NME2::NME1 (6).
- **Not assigned (counted):** 2 rows without gene names, and partner breakpoints whose names contradict their positions.

**2. Frame.**
- **What changed.** All 1,287 `out_of_frame` rows that are in frame under the 3'-base-dropped convention become `frame_convention_dependent`. Both frame statuses are reported, plus the class under the alternative convention (`alternative_convention_class`). 4 more DepMap rows reach this class through the fix-3 snap. No other class is relabelled.
- **Alternative-convention classes:** 749 clean, 379 tandem/insertion, 148 gap, 9 ambiguous register, 4 premature stop, 2 not split.
- **Flags.** Each RNA row was flagged and judged on its alternative class; the one MSK row (HCK::LYN, a gap) was not. None is strict and clean. Two pass all flags as non-clean calls: COX4I1::COX4I2 (a 47-residue insertion) and SERPINA10::SERPINA12 (a 90-residue insertion). Each is one TCGA tumor sample with 3 or 1 split reads, so neither is a candidate.

**3. Near-splice-site rows.** RNA junctions and `IMPRECISE` DNA breakpoints 1–3 nt from the splice site they rely on are moved onto it (`SPLICE_SNAP_MAX_NT = 3`), recorded in `splice_site_snap` and in the per-side nt columns. Precise DNA breaks are never moved. 1,014 rows were snapped. `splice_site_unresolved` falls from 1,177 → 208 in DepMap and 26 → 3 in TARGET consolidated. Snapped rows land mostly in `not_split_on_both` (812), `out_of_frame` (145) and `gap_or_deletion` (31).

**4. RNA junction labels.** Open-table rows carry `junction_evidence = rna_splice_junction`. A last-base/first-base exon join on annotated splice sites is labelled `splice_mediated`. 119,986 rows were relabelled. The relabel by itself changes no class: the 482 relabelled rows that changed class are all `out_of_frame → frame_convention_dependent` (fix 2).

**5. Retired symbols.**
- **The map.** An explicit HGNC previous-symbol map (`src/cfh/mapping/data/hgnc_previous_symbols.tsv.gz`, dated and hashed), consulted only after Genome Nexus 404s the symbol as given. It covers MARCH*, SEPT*, MTL5 and others; EGFR::SEPT14 in MSK now resolves.
- **Unresolved symbols.** A retired symbol whose current symbol also fails (HIST1H2BM, AIM1, IGH@, IGL@, WRB…) is listed and counted in the screen summary with a `not_assessed` note, and warned on stderr. It is never a silent "no transcript".
- **Downstream.** UniProt was still queried with the old symbol, so `uniprot.py` now queries the current symbol and refetches cache entries looked up otherwise. That moves 37 existing sequence records from `not_assessed` to `likely_intact`.

**6. Selenoproteins (113 rows): not modelled.** These rows are now an explicit, counted reason: `not_assessed: selenoprotein parent (in-frame UGA selenocysteine recoding is not modelled)`, reported in `tier_counts` as `unbuilt_rows_not_assessed`. Recoding depends on a SECIS element in the 3' UTR, which in a fusion comes from the partner, so I judged correct handling out of scope.

**7. PCAWG repeats.**
- **The tracks.** The flags stage reads the pilot's hg19 `genomicSuperDups` and `rmsk`, SHA-256-checked; a missing or different file stops the stage. `breakpoint_repeat_flag` is now flagged on 109 rows and passes on 55 (it was 161 `not_assessed`).
- **Tiers.** The final DNA tiers stay `not_assessed` (16 rows), because PCAWG consensus calls carry no split-read counts.

**8. Fail-safes.** The handoff export reads PCAWG inputs only through `pcawg_run_files`, which raises on a missing file. Leaving the DNA cases out takes an explicit `--exclude-pcawg`, recorded in the package. The PCAWG screen script raises on any missing input. A test fails while any committed PCAWG records/metrics copy exists outside `runs/pcawg_tcga_sv_screen_2026-11-13`.

## Classes and tiers

| Class (shared-family rows) | MSK | TARGET SF | TARGET cons. | DepMap | TCGA+GTEx | PCAWG |
|---|---|---|---|---|---|---|
| clean_reconstitution | 0 → 0 | 602 → 605 | 819 → 822 | 9,567 → 9,597 | 24,728 → 24,914 | 0 → 0 |
| ambiguous_junction_register | 0 → 0 | 65 → 65 | 95 → 95 | 1,802 → 1,821 | 9,449 → 9,467 | 0 → 0 |
| gap_or_deletion | 0 → 0 | 21 → 21 | 116 → 116 | 243 → 274 | 809 → 809 | 4 → 4 |
| tandem_duplication_or_insertion | 2 → 2 | 94 → 94 | 211 → 211 | 317 → 319 | 1,286 → 1,286 | 1 → 1 |
| out_of_frame | 2 → 1 | 60 → 35 | 103 → 52 | 585 → 253 | 4,010 → 3,277 | 7 → 7 |
| frame_convention_dependent | 0 → 1 | 0 → 25 | 0 → 52 | 0 → 480 | 0 → 733 | 0 → 0 |
| splice_site_unresolved | 3 → 1 | 0 → 0 | 26 → 3 | 1,177 → 208 | 20 → 19 | 4 → 4 |
| not_split_on_both | 66 → 68 | 2,008 → 2,010 | 6,436 → 6,460 | 20,904 → 21,785 | 46,911 → 47,290 | 145 → 148 |
| no_transcript_model | 17 → 17 | 6,004 → 5,999 | 6,543 → 6,538 | 6,715 → 6,652 | 47,751 → 47,205 | 8,311 → 8,277 |

No row left a translated class in any cohort. The pilot's strict junctions (5, all TCGA+GTEx) can only lose that status: the fixes only add shared-family calls to samples, so the burden flag can only rise.

| Sequence tier (records) | Before | After |
|---|---:|---:|
| likely_intact | 2,178 | 2,227 |
| uncertain | 584 | 589 |
| likely_broken | 147 | 147 |
| not_assessed | 125 | 89 |

- **Baseline records.** Re-building all 56,216 rows of the pilot's `combined_candidates` with this branch gives the same 3,034 record IDs. 113 rows are now the explicit selenoprotein reason.
- **Tier moves.** 37 records move `not_assessed → likely_intact` (fix 5, UniProt). 18 new records come from recovered rows: 12 likely_intact, 5 uncertain, 1 not_assessed. Every one of those rows fails the strict flag test.
- **PCAWG.** Sequence tiers (4 likely_broken, 1 uncertain, 11 not_assessed over 16 rows) and final tiers are unchanged.

## Named cases

FLI1::ERG, STAT5B::STAT5A, GPC4::GPC3, GPC3::GPC4, LPO::MPO, PIM3::ULK1 and MAP3K3::STRADA have the same class counts in every cohort. Only their RNA mechanism label changed, to `splice_mediated`. Three named rows changed, all through fix 2:

- **GPC6::GPC5:** one DepMap row and one TCGA+GTEx row, `out_of_frame → frame_convention_dependent`. Under the alternative convention each is a 413-residue deletion.
- **HCK::LYN:** one MSK row, the same move. Under the alternative convention it is a 4-residue deletion.

None is clean under either convention. MAP3K3::STRADA now has an assessed repeat flag (pass); its final tier is still `not_assessed`.

## Not done

- **The duplicate PCAWG copy is not on `main`.** It lives in open PR #160 (`runs/domain_stability_plm_2026-11-13/inputs/`). This PR re-runs PCAWG, so that copy is now stale. The new test fails on the #160 tree; #160 must read through `pcawg_run_files` and drop its copy.
- **The positional locus check ignores chromosomes.** It is still used for every row with one in-locus site. Only named-site rows are protected, which is how HIF3A::EPAS1 surfaced. Fixing it would change existing calls, so it is left for a separate change.
- **Flags and sequence scoring were re-run only for the affected rows.** Flags ran on the samples containing recovered rows (whole samples, so burden is complete); sequence scoring ran on the recovered and rescored records. The full pilot flag pass and sequence step were not re-run.
- **`frame_convention_dependent` rows get no sequence record or tier.** The frame is not called for them.
