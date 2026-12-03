## Recovered rows per defect

| Measure | msk_impact_50k_2026 | target_starfusion | target_consolidated | depmap_22q2 | tcga_gtex | pcawg_tcga_sv |
|---|---:|---:|---:|---:|---:|---:|
| 1. ambiguous-breakpoint rows before | 2 | 3,728 | 3,970 | 202 | 35,623 | 807 |
| 1. ambiguous-breakpoint rows after | 2 | 0 | 0 | 0 | 2 | 47 |
| 1. rows resolved by named site (validated rows) | 0 | 3,728 | 3,970 | 202 | 35,621 | 760 |
| 1. … named-site rows now not_assessed: shared cluster exon | 0 | 3,678 | 3,920 | 139 | 35,071 | 708 |
| 1. … named-site rows now no_transcript_model | 0 | 6 | 6 | 0 | 3 | 41 |
| 1. … named-site rows now not_split_on_both | 0 | 2 | 2 | 42 | 365 | 9 |
| 1. … named-site rows now clean_reconstitution | 0 | 42 | 42 | 21 | 182 | 1 |
| 1. partner breakpoints whose names contradict positions (validated rows) | 0 | 0 | 0 | 0 | 2 | 47 |
| 1. pre-validation audit: named-site rows with a rejected transcript (not resolved) | 0 | 0 | 0 | 0 | 0 | 36 |
| 1. pre-validation audit: contradicting partner breakpoints on rejected rows | 0 | 0 | 0 | 0 | 0 | 590 |
| 2. out_of_frame rows in frame under alt. convention (before) | 1 | 25 | 52 | 476 | 733 | 0 |
| 2. frame_convention_dependent (after) | 1 | 25 | 52 | 480 | 733 | 0 |
| 2. out_of_frame (after) | 1 | 35 | 52 | 253 | 3,277 | 7 |
| 3. … under the default convention | 2 | 0 | 25 | 986 | 1 | 0 |
| 3. … under the alternative convention | 2 | 0 | 16 | 926 | 5 | 0 |
| 3. rows snapped ≤3 nt onto a splice site (either convention) | 2 | 0 | 25 | 1,009 | 5 | 0 |
| 4. mid_exon_dna rows before | 17 | 2,821 | 7,710 | 33,294 | 86,540 | 2 |
| 4. mid_exon_dna → splice_mediated | 0 | 2,766 | 5,509 | 29,515 | 83,852 | 0 |
| 4. … of which class changed (all by fix 2) | 0 | 16 | 17 | 30 | 419 | 0 |
| 5. input rows with an alias-resolved partner | 22 | 689 | 791 | 332 | 461 | 34 |
| 5. retained rows with an alias-resolved partner | 0 | 0 | 0 | 79 | 36 | 5 |
| 5. events whose retired symbol resolves under neither name | 1 | 35 | 35 | 695 | 19,501 | 2 |

## Class counts (all retained rows: every class but no_shared_family), before → after

Retained rows include not_assessed rows (no_transcript_model: missing, ambiguous or rejected transcript models), so this is not the shared-family set; the validated shared-family rows are counted on the last line.

| Measure | msk_impact_50k_2026 | target_starfusion | target_consolidated | depmap_22q2 | tcga_gtex | pcawg_tcga_sv |
|---|---:|---:|---:|---:|---:|---:|
| ambiguous_junction_register | 0 → 0 | 65 → 65 | 95 → 95 | 1,802 → 1,821 | 9,449 → 9,467 | 0 → 0 |
| clean_reconstitution | 0 → 0 | 602 → 644 | 819 → 861 | 9,567 → 9,597 | 24,728 → 24,914 | 0 → 1 |
| frame_convention_dependent | 0 → 1 | 0 → 25 | 0 → 52 | 0 → 480 | 0 → 733 | 0 → 0 |
| gap_or_deletion | 0 → 0 | 21 → 21 | 116 → 116 | 243 → 274 | 809 → 809 | 4 → 5 |
| no_transcript_model | 17 → 17 | 6,004 → 5,960 | 6,543 → 6,499 | 6,715 → 6,652 | 47,751 → 47,205 | 8,311 → 8,269 |
| not_split_on_both | 66 → 68 | 2,008 → 2,010 | 6,436 → 6,460 | 20,904 → 21,785 | 46,911 → 47,290 | 145 → 154 |
| out_of_frame | 2 → 1 | 60 → 35 | 103 → 52 | 585 → 253 | 4,010 → 3,277 | 7 → 7 |
| premature_stop_at_junction | 0 → 0 | 0 → 0 | 0 → 0 | 0 → 0 | 4 → 4 | 0 → 0 |
| splice_site_unresolved | 3 → 1 | 0 → 0 | 26 → 3 | 1,177 → 208 | 20 → 19 | 4 → 4 |
| tandem_duplication_or_insertion | 2 → 2 | 94 → 94 | 211 → 211 | 317 → 319 | 1,286 → 1,286 | 1 → 1 |
| rows | 90 → 90 | 8,854 → 8,854 | 14,349 → 14,349 | 41,310 → 41,389 | 134,968 → 135,004 | 8,472 → 8,441 |
| validated shared-family rows (Pfam family, transcript not rejected) | 90 → 90 | 8,854 → 8,854 | 14,349 → 14,349 | 41,310 → 41,389 | 134,968 → 135,004 | 1,158 → 1,158 |

## Every class transition

| Cohort | Transition | Rows |
|---|---|---:|
| msk_impact_50k_2026 | splice_site_unresolved -> not_split_on_both | 2 |
| msk_impact_50k_2026 | out_of_frame -> frame_convention_dependent | 1 |
| target_starfusion | no_transcript_model -> clean_reconstitution | 42 |
| target_starfusion | out_of_frame -> frame_convention_dependent | 25 |
| target_starfusion | no_transcript_model -> not_split_on_both | 2 |
| target_consolidated | out_of_frame -> frame_convention_dependent | 52 |
| target_consolidated | no_transcript_model -> clean_reconstitution | 42 |
| target_consolidated | splice_site_unresolved -> not_split_on_both | 22 |
| target_consolidated | no_transcript_model -> not_split_on_both | 2 |
| target_consolidated | splice_site_unresolved -> out_of_frame | 1 |
| depmap_22q2 | splice_site_unresolved -> not_split_on_both | 787 |
| depmap_22q2 | out_of_frame -> frame_convention_dependent | 476 |
| depmap_22q2 | splice_site_unresolved -> out_of_frame | 144 |
| depmap_22q2 | (absent: no shared family) -> not_split_on_both | 52 |
| depmap_22q2 | no_transcript_model -> not_split_on_both | 42 |
| depmap_22q2 | splice_site_unresolved -> gap_or_deletion | 31 |
| depmap_22q2 | no_transcript_model -> clean_reconstitution | 21 |
| depmap_22q2 | (absent: no shared family) -> ambiguous_junction_register | 19 |
| depmap_22q2 | (absent: no shared family) -> clean_reconstitution | 8 |
| depmap_22q2 | splice_site_unresolved -> frame_convention_dependent | 4 |
| depmap_22q2 | splice_site_unresolved -> tandem_duplication_or_insertion | 2 |
| depmap_22q2 | splice_site_unresolved -> clean_reconstitution | 1 |
| tcga_gtex | out_of_frame -> frame_convention_dependent | 733 |
| tcga_gtex | no_transcript_model -> not_split_on_both | 365 |
| tcga_gtex | no_transcript_model -> clean_reconstitution | 182 |
| tcga_gtex | (absent: no shared family) -> ambiguous_junction_register | 18 |
| tcga_gtex | (absent: no shared family) -> not_split_on_both | 14 |
| tcga_gtex | (absent: no shared family) -> clean_reconstitution | 4 |
| tcga_gtex | splice_site_unresolved -> no_transcript_model | 1 |
| pcawg_tcga_sv | no_transcript_model -> (absent after) | 34 |
| pcawg_tcga_sv | no_transcript_model -> not_split_on_both | 9 |
| pcawg_tcga_sv | (absent: no shared family) -> no_transcript_model | 3 |
| pcawg_tcga_sv | no_transcript_model -> clean_reconstitution | 1 |
| pcawg_tcga_sv | no_transcript_model -> gap_or_deletion | 1 |

## Artefact flags on recovered translated rows (pilot strict test)

| Cohort | Rows assessed | Strict | Strict and clean | Strict fusions |
|---|---:|---:|---:|---|
| depmap_22q2 | 562 | 0 | 0 | — |
| target_consolidated | 93 | 0 | 0 | — |
| target_starfusion | 66 | 0 | 0 | — |
| tcga_gtex | 933 | 2 | 0 | COX4I1::COX4I2, SERPINA10::SERPINA12 |

## Sequence tiers (records), before → after

| Tier | Before | After |
|---|---:|---:|
| likely_intact | 2,178 | 2,227 |
| uncertain | 584 | 589 |
| likely_broken | 147 | 147 |
| not_assessed | 125 | 91 |

Rescored baseline records: {'not_assessed -> likely_intact': 37, 'uncertain -> uncertain': 7, 'not_assessed -> not_assessed': 15, 'likely_broken -> likely_broken': 2, 'likely_intact -> likely_intact': 4}. New records from recovered rows: {'uncertain': 5, 'likely_intact': 12, 'not_assessed': 3}. Existing records gaining rows: {'SEPT8::SEPT11': 'likely_intact -> likely_intact', 'UBB::UBA52': 'likely_intact -> likely_intact'}. Rows not rebuilt (counted not_assessed): {'not_assessed: selenoprotein parent (in-frame UGA selenocysteine recoding is not modelled)': 113}.

## Review round 1: PR head 96f9b65 → this run

| Cohort | Measure | 96f9b65 | Now |
|---|---|---:|---:|
| target_starfusion | class clean_reconstitution | 605 | 644 |
| target_starfusion | class no_transcript_model | 5,999 | 5,960 |
| target_consolidated | class clean_reconstitution | 822 | 861 |
| target_consolidated | class no_transcript_model | 6,538 | 6,499 |
| depmap_22q2 | rows snapped (either convention) | 986 | 1,009 |
| depmap_22q2 | mid_exon_dna → splice_mediated | 29,463 | 29,515 |
| tcga_gtex | rows snapped (either convention) | 1 | 5 |
| tcga_gtex | mid_exon_dna → splice_mediated | 82,248 | 83,852 |
| pcawg_tcga_sv | class clean_reconstitution | 0 | 1 |
| pcawg_tcga_sv | class gap_or_deletion | 4 | 5 |
| pcawg_tcga_sv | class no_transcript_model | 8,277 | 8,269 |
| pcawg_tcga_sv | class not_split_on_both | 148 | 154 |
| target_consolidated | recovered rows: rows | 54 | 93 |
| target_starfusion | recovered rows: rows | 27 | 66 |
| all | sequence records not_assessed | 89 | 91 |
