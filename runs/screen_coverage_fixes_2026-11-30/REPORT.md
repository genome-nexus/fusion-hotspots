# Screen coverage fixes: before / after

**Headline unchanged.** No cohort gains a convincing clean domain-completing
fusion.

- **RNA tables.** Every row the fixes newly put in a translated class, or in one under the alternative coordinate convention, was run through the pilot's artefact flags and strict test, judged on the spans and junction sequence of the convention being judged. **0 of 1,654 such rows are strict and clean** in any of the four open RNA tables.
- **MSK-IMPACT** has no clean row before or after.
- **PCAWG** has 1 clean row after review round 2, CHURC1::CHURC1-FNTB, which is not a two-gene candidate (below). All 18 of its non-trivial rows (16 before; ISY1::ISY1-RAB43 and CHURC1::CHURC1-FNTB are new) stay `not_assessed`.

Every newly clean row is a known artefact pattern, not a candidate:

- **HIF3A::EPAS1 (202 rows) and EPAS1::HIF3A (1).** HIF3A::EPAS1 is a single chr19→chr2 junction. 161 of its 202 rows come from normal samples (normal-recurrence flagged), it is a 97% parental match over the 100-nt junction window (paralog-sequence flagged), and most rows have 2 split reads.
- **NME1-NME2::NME1 (84 rows: 3 junctions, the same TARGET samples reported by both TARGET tables).** These are read-through, carry 1–4 split reads, and are paralog-flagged (2 rows `not_assessed`).
- **Septin pairs (12 clean rows), recovered through the alias fix.** All paralog-flagged.
- **PCAWG CHURC1::CHURC1-FNTB (1 row, DO43210).** Both breakpoints lie in the intron that CHURC1 and the CHURC1-FNTB read-through share (a 4.7 kb tandem duplication), so the Churchill domain is CHURC1's own on both sides. It is paralog-, repeat- and genomic-similarity-flagged; final DNA tier `not_assessed`.

BEFORE comes from three places:

- **Open RNA tables:** the committed pilot outputs (`runs/domain_screen_pilot_2026-11-10`). Their normalized inputs are SHA-256-identical to the pilot's.
- **MSK-IMPACT:** re-run at `origin/main` on the re-downloaded archive. It reproduces the pilot's 90 rows and class counts exactly.
- **PCAWG:** re-run at `origin/main`. It matches #161 except for one Genome Nexus annotation row (482 → 481).

AFTER is this branch: all screens ran at `6c5e0d0`, after review round 1; PCAWG and the four open RNA tables were re-run at `e396d51` after review round 2 and at `a72522f` after review round 3 (see **Review round 2** and **Review round 3** below). Full tables, including a section comparing this run with the reviewed PR head `96f9b65`, are in `report_tables.md`. Per-row changes are in `changed_rows/`; commands, input hashes and caches are in `run_manifest.json`.

## Review round 2

Two false-clean / silent-suppression paths found by the round-2 review are fixed in `e396d51`:

1. **Isoform guard too aggressive.** A product was suppressed as one partner's isoform when a kept coding piece merely overlapped the other gene's coding exons (as little as one base). It is now suppressed only when every kept coding base lies inside the other gene's coding exons, in both directions and under both conventions. Test: `test_r2_one_base_overlap_is_not_a_shared_exon_in_either_direction` (1 shared base, 74 kept bases outside).
2. **Rejected transcript kept an alternative-convention call.** A transcript rejected on gene ID or strand cleared only the default class. `void_junction_call` now sets both classes to `no_transcript_model` with the rejection reason and blanks every other result column of both conventions, on the open-table alias path and the PCAWG annotation check. Tests: `test_r2_rejected_alias_clears_the_alternative_convention_call_too` and, on the committed output, `test_r2_committed_pcawg_rejected_transcripts_have_no_clean_call_under_either_convention`.

**Re-runs.** PCAWG (screen, flags, sequence, report) and all four open RNA tables were re-run at `e396d51`. MSK-IMPACT was not: it has no named-site rows (the only rows the guard examines) and no transcript rejections (`alias_strand_mismatch_rows` = 0).

| Cohort | Rows changed vs round 1 | Recovered by fix 1 | Clean removed by fix 2 |
|---|---:|---|---|
| MSK-IMPACT | not re-run (cannot be affected) | — | — |
| TARGET SF | 0 (byte-identical output) | none | none |
| TARGET cons. | 0 (byte-identical output) | none | none |
| DepMap | 0 (byte-identical output) | none | none |
| TCGA+GTEx | 0 (byte-identical output) | none | none |
| PCAWG | 1 class change; 10 rows' alternative call voided | CHURC1::CHURC1-FNTB / PF06573 → **clean_reconstitution** (both conventions) | C2orf48::RRM2 / PF00268, C10orf113::NEBL / PF00880 (alternative clean → `no_transcript_model`) |

- **RNA tables.** Every isoform suppression there has every kept coding base inside the other gene's coding exons, so none is recovered; the downstream flag and sequence passes are therefore unchanged.
- **PCAWG fix 2.** All 7,283 rows with an `annotation_problem` (481 identity/strand mismatches, 6,802 missing canonical mappings) now have alternative class `no_transcript_model`; before, only rows that had an alternative call carried one. Besides the two clean rows, 8 rows lose an alternative `not_split_on_both` (CEA::CEACAM5 ×4, F11R::PVRL4, SEPT4::C17orf47, C10orf113::NEBL / PF14604, CCDC7::C10orf68). Voided rows also get `junction_mechanism = no_credible_product`, which moves PCAWG's mechanism-relabel count (755 → 719, plus 9 `splice_mediated → no_credible_product`). `pre_annotation_class` still records what the screen said before the check (`clean_reconstitution` for the two rows), for traceability only.
- **PCAWG fix 1.** CHURC1::CHURC1-FNTB was suppressed because CHURC1 exon 1 overlaps CHURC1-FNTB exon 1, but 78 of its 120 kept CHURC1 coding bases lie outside CHURC1-FNTB's exon. It is not a candidate: both breaks are in the intron the two genes share, the Churchill domain comes from CHURC1 on both sides, and it is paralog-, repeat- and genomic-similarity-flagged. Sequence tier `uncertain`; PLM `not_bottom_decile`; final DNA tier `not_assessed`.
- **Downstream.** The PLM run (`runs/domain_stability_plm_2026-11-13`) reads the PCAWG records by hash, so its PCAWG rows were re-scored; the 3,040 earlier rows are identical.

**Headline still holds:** no convincing clean domain-completing fusion in any cohort.

## Review round 4

Code fixes in `20d9d75`; every regression test fails on `ef9bc23` and passes now.

| Finding | Fix | Regression test |
|---|---|---|
| 1. PCAWG aggregates counted rejected Pfam labels as shared-family results | One predicate, `known_family()` (a Pfam label not from a rejected transcript), for every PCAWG aggregate: the screen summary's family rows and gene-pair events, the ambiguous-breakpoint counts, donor burden and the kinase table. Rejected labels are reported separately. The open-table screen summary likewise excludes rejected rows. | `test_r4_rejected_pfam_labels_are_not_shared_family_aggregates`; on the committed output, `test_r4_committed_pcawg_summary_excludes_rejected_pfam_labels` |
| 2. An alias rejected on gene ID kept its read support | Gene-ID, strand and malformed-strand rejections take one path (`_alias_problem`): the call is voided, read support blanked and the row kept as `not_assessed` with the rejection reason, even when unshared rows are omitted. | `test_r4_gene_id_rejected_alias_is_not_assessed_with_no_read_support` |
| 3. A malformed reported strand skipped the alias check | A strand that is not ASCII `+` or `-` (U+2212, `bogus`, `+/-`) marks the row `not_assessed` and is counted. It is not a hard failure, because one bad cell should not abort a multi-hour screen, and the row is never passed. A blank strand is still allowed: the gene ID has been checked. | `test_r4_malformed_reported_strand_is_not_assessed_never_clean` (control: `test_r4_ascii_strands_and_blank_still_behave`) |
| Optional: a passthrough column could overwrite a voided value | `screen_cohort()` raises if a passthrough column collides with a screen column. Neither production caller collides. | `test_r4_passthrough_cannot_overwrite_a_screen_column` |
| PLM narrative cited a stale manifest commit | The PLM REPORT cites the manifest's `code_commit` (`f207107b…`). | `test_plm_report_cites_the_manifest_code_commit` |

**PCAWG aggregates, before → after** (`runs/pcawg_tcga_sv_screen_2026-11-13`):

| Measure | Before | After |
|---|---:|---:|
| Annotated shared-family rows | 1,247 | 1,158 |
| Gene-pair events with a shared family | 694 | 660 |
| Rows with a rejected transcript's Pfam label (now reported separately) | counted in the above | 89 |
| Shared-family rows lost to ambiguous breakpoints | 63 (16 SVs) | 47 (16 SVs); 16 rejected reported separately |
| Shared kinase-family rows | 29 | 29 (none rejected) |

**Re-runs.** PCAWG only, all stages. Every row-level PCAWG output (screen, flags, breakend audit, records, metrics) is content-identical, so only `summary.json` and `REPORT.md` change, and the PLM run's input hashes still match. No candidate row, tier or class moved.

**Why the RNA tables and MSK were not re-screened** (`runs/.coverage_fixes_work/replay_aliases.py`, log `logs/r4_replay_aliases.log`):
- **Finding 2** only changes rows whose alias was rejected on gene ID. Replaying every committed run's unresolved retired symbols offline from its own cache reproduces each run's unresolved set exactly (MSK 1, TARGET SF 10, TARGET cons. 10, DepMap 5, TCGA+GTEx 15), with no network call. **All are "no transcript under either symbol"; 0 are gene-ID rejections.**
- **Finding 3:** every strand value in the four normalized RNA inputs is ASCII `+`, `-` or blank (blank in 5, 5, 0 and 4 rows, both strands blank in each; 10, 10, 0 and 8 cells).
- **Summary exclusion** only affects rejected rows. Committed strand rejections are 0, and gene-ID rejections are 0 as above.
- **Passthrough:** `OPEN_PASSTHROUGH_COLUMNS` and the PCAWG `EXTRA` columns share no name with the screen columns.

**Headline still holds:** no convincing clean domain-completing fusion in any cohort. No named case moved: FLI1::ERG, STAT5B::STAT5A, the glypicans, LPO::MPO, PIM3::ULK1, MAP3K3::STRADA, ISY1::ISY1-RAB43, CHURC1::CHURC1-FNTB.

## Review round 3

Three code fixes in `a72522f`, each with a regression test that fails on `9000e5f`:

1. **Isoform coverage double-counted overlapping segments.** `_inside()` summed per-segment overlap, so overlapping or duplicate coding segments could make a kept interval look covered (kept 100–159 vs segments 102–131 / 117–146: sum 60, union 45). Coverage is now the union of the segments. Test: `test_r3_isoform_coverage_is_the_union_of_segments_not_their_sum` (both strands; Codex's case, duplicate segments, a duplicate hiding a one-base gap; adjacent segments still cover, a one-base gap still fails).
2. **A rejected alias row still exported read support.** The open-table screen added read-support columns after voiding the call. A rejected row now exports no `tumor_split_reads`, `tumor_paired_end_reads`, variant counts or `breakpoint_precision`, and `void_junction_call` blanks any read support already on a row (the PCAWG path). Tests: `test_r3_rejected_alias_row_exports_no_read_support`, `test_r3_void_blanks_read_support_already_on_a_row`.
3. **PCAWG counted rejected Pfam labels as donor burden.** `donor_burdens()` counted a rejected row's `pfam_family` as a known shared-family SV, and a donor whose only labels were rejected could read "family lookups complete". A rejected row now only marks the donor's lookup incomplete. Test: `test_r3_rejected_pfam_rows_are_not_donor_burden`.

**Re-runs at `a72522f`.** PCAWG (screen, flags, sequence, report) and the four open RNA tables. MSK-IMPACT was not re-run: it has no named-site rows (fix 1), no alias rejections (fix 2, `alias_strand_mismatch_rows` = 0), and donor burden is PCAWG-only (fix 3).

| Cohort | Class changes | Rows losing read support | Burden changes |
|---|---|---|---|
| MSK-IMPACT | not re-run | — | — |
| TARGET SF, TARGET cons., DepMap, TCGA+GTEx | none; outputs and summaries byte-identical to round 2 | none (no alias rejections) | n/a |
| PCAWG | none; `domain_screen.tsv.gz` content-identical | none (no PCAWG row carries read support) | 18 donors' counts drop; 4 burden flags flip |

- **Fix 1 recovered no record** in any cohort, so nothing new reaches `clean_reconstitution`.
- **PCAWG burden (fix 3).** 89 rejected rows with Pfam labels (26 donors) no longer count. 18 donors' `sample_shared_family_calls` drop. Four donors' `sample_burden_flag` goes `flagged → not_assessed`:
  - **DO49954 (CESC):** 2 → 0. It had read "family lookups complete", but its labels were all rejected CEA::CEACAM5 / CEACAM5::CEA rows.
  - **DO5661 (BRCA):** 3 → 1 (rejected GTF2I / GTF2IRD1 rows).
  - **DO41943 (UCEC):** 2 → 1 (rejected NRG1 / NRG1-IT2 rows).
  - **DO14750 (HNSC):** 2 → 1 (rejected C10orf113::NEBL rows).

  On candidate rows, `sample_burden_flag` flagged goes 78 → 71 and `genomic_similarity_flag` flagged goes 138 → 133. TBX2::TBX4, LY75::PLA2R1 ×2 and LY75-CD302::PLA2R1 ×2 lose a burden-driven genomic-similarity flag and become `not_assessed`. ZNF99::ZNF728 ×2 lose their burden flag. Final DNA tiers are unchanged: all 18 non-trivial rows are `not_assessed`.
- **Downstream.** The PCAWG records and metrics change only in the flags-file hash recorded in provenance and in the order of two records' UniProt feature lists, so the PLM run's outputs are unchanged; only its input hashes were refreshed.
- **Count corrections.** `breakpoint_repeat_flag` is 116 flagged / 56 pass (REPORT said 115). Named-site clean rows total 288 across all cohorts: 287 in the four RNA tables plus PCAWG's CHURC1::CHURC1-FNTB.

**Headline still holds:** no convincing clean domain-completing fusion in any cohort. No named case moved: FLI1::ERG, STAT5B::STAT5A, the glypicans, LPO::MPO, PIM3::ULK1, MAP3K3::STRADA, ISY1::ISY1-RAB43 and CHURC1::CHURC1-FNTB have the same class and alternative class as in round 2.

## What each fix recovered

| Fix | MSK | TARGET SF | TARGET cons. | DepMap | TCGA+GTEx | PCAWG |
|---|---:|---:|---:|---:|---:|---:|
| 1. ambiguous-breakpoint rows, before → after | 2 → 2 | 3,728 → 0 | 3,970 → 0 | 202 → 0 | 35,623 → 2 | 807 → 47 |
| 1. … resolved by gene name, now a real call | 0 | 44 | 44 | 63 | 547 | 11 |
| 1. … resolved, but the product is one partner's own isoform (counted not_assessed) | 0 | 3,678 | 3,920 | 139 | 35,071 | 708 |
| 2. out_of_frame but in frame under the other convention → `frame_convention_dependent` | 1 | 25 | 52 | 476 (+4 via fix 3) | 733 | 0 |
| 3. rows snapped ≤3 nt onto a splice site: default / alternative / either | 2 / 2 / 2 | 0 / 0 / 0 | 25 / 16 / 25 | 986 / 926 / 1,009 | 1 / 5 / 5 | 0 |
| 4. RNA `mid_exon_dna` → `splice_mediated` (label only) | — | 2,766 | 5,509 | 29,515 | 83,852 | — |
| 5. input rows whose partner resolves via its current symbol (gene ID checked) | 22 | 689 | 791 | 332 | 461 | 34 |
| 5. events whose retired symbol is not accepted under either name (counted) | 1 | 35 | 35 | 695 | 19,501 | 2 |
| 7. PCAWG `breakpoint_repeat_flag` not_assessed | | | | | | 161 → 0 (116 flagged, 56 pass) |

**1. Gene clusters.**
- **Scale.** 44,332 rows were "ambiguous genomic breakpoints" before (the investigation estimated ~48,408; I could not reproduce that definition). 44,317 are now assigned from the partner the row names, provided the named position lies in that gene's own locus and the other position in the other partner's.
- **One partner's own isoform.** A product is a single gene's isoform only if both of these hold:
  - the partners are on the same chromosome (from the row's sites) and the same strand;
  - either every kept 3' coding base lies in a coding exon of the 5' transcript, or every kept 5' coding base lies in one of the 3' transcript's. Overlap is not enough (review round 2): a kept piece with any coding base outside the other gene's coding exons makes a two-gene product.

  Only the coding sequence that survives the junction is compared. The check runs on both coordinate conventions. An overlap with an unknown chromosome is `not_assessed`, never passed. 43,516 named-site products are such isoforms (protocadherin and UGT1A shared constant exons; read-throughs such as CHURC1-FNTB::CHURC1).
- **Real calls:** 288 clean (including PCAWG CHURC1::CHURC1-FNTB), 420 `not_split_on_both`, 1 gap, plus 92 other `no_transcript_model` reasons. The clean rows are the artefact-prone HIF3A::EPAS1, EPAS1::HIF3A and NME1-NME2::NME1 rows above. HIF3A::EPAS1 had been "ambiguous" only because the positional check ignores chromosomes: HIF3A's chr19 coordinate falls inside EPAS1's chr2 locus.
- **PCAWG ISY1::ISY1-RAB43.** The new PCAWG row joins ISY1 exons 1–10 to ISY1-RAB43's last two exons, skipping ISY1 exon 11 and reading into RAB43. The path leaves both genes' exons, so it is a two-segment product, not an isoform. It is not a candidate: the Isy1 domain comes from ISY1 on both sides, it is a gap call, and its final tier is `not_assessed`.
- **Not assigned (counted):** 2 rows without gene names, and partner breakpoints whose names contradict their positions.

**2. Frame.**
- **What changed.** All 1,287 `out_of_frame` rows that are in frame under the 3'-base-dropped convention become `frame_convention_dependent`; 4 more DepMap rows reach this class through the fix-3 snap. Both frame statuses are reported, plus the alternative convention's class, domain spans, identity, junction window, 3' coordinate and snap. No other class is relabelled.
- **Alternative-convention classes** (RNA): 749 clean, 379 tandem/insertion, 147 gap, 9 ambiguous register, plus 4 premature stop and 2 not split. MSK's one row (HCK::LYN) is a gap.
- **Flags.** The 1,284 RNA rows with a translated alternative class were flagged and audited on that convention's own spans and junction sequence.
  - Re-auditing on the alternative spans instead of the default ones changes no minor-side verdict and no strict status. None of the 749 alternative-clean rows was strict before or is now.
  - Two rows are strict but not clean: COX4I1::COX4I2 (a 47-residue insertion) and SERPINA10::SERPINA12 (a 90-residue insertion). Each is one TCGA tumor sample with 3 or 1 split reads, so neither is a candidate.

**3. Near-splice-site rows.** RNA junctions and `IMPRECISE` DNA breakpoints 1–3 nt from the splice site they rely on are moved onto it (`SPLICE_SNAP_MAX_NT = 3`). Precise DNA breaks are never moved.
- **Recording.** The move is recorded per convention, in `*_splice_snap_nt` and `alternative_convention_*_splice_snap_nt`. Under the dropped-base convention the distance is measured from the convention-adjusted coordinate, which is also reported (`alternative_convention_three_prime_position`). `splice_site_snap` names the convention, e.g. `alternative: 3' 3 nt`.
- **Counts.** 1,041 rows snapped under either convention; 27 of them only under the alternative convention.
- **Effect.** `splice_site_unresolved` falls from 1,177 → 208 in DepMap and 26 → 3 in TARGET consolidated.

**4. RNA junction labels.** Open-table rows carry `junction_evidence = rna_splice_junction`. A last-base/first-base exon join on annotated splice sites is labelled `splice_mediated`.
- **Count.** 121,642 rows were relabelled. Equal-sized duplicate-key groups are now paired; 898 rows in groups that cannot be paired are counted separately (`mechanism_unpaired_rows`).
- **No class change.** The relabel by itself changes no class: the 482 relabelled rows that changed class are all `out_of_frame → frame_convention_dependent` (fix 2).

**5. Retired symbols.**
- **The map.** An explicit HGNC previous-symbol map (`src/cfh/mapping/data/hgnc_previous_symbols.tsv.gz`, HGNC 2026-12-01, hashed, with each current gene's Ensembl gene ID). It is consulted only after Genome Nexus 404s the symbol as given, and it covers MARCH*, SEPT*, MTL5 and others; EGFR::SEPT14 in MSK now resolves.
- **Identity checks.** A transcript found under the current symbol is accepted only when its Genome Nexus `geneId` equals HGNC's (and annotated isoforms are filtered the same way). Where the row reports the partner's strand, it must match. Otherwise the alias is `not_assessed`, listed and counted. Every alias accepted at the reviewed PR head also passes the gene-ID check (the per-cohort alias counts are unchanged), and no row failed the strand check.
- **Downstream.** UniProt lookups use the current symbol, which moves 37 existing sequence records from `not_assessed` to `likely_intact`.

**6. Selenoproteins (113 rows): not modelled.** They are an explicit, counted reason: `not_assessed: selenoprotein parent (in-frame UGA selenocysteine recoding is not modelled)`.

**7. PCAWG repeats.** The flags stage reads the pilot's hg19 `genomicSuperDups` and `rmsk`, SHA-256-checked; a missing or different file stops the stage. `breakpoint_repeat_flag` is flagged on 116 rows and passes on 56 (161 `not_assessed` before; 172 rows reach assessment now, one of them CHURC1::CHURC1-FNTB from round 2). The final DNA tiers stay `not_assessed`, because PCAWG consensus calls carry no split-read counts.

**8. Fail-safes.**
- **Missing inputs.** The handoff export reads PCAWG inputs only through `pcawg_run_files`, which raises on a missing file, and the PCAWG screen script raises on any missing input.
- **Duplicate copies.** `pcawg_scorer_copies` finds committed duplicates by content: a byte- or decompressed-identical copy, or any records/metrics file holding `pcawg_tcga_sv` records. A test fails while any exists.

## Classes and tiers

| Class (shared-family rows) | MSK | TARGET SF | TARGET cons. | DepMap | TCGA+GTEx | PCAWG |
|---|---|---|---|---|---|---|
| clean_reconstitution | 0 → 0 | 602 → 644 | 819 → 861 | 9,567 → 9,597 | 24,728 → 24,914 | 0 → 1 |
| ambiguous_junction_register | 0 → 0 | 65 → 65 | 95 → 95 | 1,802 → 1,821 | 9,449 → 9,467 | 0 → 0 |
| gap_or_deletion | 0 → 0 | 21 → 21 | 116 → 116 | 243 → 274 | 809 → 809 | 4 → 5 |
| tandem_duplication_or_insertion | 2 → 2 | 94 → 94 | 211 → 211 | 317 → 319 | 1,286 → 1,286 | 1 → 1 |
| out_of_frame | 2 → 1 | 60 → 35 | 103 → 52 | 585 → 253 | 4,010 → 3,277 | 7 → 7 |
| frame_convention_dependent | 0 → 1 | 0 → 25 | 0 → 52 | 0 → 480 | 0 → 733 | 0 → 0 |
| splice_site_unresolved | 3 → 1 | 0 → 0 | 26 → 3 | 1,177 → 208 | 20 → 19 | 4 → 4 |
| not_split_on_both | 66 → 68 | 2,008 → 2,010 | 6,436 → 6,460 | 20,904 → 21,785 | 46,911 → 47,290 | 145 → 154 |
| no_transcript_model | 17 → 17 | 6,004 → 5,960 | 6,543 → 6,499 | 6,715 → 6,652 | 47,751 → 47,205 | 8,311 → 8,269 |

No row left a translated class in any cohort.

| Sequence tier (records) | Before | After |
|---|---:|---:|
| likely_intact | 2,178 | 2,227 |
| uncertain | 584 | 589 |
| likely_broken | 147 | 147 |
| not_assessed | 125 | 91 |

- **Baseline records.** Re-building all 56,216 rows of the pilot's `combined_candidates` with this branch (RECORDS_VERSION 4) gives the same 3,034 record IDs. 113 rows are the explicit selenoprotein reason.
- **Tier moves.** 37 records move `not_assessed → likely_intact` (fix 5).
- **New records.** 20 come from recovered rows: 12 likely_intact, 5 uncertain, and 3 not_assessed (the NME1-NME2 read-through has no reviewed UniProt entry). None of their rows passes the strict flag test. Sequence tiers are plausibility only; the flags decide "convincing".
- **PCAWG.** Final tiers are 18 `not_assessed`. Sequence tiers: 4 likely_broken, 3 uncertain, 11 not_assessed.

## Named cases

FLI1::ERG, STAT5B::STAT5A, GPC4::GPC3, GPC3::GPC4, LPO::MPO, PIM3::ULK1 and MAP3K3::STRADA have the same class counts in every cohort. Only their RNA mechanism label changed, to `splice_mediated`. Every named case's class and alternative class are identical to the reviewed PR head.

Three named rows changed against the pre-fix baseline, all through fix 2; none is clean under either convention:

- **GPC6::GPC5:** one DepMap row and one TCGA+GTEx row go `out_of_frame → frame_convention_dependent`. Under the alternative convention each is a 413-residue deletion.
- **HCK::LYN:** one MSK row, the same move. Under the alternative convention it is a 4-residue deletion.

MAP3K3::STRADA now has an assessed repeat flag (pass); its final tier is still `not_assessed`. Review round 2 changed none of the named cases, nor ISY1::ISY1-RAB43, in any cohort.

## Not done

- **The duplicate PCAWG copy is not on `main`.** It lives in open PR #160 (`runs/domain_stability_plm_2026-11-13/inputs/`), and is now stale because this PR re-runs PCAWG. The test fails on the #160 tree; #160 must read through `pcawg_run_files` and drop its copy.
- **The positional locus check ignores chromosomes.** It is still used for rows with one in-locus site; only named-site rows are protected. Fixing it would change existing calls, so it is left for a separate change.
- **Flags and sequence scoring were re-run only for the affected rows.** Flags ran on the samples containing recovered rows (whole samples, so burden is complete); sequence scoring ran on recovered and rescored records. The full pilot flag pass and sequence step were not re-run.
- **`frame_convention_dependent` rows get no sequence record or tier.** The frame is not called for them.
