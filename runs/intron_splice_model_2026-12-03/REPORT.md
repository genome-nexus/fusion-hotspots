# Intron retention, breakpoint location, splice evidence and fusion QC (2026-12-03)

Evidence columns for the two GRCh37 DNA cohorts (PCAWG TCGA SV and MSK-IMPACT 50k). **No reconstitution class, tier or flag changes**: every new column is written to new files in this directory, every pre-existing screen column is copied unchanged (checked by `scripts/intron_splice_model.py`, see *Identity* below), and no committed output of an earlier run is touched. Every number below is computed by `scripts/intron_splice_model_report.py` from files committed here.

## 1. Location of every gene end

Each end of every screened event is placed on the transcript the screen used (`cfh.mapping.breakpoint_context`): region, exon or intron number, distance to the nearest donor and acceptor. Before this PR the screen located an end only for partners sharing a Pfam family. An end that cannot be located says why (`no_transcript_model` or `not_assessed`), never a guessed region. `intergenic` means outside the chosen transcript's exon span (the gene was assigned to the end by GENCODE locus or by the caller), not necessarily outside every gene.

Per-end validation: in PCAWG the screen rejects a whole row when either gene fails its identity/strand check or has no canonical transcript. Here the same check runs on each end alone (it agrees with the screen's row verdict on every event: both_accept 13116, both_reject 6983); an end whose own transcript fails is not located, and an end that passes is located even when its partner failed. Where several screen rows share one event key (same sample, genes and breakpoints) but disagree on transcript identity (same symbol, different Ensembl gene ID), the event counts as rejected and both ends are void (93 PCAWG events, 0 MSK). Products and splice evidence stay void for any event with a rejected or missing transcript. Where the screen left a breakpoint blank (no breakpoint inside the canonical locus), the source's own coordinate for that gene's site is used and recorded in `*_location_breakpoint_source`.

| Region (all ends) | PCAWG TCGA SV ends | MSK-IMPACT 50k ends |
|---|---|---|
| coding_exon | 1031 (2.6%) | 1835 (17.6%) |
| five_prime_utr | 184 (0.5%) | 24 (0.2%) |
| three_prime_utr | 861 (2.1%) | 1 (0.0%) |
| intron | 23586 (58.7%) | 8201 (78.9%) |
| intergenic | 4335 (10.8%) | 263 (2.5%) |
| no_transcript_model | 9259 (23.0%) | 74 (0.7%) |
| not_assessed | 942 (2.3%) | 2 (0.0%) |
| **total ends** | 40198 | 10400 |

| Cohort | events | ends the screen located | ends located now | from screen breakpoint | from source site (blank screen breakpoint) | located ends whose partner failed |
|---|---|---|---|---|---|---|
| PCAWG TCGA SV | 20099 | 1136 | 29997 (74.6%) | 28011 | 1986 | 5601 |
| MSK-IMPACT 50k | 5200 | 96 | 10324 (99.3%) | 10247 | 77 | 0 |

Why ends are not located (audit lines, not part of any distribution):

| Reason | PCAWG TCGA SV | MSK-IMPACT 50k |
|---|---|---|
| canonical_transcript_not_protein_coding | 1842 | 55 |
| no_breakpoint_coordinate | 379 | 2 |
| no_canonical_transcript | 7417 | 0 |
| no_transcript_model_other | 0 | 19 |
| screen_rows_disagree_on_identity | 186 | 0 |
| transcript_rejected_identity_or_strand | 377 | 0 |

Located ends by side:

| Ends | coding_exon | five_prime_utr | three_prime_utr | intron | intergenic | located |
|---|---|---|---|---|---|---|
| PCAWG TCGA SV five prime | 539 | 84 | 421 | 11669 | 2172 | 14885 |
| PCAWG TCGA SV three prime | 492 | 100 | 440 | 11917 | 2163 | 15112 |
| MSK-IMPACT 50k five prime | 924 | 6 | 0 | 4120 | 106 | 5156 |
| MSK-IMPACT 50k three prime | 911 | 18 | 1 | 4081 | 157 | 5168 |

Intronic ends: intron context and distance to the nearer splice boundary:

| Cohort | intronic ends | share of located | coding intron | 5' UTR intron | 3' UTR intron | nearest 1-6 nt | nearest 7-20 nt | nearest 21-100 nt | nearest 101-500 nt | nearest >500 nt | >100 nt from both |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PCAWG TCGA SV | 23586 | 23586 of 29997 (78.6%) | 20657 | 2791 | 138 | 78 | 154 | 835 | 2920 | 19599 | 22519 |
| MSK-IMPACT 50k | 8201 | 8201 of 10324 (79.4%) | 8069 | 130 | 2 | 115 | 239 | 1040 | 1677 | 5130 | 6807 |

- PCAWG TCGA SV: 1138 screen location values were copied from the screen; 2 belong to rejected events (F11R::PVRL4 2), whose derived ends are void, so the validated denominator is 1136. Where the screen had located an end of an accepted event, the intron/exon call agrees on 1136 of 1136 ends.
- MSK-IMPACT 50k: 96 screen location values were copied from the screen, all on accepted events. Where the screen had located an end of an accepted event, the intron/exon call agrees on 95 of 96 ends; the 1 difference(s) are ends the screen moved onto an exon edge with its 1-3 nt near-splice-site snap (an IMPRECISE breakpoint); this table reports the coordinate as called.

## 2. Retained-intron product beside the spliced product

**Scope.** Products and splice evidence are built for every accepted event whose accepted transcripts share a Pfam family (the product scope: 652 PCAWG TCGA SV, 53 MSK-IMPACT 50k events after rejection filtering). That gate is not the screen's own product prediction: the screen predicts a spliced product for only 480 PCAWG TCGA SV, 38 MSK-IMPACT 50k of them; the others (e.g. GABPA::ERG, LNPEP::ERAP2) still get a retained product and splice evidence.

For each event in scope, the retained-intron product is built from the same DNA without splicing out the junction intron (`cfh.mapping.intron_retention`): 5' coding sequence through the last exon before the break, the 5' intron to the break, the 3' intron from the break to the next coding base, then the 3' coding sequence. Intron sequence is streamed from Ensembl REST (GRCh37 host) in 600 nt windows until the first in-frame stop; each fetched piece is anchored by checking the reference bases next to it against the transcript's own CDS. The spliced product is never replaced: every family row keeps the screen's columns and gains `spliced_product_basis`, which labels a splice-mediated product **'predicted, assumes canonical splicing'**.

| Cohort | events in scope | assessed | not applicable | not assessed | stop in 5' CDS | stop in 5' intron | stop in 3' intron | reaches 3' CDS | modelled sequence keeps a whole domain (before NMD) | only truncated domains (before NMD) | keeps any 3' domain (before NMD) | NMD-predicted (likely_not_translated) | **domain survives NMD** | NMD not assessed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PCAWG TCGA SV | 652 | 496 | 72 | 84 | 2 | 463 | 31 | 0 | 324 | 120 | 0 | 472 | 17 | 3 |
| MSK-IMPACT 50k | 53 | 37 | 11 | 5 | 1 | 27 | 9 | 0 | 23 | 2 | 0 | 33 | 1 | 0 |

The three 'before NMD' columns describe the modelled sequence only and are **not** evidence that a domain survives: an NMD-predicted product (`likely_not_translated`, see *Follow-up additions, A*) is not expected to be translated. Only the 'domain survives NMD' column (`retained_domain_survival_evidence = yes`) counts as surviving-domain evidence.

- PCAWG TCGA SV: not applicable — a break is outside the coding region or in a UTR: 62, neither break is intronic: 10; not assessed — ENST00000502978 exon structure gives a 1033 nt CDS but its sequence is 1035 nt: 2, ENST00000605528 CDS length 859 is not a whole codon: 2, a partner has no located transcript: 3, missing or invalid chromosome or breakpoint: 77. Window fetch failures recorded: 0.
  Family rows by `spliced_product_basis`: 'direct DNA join of two coding exons (no splicing assumed)' 2, 'no spliced product: a break is inside the splice site it relies on' 4, 'not_assessed: the screen had no transcript model, so it made no prediction' 260, 'predicted, assumes canonical splicing' 873.
- MSK-IMPACT 50k: not applicable — a break is outside the coding region or in a UTR: 3, neither break is intronic: 8; not assessed — a partner has no located transcript: 1, missing or invalid chromosome or breakpoint: 4. Window fetch failures recorded: 0.
  Family rows by `spliced_product_basis`: 'direct DNA join of two coding exons (no splicing assumed)' 17, 'no spliced product: a break is inside the splice site it relies on' 1, 'not_assessed: the screen had no transcript model, so it made no prediction' 17, 'predicted, assumes canonical splicing' 55.

The alternative coordinate convention (3' reported base dropped) is reported in `alternative_convention_retained_*`; first-stop region agrees with the default convention on 496 of 496 PCAWG TCGA SV events, 37 of 37 MSK-IMPACT 50k events.

Events outside the product scope (no accepted shared Pfam family) are not modelled; their retained-product and splice-evidence columns are `not_assessed` with the reason 'outside scope'. They are located (section 1) and QC-flagged (section 5).

## 3. Domain-internal intron census

Every Pfam family appearing in any screen (PCAWG, MSK-IMPACT and the four RNA tables): 1062 families. Each domain is projected onto CDS bases (residues s..e cover c.3(s-1)+1..c.3e) on the gene's canonical transcript; a coding-exon boundary strictly inside the domain means splicing can cut it. Genes are those of the screens on each build (GRCh37: DNA cohorts, 9933 genes; GRCh38: RNA cohorts, 3699 genes), plus FEV requested explicitly. A domain is `not_assessed` when the coding exons do not add up to 3 x protein length + 3 (989 of 32890 domain records). Full table: `domain_intron_census.tsv`; per domain: `domain_intron_census_domains.tsv.gz`.

Families are classified only from fully assessed gene sets: a family with any unassessed gene is reported as **partially assessed** and never as 'every gene has one' or 'no gene has one'.

| Build | families | every gene has a domain-internal intron (all genes assessed) | mixed (all genes assessed) | no gene has one (all genes assessed; only mid-exon DNA breaks can split it) | partially assessed (some gene not assessed; no all-or-none call) | no gene assessed |
|---|---|---|---|---|---|---|
| GRCh37 | 859 | 583 | 217 | 46 | 13 | 0 |
| GRCh38 | 1034 | 723 | 123 | 83 | 105 | 0 |

Example of a partially assessed family: GRCh37 PF07654 (0 with, 9 without, 1 not assessed: TRDC); GRCh38 PF07654 (0 with, 13 without, 0 not assessed: ).

- ETS (PF00178), GRCh37: with a domain-internal intron 13 (EHF,ELF1,ELF2,ELF3,ELK3,ERF,ETS1,ETS2,ETV1,ETV4,ETV5,ETV6,GABPA); without 5 (ERG,FEV,FLI1,SPI1,SPIB).
- ETS (PF00178), GRCh38: with a domain-internal intron 4 (EHF,ELF5,ETS1,ETS2); without 3 (ERG,FEV,FLI1).
- ERG: GRCh37: without; GRCh38: without
- FLI1: GRCh37: without; GRCh38: without
- FEV: GRCh37: without; GRCh38: without

The ETS result is read from the data, not assumed: ERG, FLI1 and FEV have no coding-exon boundary inside their ETS domain, so an RNA junction at an annotated splice site cannot split it; only a DNA break inside that exon can.

## 4. Splice-site evidence (MaxEntScan)

Implementation: a port of maxentpy (https://github.com/kepbod/maxentpy, commit b5e69aa, **MIT licence**, verified in its LICENSE file and copied to `src/cfh/mapping/data/maxentscan/LICENSE.maxentpy`), maximum-entropy model only. Its score tables are maxentpy's, derived from the Burge lab MaxEntScan distribution, whose own README says 'Copyright 2004, Gene Yeo, Chris Burge' and asks for citation (Yeo & Burge, J Comput Biol 2004); that upstream notice is not an OSI licence. Parity with the original Perl `score5.pl`/`score3.pl`: 4003 of 4003 sites identical to two decimals (2000 seeded random donors and acceptors plus the upstream examples). Tables use ~0.7 MB. SpliceAI is not used.

**MaxEntScan on a chimeric junction is unvalidated: there is no published precedent for scoring a splice site whose bases come from two genes joined by a rearrangement.** These columns are evidence only; the 6/20 nt `splice_site_unresolved` rule and every class are unchanged.

Scope: the same product scope as section 2 (accepted events with an accepted shared Pfam family), not only events with a screen product. Columns: the 5' partner's nearest canonical donor (9-mer) and the 3' partner's nearest canonical acceptor (23-mer), wild-type vs as-joined (`absent` when the break leaves that site out of the junction); a cryptic scan of every GT donor and AG acceptor wholly inside the joined sequence 100 nt either side of the junction (extended to the end of a broken 3' coding exon), excluding annotated boundaries, counting sites with MaxEnt >= 3.0 (a reporting cut-off, not a validated threshold); and a cryptic-acceptor rescue check (in frame with the 3' CDS, no stop before it, inserted intron <= 2,000 nt). `no_rescuing_acceptor` is reported only when every candidate acceptor was assessed; a candidate that was not (an insert over 2,000 nt, a failed fetch, ambiguous bases, a 3' break in a UTR or outside the transcript) makes the call `not_assessed`. A window with any base outside ACGT gives no site score, no site count and no rescue call.

| Cohort | events in scope | assessed | donor altered by the join | acceptor altered by the join | events with a cryptic donor >= 3 | with a cryptic acceptor >= 3 | with an in-frame rescuing cryptic acceptor | no rescuing acceptor (every candidate assessed) | rescue not assessed |
|---|---|---|---|---|---|---|---|---|---|
| PCAWG TCGA SV | 652 | 568 | 0 of 510 (0 weaker) | 3 of 541 (3 weaker) | 181 | 532 | 6 | 86 | 560 |
| MSK-IMPACT 50k | 53 | 48 | 1 of 30 (1 weaker) | 1 of 27 (1 weaker) | 31 | 40 | 8 | 23 | 22 |

## 5. QC flags (flags only; no tier changes)

`orientation_flag`: from the breakend directions (PCAWG BEDPE strands; MSK `Connection_Type` read with the Delly convention, `3to5` = site 1 keeps its lower side, site 2 its higher side) and GENCODE v19 gene strands, a join is `sense_sense`, `five_to_five`, `three_to_three`, or `sense_join_opposite_to_named_order` (a sense join whose 5' gene is the screen's 3' partner; MSK sites are paired with genes by position, see *Follow-up additions, D*). Strands must be exactly ASCII `+`/`-`. `readthrough_flag`: an annotated read-through gene (every GENCODE v19 transcript tagged `readthrough_transcript`), or same chromosome and strand, 5' gene upstream, no protein-coding gene on that strand in between, gene bodies <= 200,000 nt apart. `partner_sv_flag`: another SV in the same tumour sample (PCAWG: one aliquot per donor) touching both genes — `reciprocal` (opposite 5'/3' order), `same_order`, or `other` (not a sense join). An event with a rejected transcript, screen rows that disagree on identity, or a missing transcript (an end the screen could not place on a transcript model) has every flag `not_assessed` in the exported rows, with the cause in `qc_exclusion_reason`, and the counts below exclude it (audit line below each table).

**PCAWG TCGA SV**

| Flag | pass | flagged | not_assessed | detail |
|---|---|---|---|---|
| orientation | 10954 | 0 | 620 | sense_sense 10954 |
| read-through | 10662 | 912 | 0 |  |
| partner SV | 9775 | 1799 | 0 | other 582, reciprocal 993, same_order 224 |

Audit: 7063 rejected events and 1462 further events with a missing transcript are not counted.

**MSK-IMPACT 50k**

| Flag | pass | flagged | not_assessed | detail |
|---|---|---|---|---|
| orientation | 4937 | 3 | 187 | five_to_five 2, sense_sense 4937, three_to_three 1 |
| read-through | 4835 | 176 | 116 |  |
| partner SV | 5101 | 6 | 20 | reciprocal 6 |

Audit: 0 rejected events and 73 further events with a missing transcript are not counted.

Check of the MSK `Connection_Type` reading on recurrent fusions: EML4::ALK 217 of 217 sense-sense; KIAA1549::BRAF 43 of 43 sense-sense; CCDC6::RET 48 of 48 sense-sense; EWSR1::FLI1 110 of 110 sense-sense; TMPRSS2::ERG 736 of 737 sense-sense. In PCAWG the screened pairs were built as sense pairs, so this re-derivation is a consistency check.

## Follow-up additions: NMD, breakpoint uncertainty, sequence layer, MSK orientation

Added after the first review round. As above, no pre-existing class, tier or flag changes: the new values are new columns (`spliced_nmd_*`, `retained_nmd_*`, `*_breakpoint_resolution*`, `spliced_breakpoint_status`, `retained_breakpoint_status`) and new files (`*.sequence_layer*.tsv.gz`, `*.sequence_layer.summary.json`, `msk_orientation_audit.*`). The one changed QC column, this PR's own `orientation_class`/`orientation_flag` for MSK, is described in D. The summaries before these additions are committed in `runs/intron_splice_model_2026-12-03/before_additions_d07f95f` (from commit d07f95f).

### A. Nonsense-mediated decay

Rule: NMD is predicted when the stop codon more than 50 nt upstream of the last exon-exon junction (50-55 nt rule: Nagy & Maquat 1998, Trends Biochem Sci 23:198; Lewis, Green & Brenner 2003, PNAS 100:189). Distance = bases from the last base of the stop codon to the last base before the last exon-exon junction, along the predicted mRNA from c.1; the junctions are placed from each transcript's exon structure (`cfh.mapping.nmd`). For the retained product the 5' exon, the kept intron and the 3' exon form one exon. A product with no junction after the stop is `no`. A product whose stop or last junction cannot be placed is `not_assessed` (reasons below). NMD-predicted products stay in the output (`*_nmd_predicted=yes`, `*_nmd_label=likely_not_translated`) and are never counted as surviving-domain evidence. The spliced product is re-predicted with the screen's own parameters and used only when it reproduces the screen's transcripts, mechanism and junction coordinates.

| Cohort | product | products | assessed | NMD yes (50 nt) | no (50 nt) | NMD yes (55 nt) | no (55 nt) | not_assessed |
|---|---|---|---|---|---|---|---|---|
| PCAWG TCGA SV | spliced | 480 | 467 | 75 | 392 | 74 | 393 | 13 |
| PCAWG TCGA SV | retained | 496 | 493 | 472 | 21 | 472 | 21 | 3 |
| MSK-IMPACT 50k | spliced | 38 | 34 | 9 | 25 | 9 | 25 | 4 |
| MSK-IMPACT 50k | retained | 37 | 37 | 33 | 4 | 33 | 4 | 0 |

Why products are `not_assessed` for NMD:

| Cohort | product | reason | products |
|---|---|---|---|
| PCAWG TCGA SV | spliced | ENST00000253925: the CDS start is not inside an exon | 1 |
| PCAWG TCGA SV | spliced | ENST00000376561: the CDS start is not inside an exon | 1 |
| PCAWG TCGA SV | spliced | ENST00000394945: the CDS start is not inside an exon | 1 |
| PCAWG TCGA SV | spliced | no stop codon within the fused coding sequence; the 3' UTR sequence it would read into is not modelled | 3 |
| PCAWG TCGA SV | spliced | the spliced 3' side does not start at an exon boundary | 7 |
| PCAWG TCGA SV | retained | ENST00000253925: the CDS start is not inside an exon | 1 |
| PCAWG TCGA SV | retained | ENST00000376561: the CDS start is not inside an exon | 1 |
| PCAWG TCGA SV | retained | ENST00000394945: the CDS start is not inside an exon | 1 |
| MSK-IMPACT 50k | spliced | no stop codon within the fused coding sequence; the 3' UTR sequence it would read into is not modelled | 2 |
| MSK-IMPACT 50k | spliced | the spliced 3' side does not start at an exon boundary | 2 |

Retained products in which a parent domain survives, before and after excluding NMD-predicted (and NMD-not-assessed) products, and also requiring a determined retained-product breakpoint (B):

| Cohort | count | modelled sequence, before NMD (not survival evidence) | excluding NMD-predicted | and a determined breakpoint |
|---|---|---|---|---|
| PCAWG TCGA SV | any domain survives | 444 | 17 | 0 |
| PCAWG TCGA SV | whole domain survives | 324 | 12 | 0 |
| MSK-IMPACT 50k | any domain survives | 25 | 1 | 1 |
| MSK-IMPACT 50k | whole domain survives | 23 | 1 | 1 |

### B. Breakpoint uncertainty

Each end is `determined_precise_call` (the source reports a precise call), `interval_within_single_intron` (a source interval wholly inside one intron, clear of the 6 nt donor / 20 nt acceptor windows), `interval_crosses_exon_or_splice_site`, `no_interval_available` (never assumed precise) or `not_assessed` (no located transcript). The spliced product is determined when every end is precise or within a single intron; the retained product only when every end is precise (its sequence depends on the exact base).

Sources. **MSK**: `data_sv` has the columns `Sample_Id`, `SV_Status`, `Site1_Hugo_Symbol`, `Site2_Hugo_Symbol`, `Site1_Chromosome`, `Site2_Chromosome`, `Site1_Position`, `Site2_Position`, `Site1_Description`, `Site2_Description`, `NCBI_Build`, `Class`, `Annotation`, `Breakpoint_Type`, `Comments`, `Confidence_Class`, `Connection_Type`, `Event_Info`, `SV_Length`, `Mapq`, `Normal_Variant_Count`, `Paired_End_Read_Support`, `Split_Read_Support`, `Tumor_Variant_Count`; none gives a breakpoint range or confidence interval. `Breakpoint_Type` values over all raw rows: (blank) 2, 35332045-N_bc40 1, 35333463-N_bc28 1, 35399162-N_bc20 1, IMPPRECISE 1392, IMPRECISE 162, PRECISE 14228 (the screen reads `IMPPRECISE` as `IMPRECISE`; the other values are unrecognised and give `no_interval_available`). **PCAWG**: the open consensus release (`https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.tcga.public.tgz`, sha256 `3be5502baa2726142137ac83c234623ca215fb356b8645c63933ee516e5c94f6`) holds bedpe.gz 822, md5 822 members and **no VCF**; every BEDPE has the header `chrom1 start1 end1 chrom2 start2 end2 sv_id pe_support strand1 strand2 svclass svmethod`, and 129273 of 129273 rows have single-base breakends. There is no CIPOS/CIEND or equivalent and no precision field, so every located PCAWG end is `no_interval_available` and no PCAWG product is determined.

| Cohort | end resolution: reason | ends |
|---|---|---|
| PCAWG TCGA SV | no_interval_available: the PCAWG open consensus SV release gives single-base BEDPE breakends with no confidence interval (no CIPOS/CIEND or equivalent) and no precision field | 24396 |
| PCAWG TCGA SV | not_assessed: the end has no located transcript | 1676 |
| MSK-IMPACT 50k | determined_precise_call: the caller reports a precise breakpoint | 9342 |
| MSK-IMPACT 50k | no_interval_available: imprecise call; the source gives no breakpoint range | 964 |
| MSK-IMPACT 50k | no_interval_available: the source gives no precision | 16 |
| MSK-IMPACT 50k | no_interval_available: unrecognised precision value '35333463-N_BC28' | 2 |
| MSK-IMPACT 50k | not_assessed: the end has no located transcript | 76 |

| Cohort | spliced product | retained product | events with a rejected transcript (not counted) |
|---|---|---|---|
| PCAWG TCGA SV | not_assessed 480 | not_assessed 496 | 7063 |
| MSK-IMPACT 50k | determined 26, not_assessed 12 | determined 30, not_assessed 7 | 0 |

Named MSK cases (every event of these fusions, with or without a screen product). The product columns give the breakpoint status of a product that exists; an event with no product says so:

| Fusion | sample | in product scope (shared family) | 5' end | 3' end | spliced product | retained product | spliced NMD | retained NMD |
|---|---|---|---|---|---|---|---|---|
| FLI1::ERG | P-0053737-T01-IM6 | yes | no_interval_available | no_interval_available | not_assessed | no retained product (not_applicable) | no | not_assessed |
| HCK::LYN | P-0053737-T01-IM6 | yes | no_interval_available | no_interval_available | not_assessed | no retained product (not_applicable) | yes | not_assessed |
| STAT5B::STAT5A | P-0029972-T01-IM6 | yes | no_interval_available | no_interval_available | not_assessed | no retained product (not_applicable) | no | not_assessed |
| CDKN2B::CDKN2A | P-0031864-T01-IM6 | yes | determined_precise_call | determined_precise_call | no spliced product | no retained product (not_assessed) | not_assessed | not_assessed |
| CDKN2B::CDKN2A | P-0035576-T01-IM6 | yes | no_interval_available | no_interval_available | not_assessed | no retained product (not_applicable) | no | not_assessed |
| CDKN2B::CDKN2A | P-0038263-T01-IM6 | yes | determined_precise_call | determined_precise_call | determined | determined | not_assessed | yes |
| CDKN2B::CDKN2A | P-0045019-T02-IM6 | no | no_interval_available | no_interval_available | no spliced product | no retained product (not_assessed) | not_assessed | not_assessed |
| CDKN2B::CDKN2A | P-0010183-T02-IM6 | no | no_interval_available | no_interval_available | no spliced product | no retained product (not_assessed) | not_assessed | not_assessed |
| CDKN2B::CDKN2A | P-0060581-T01-IM7 | yes | determined_precise_call | determined_precise_call | determined | determined | not_assessed | no |

### C. Sequence-layer scoring of retained-intron proteins

The PR #155 sequence layer (`cfh.domain_function`: Pfam/HMMER bit score against the family's gathering threshold and the parents, UniProt key-residue retention, SCHEMA-like contacts on AlphaFold models, the HEURISTIC tier) is run unchanged on a record built for each retained-intron protein (`cfh.cohort.retained_sequence`): the 5' parent's copy of the family, cut at the stop, with no 3' partner residue. A family with no copy starting within the kept 5' residues is `domain_absent`; a missing protein, a selenoprotein or a 5' prefix that does not match the parent's translation is `not_assessed`. The spliced product is scored by the same code from the screen's chimeric record. Databases: Pfam 39.0 (2026-10-01), InterPro 111.0, UniProt 2026_04, AlphaFold DB v6.

| Cohort | event x family pairs | rejected rows (not counted) | retained record | spliced record | genes without a UniProt entry |
|---|---|---|---|---|---|
| PCAWG TCGA SV | 1134 | 108 | domain_absent 190, not_assessed 227, record 717 | no_chimeric_domain 160, not_assessed 967, record 7 | AKAP2, ANKHD1-EIF4EBP3, ARPC4-TTLL3, C15orf38-AP3S2, C8orf44-SGK3, CCDC169-SOHLH2, CHURC1-FNTB, CORO7-PAM16, FPGT-TNNI3K, GCOM1, ISY1-RAB43, LY75-CD302, PRR5-ARHGAP8, STON1-GTF2A1L, TMEM110-MUSTN1, TMEM189-UBE2V1 |
| MSK-IMPACT 50k | 90 | 0 | domain_absent 37, not_assessed 30, record 23 | no_chimeric_domain 69, not_assessed 19, record 2 | none |

Retained-product tier, NMD-predicted and not separately:

| Cohort | retained NMD predicted | tier | records |
|---|---|---|---|
| PCAWG TCGA SV | no | likely_broken 1, likely_intact 2, uncertain 16 | 19 |
| PCAWG TCGA SV | yes | likely_broken 64, likely_intact 1, not_assessed 7, uncertain 626 | 698 |
| MSK-IMPACT 50k | no | uncertain 2 | 2 |
| MSK-IMPACT 50k | yes | likely_broken 5, uncertain 16 | 21 |

Rules that fired on retained records, and how many tiers rest on U7 alone:

| Cohort | rules fired | uncertain on U7 alone |
|---|---|---|
| PCAWG TCGA SV | B1_below_GA 28, B2_low_coverage 55, B3_point_feature_lost 14, I1_all_pass 3, N1_missing 7, U1_parent_below_GA 11, U2_bit_drop 71, U3_partial_coverage 79, U7_junction_outside_hit 603, U8_domain_split 2 | 547 |
| MSK-IMPACT 50k | B1_below_GA 2, B2_low_coverage 4, B3_point_feature_lost 2, U2_bit_drop 2, U3_partial_coverage 2, U7_junction_outside_hit 17 | 16 |

`U7_junction_outside_hit` fires by construction when the retained domain ends before the junction (the domain is whole and simply does not reach it), so an `uncertain` resting on U7 alone is not evidence of damage.

Spliced tier against retained tier for the same event and family:

| Cohort | spliced tier | retained tier | pairs |
|---|---|---|---|
| PCAWG TCGA SV | likely_broken | likely_broken | 4 |
| PCAWG TCGA SV | no_chimeric_domain | domain_absent | 74 |
| PCAWG TCGA SV | no_chimeric_domain | likely_broken | 24 |
| PCAWG TCGA SV | no_chimeric_domain | likely_intact | 2 |
| PCAWG TCGA SV | no_chimeric_domain | not_assessed | 3 |
| PCAWG TCGA SV | no_chimeric_domain | uncertain | 57 |
| PCAWG TCGA SV | not_assessed | domain_absent | 116 |
| PCAWG TCGA SV | not_assessed | likely_broken | 36 |
| PCAWG TCGA SV | not_assessed | likely_intact | 1 |
| PCAWG TCGA SV | not_assessed | not_assessed | 231 |
| PCAWG TCGA SV | not_assessed | uncertain | 583 |
| PCAWG TCGA SV | uncertain | likely_broken | 1 |
| PCAWG TCGA SV | uncertain | uncertain | 2 |
| MSK-IMPACT 50k | no_chimeric_domain | domain_absent | 34 |
| MSK-IMPACT 50k | no_chimeric_domain | likely_broken | 5 |
| MSK-IMPACT 50k | no_chimeric_domain | not_assessed | 14 |
| MSK-IMPACT 50k | no_chimeric_domain | uncertain | 16 |
| MSK-IMPACT 50k | not_assessed | domain_absent | 3 |
| MSK-IMPACT 50k | not_assessed | not_assessed | 14 |
| MSK-IMPACT 50k | not_assessed | uncertain | 2 |
| MSK-IMPACT 50k | uncertain | not_assessed | 2 |

Events where both products are scored and the tiers disagree (1):

| Cohort | fusion | sample | family | spliced tier (rules) | retained tier (rules) | retained NMD |
|---|---|---|---|---|---|---|
| PCAWG TCGA SV | CHURC1::CHURC1-FNTB | b38d0777-4901-48b8-9cdc-33b7f13a424f | PF06573 | uncertain (U3_partial_coverage) | likely_broken (B1_below_GA;B2_low_coverage) | yes |

Check: the spliced records recomputed here match the committed PCAWG sequence-layer run: 7 of 7 record IDs and 7 of 7 tiers identical.

### D. The MSK "reversed partners" count

Before this addition the MSK QC flagged 927 events as `sense_sense_reversed_partners`: a join that is sense on both genes but whose upstream (5') gene is the screen's 3' partner. That was an artifact of how the classifier paired genes with sites, not a disagreement in the data. In `data_sv` `Site1_Hugo_Symbol`/`Site2_Hugo_Symbol` are often listed in the order the fusion is named, while `Site1/2_Position`, `Site*_Description` and `Connection_Type` stay in the caller's order. Over all raw rows: description_names_no_symbol_or_one_side_only 1326, same_gene_or_blank_symbol 8213, symbols_in_site_order 4809, symbols_swapped_relative_to_sites 1439. The old classifier paired each symbol with the same-numbered site; only `3to5`/`5to3` joins are sensitive to this, because their two sites keep different sides. All 927 flagged events have their symbols swapped relative to their site coordinates (SV class and connection: DELETION 3to5 508, DUPLICATION 5to3 274, TRANSLOCATION 3to5 85, TRANSLOCATION 5to3 60). The earlier audit's 10 records (cited in the brief) were rows whose free text contradicts the structured gene order, a different question, so the two counts do not conflict.

Fix: each site is now placed on a gene by position, using the screen's own per-gene breakpoint (assigned by transcript locus) and otherwise the GENCODE gene body. The screen's 5'/3' assignment is not changed. With the fix (outputs at `7395365`) all 927 events are `sense_sense`. Review round 3 later voided the QC of events with a missing transcript, which covers 4 of them; their exported class is now blank and their flag `not_assessed` (whole-cohort export now: flag flagged 3, not_assessed 260, pass 4937). It was a convention difference, so the class is renamed `sense_join_opposite_to_named_order`; no MSK event has it now. Transitions, before → after: None -> None 159, five_to_five -> None 1, five_to_five -> five_to_five 2, sense_sense -> None 57, sense_sense -> sense_sense 4052, sense_sense_reversed_partners -> sense_sense 927, three_to_three -> None 1, three_to_three -> three_to_three 1. The events that become `not_assessed` are those whose sites cannot be placed on the two genes by position.

| Rank | gene | flagged events |
|---|---|---|
| 1 | TMPRSS2 | 331 |
| 2 | ERG | 325 |
| 3 | FGFR3 | 83 |
| 4 | TACC3 | 82 |
| 5 | ROS1 | 32 |
| 6 | CD74 | 25 |
| 7 | FGFR2 | 24 |
| 8 | CREBBP | 15 |
| 9 | EWSR1 | 11 |
| 10 | DNAJB1 | 11 |
| 11 | PRKACA | 11 |
| 12 | SLX4 | 11 |
| 13 | CDK12 | 10 |
| 14 | BRD4 | 10 |
| 15 | EGFR | 9 |

FGFR2: 24 events, in the top 15. ETV6: 8 events, not in the top 15. Top fusions: TMPRSS2::ERG 324, FGFR3::TACC3 81, CD74::ROS1 24, DNAJB1::PRKACA 11, CREBBP::SLX4 9, XPO1::USP34 5, CREBBP::TRAP1 5, EZR::ROS1 4, CDKN2B::CDKN2A 4, STRN::ALK 4, RAB11FIP4::NF1 4, NCOA4::RET 3, SPEN::DDI2 3, ERBB2::CDK12 3, ST7::MET 3.

| MSK orientation | before | after |
|---|---|---|
| pass | 4109 | 4979 |
| flagged | 932 | 3 |
| not_assessed | 159 | 218 |

### E. Every summary number that changed

All numeric leaves of `runs/intron_splice_model_2026-12-03/before_additions_d07f95f/<cohort>.summary.json` (before these additions (d07f95f)) compared with the current summaries: every leaf whose value differs, or that no longer exists (`—`):

| Cohort | summary path | before | after |
|---|---|---|---|
| PCAWG TCGA SV | `products.cryptic_acceptor_rescue.no_rescuing_acceptor` | 492 | 86 |
| PCAWG TCGA SV | `products.cryptic_acceptor_rescue.not_assessed` | 154 | 560 |
| PCAWG TCGA SV | `products.family_rows_spliced_basis.no product predicted by the screen` | 278 | — |
| PCAWG TCGA SV | `products.family_rows_spliced_basis.predicted, assumes canonical splicing` | 874 | 873 |
| PCAWG TCGA SV | `products.retained_any_domain_survives.False` | 52 | — |
| PCAWG TCGA SV | `products.retained_any_domain_survives.True` | 444 | — |
| PCAWG TCGA SV | `qc.orientation_class.None` | 690 | 620 |
| PCAWG TCGA SV | `qc.orientation_class.sense_sense` | 12346 | 10954 |
| PCAWG TCGA SV | `qc.orientation_flag.not_assessed` | 690 | 620 |
| PCAWG TCGA SV | `qc.orientation_flag.pass` | 12346 | 10954 |
| PCAWG TCGA SV | `qc.partner_sv_flag.flagged` | 2022 | 1799 |
| PCAWG TCGA SV | `qc.partner_sv_flag.pass` | 11014 | 9775 |
| PCAWG TCGA SV | `qc.partner_sv_kind.other` | 638 | 582 |
| PCAWG TCGA SV | `qc.partner_sv_kind.reciprocal` | 1126 | 993 |
| PCAWG TCGA SV | `qc.partner_sv_kind.same_order` | 258 | 224 |
| PCAWG TCGA SV | `qc.readthrough_flag.flagged` | 1027 | 912 |
| PCAWG TCGA SV | `qc.readthrough_flag.pass` | 12009 | 10662 |
| MSK-IMPACT 50k | `products.cryptic_acceptor_rescue.no_rescuing_acceptor` | 35 | 23 |
| MSK-IMPACT 50k | `products.cryptic_acceptor_rescue.not_assessed` | 10 | 22 |
| MSK-IMPACT 50k | `products.family_rows_spliced_basis.no product predicted by the screen` | 17 | — |
| MSK-IMPACT 50k | `products.retained_any_domain_survives.False` | 12 | — |
| MSK-IMPACT 50k | `products.retained_any_domain_survives.True` | 25 | — |
| MSK-IMPACT 50k | `qc.orientation_class.None` | 159 | 187 |
| MSK-IMPACT 50k | `qc.orientation_class.five_to_five` | 3 | 2 |
| MSK-IMPACT 50k | `qc.orientation_class.sense_sense` | 4109 | 4937 |
| MSK-IMPACT 50k | `qc.orientation_class.sense_sense_reversed_partners` | 927 | — |
| MSK-IMPACT 50k | `qc.orientation_class.three_to_three` | 2 | 1 |
| MSK-IMPACT 50k | `qc.orientation_flag.flagged` | 932 | 3 |
| MSK-IMPACT 50k | `qc.orientation_flag.not_assessed` | 159 | 187 |
| MSK-IMPACT 50k | `qc.orientation_flag.pass` | 4109 | 4937 |
| MSK-IMPACT 50k | `qc.partner_sv_flag.not_assessed` | 26 | 20 |
| MSK-IMPACT 50k | `qc.partner_sv_flag.pass` | 5168 | 5101 |
| MSK-IMPACT 50k | `qc.readthrough_flag.flagged` | 181 | 176 |
| MSK-IMPACT 50k | `qc.readthrough_flag.not_assessed` | 142 | 116 |
| MSK-IMPACT 50k | `qc.readthrough_flag.pass` | 4877 | 4835 |

New leaves (no before value): PCAWG TCGA SV 55; MSK-IMPACT 50k 54. Outside the NMD, breakpoint-resolution, domain-survival and source-scan blocks: `locations.screen_location_values_copied_all_events`, `locations.screen_location_values_on_rejected_events.F11R::PVRL4`, `products.family_rows_spliced_basis.not_assessed: the screen had no transcript model, so it made no prediction`, `products.retained_any_domain_in_model_before_nmd.False`, `products.retained_any_domain_in_model_before_nmd.True`, `products.retained_domain_survival_evidence.no_domain_kept`, `products.retained_domain_survival_evidence.no_likely_not_translated`, `products.retained_domain_survival_evidence.not_assessed`, `products.retained_domain_survival_evidence.yes`, `qc.missing_transcript_events_not_counted`.

All numeric leaves of `runs/intron_splice_model_2026-12-03/before_review_round2_f0c2308/<cohort>.summary.json` (at the review-round-2 base (f0c2308)) compared with the current summaries: every leaf whose value differs, or that no longer exists (`—`):

| Cohort | summary path | before | after |
|---|---|---|---|
| PCAWG TCGA SV | `domain_survival.all_retained_products_as_before.any_domain_survives` | 444 | — |
| PCAWG TCGA SV | `domain_survival.all_retained_products_as_before.whole_domain_kept` | 324 | — |
| PCAWG TCGA SV | `products.cryptic_acceptor_rescue.no_rescuing_acceptor` | 492 | 86 |
| PCAWG TCGA SV | `products.cryptic_acceptor_rescue.not_assessed` | 154 | 560 |
| PCAWG TCGA SV | `products.family_rows_spliced_basis.no product predicted by the screen` | 278 | — |
| PCAWG TCGA SV | `products.family_rows_spliced_basis.predicted, assumes canonical splicing` | 874 | 873 |
| PCAWG TCGA SV | `products.retained_any_domain_survives.False` | 52 | — |
| PCAWG TCGA SV | `products.retained_any_domain_survives.True` | 444 | — |
| PCAWG TCGA SV | `qc.orientation_class.None` | 690 | 620 |
| PCAWG TCGA SV | `qc.orientation_class.sense_sense` | 12346 | 10954 |
| PCAWG TCGA SV | `qc.orientation_flag.not_assessed` | 690 | 620 |
| PCAWG TCGA SV | `qc.orientation_flag.pass` | 12346 | 10954 |
| PCAWG TCGA SV | `qc.partner_sv_flag.flagged` | 2022 | 1799 |
| PCAWG TCGA SV | `qc.partner_sv_flag.pass` | 11014 | 9775 |
| PCAWG TCGA SV | `qc.partner_sv_kind.other` | 638 | 582 |
| PCAWG TCGA SV | `qc.partner_sv_kind.reciprocal` | 1126 | 993 |
| PCAWG TCGA SV | `qc.partner_sv_kind.same_order` | 258 | 224 |
| PCAWG TCGA SV | `qc.readthrough_flag.flagged` | 1027 | 912 |
| PCAWG TCGA SV | `qc.readthrough_flag.pass` | 12009 | 10662 |
| MSK-IMPACT 50k | `domain_survival.all_retained_products_as_before.any_domain_survives` | 25 | — |
| MSK-IMPACT 50k | `domain_survival.all_retained_products_as_before.whole_domain_kept` | 23 | — |
| MSK-IMPACT 50k | `products.cryptic_acceptor_rescue.no_rescuing_acceptor` | 35 | 23 |
| MSK-IMPACT 50k | `products.cryptic_acceptor_rescue.not_assessed` | 10 | 22 |
| MSK-IMPACT 50k | `products.family_rows_spliced_basis.no product predicted by the screen` | 17 | — |
| MSK-IMPACT 50k | `products.retained_any_domain_survives.False` | 12 | — |
| MSK-IMPACT 50k | `products.retained_any_domain_survives.True` | 25 | — |
| MSK-IMPACT 50k | `qc.orientation_class.None` | 218 | 187 |
| MSK-IMPACT 50k | `qc.orientation_class.sense_sense` | 4979 | 4937 |
| MSK-IMPACT 50k | `qc.orientation_flag.not_assessed` | 218 | 187 |
| MSK-IMPACT 50k | `qc.orientation_flag.pass` | 4979 | 4937 |
| MSK-IMPACT 50k | `qc.partner_sv_flag.not_assessed` | 26 | 20 |
| MSK-IMPACT 50k | `qc.partner_sv_flag.pass` | 5168 | 5101 |
| MSK-IMPACT 50k | `qc.readthrough_flag.flagged` | 181 | 176 |
| MSK-IMPACT 50k | `qc.readthrough_flag.not_assessed` | 142 | 116 |
| MSK-IMPACT 50k | `qc.readthrough_flag.pass` | 4877 | 4835 |

New leaves (no before value): PCAWG TCGA SV 12; MSK-IMPACT 50k 10. Outside the NMD, breakpoint-resolution, domain-survival and source-scan blocks: `locations.screen_location_values_copied_all_events`, `locations.screen_location_values_on_rejected_events.F11R::PVRL4`, `products.family_rows_spliced_basis.not_assessed: the screen had no transcript model, so it made no prediction`, `products.retained_any_domain_in_model_before_nmd.False`, `products.retained_any_domain_in_model_before_nmd.True`, `products.retained_domain_survival_evidence.no_domain_kept`, `products.retained_domain_survival_evidence.no_likely_not_translated`, `products.retained_domain_survival_evidence.not_assessed`, `products.retained_domain_survival_evidence.yes`, `qc.missing_transcript_events_not_counted`.

All numeric leaves of `runs/intron_splice_model_2026-12-03/<cohort>.summary.json as committed at 7395365` (at the review-round-3 base (7395365)) compared with the current summaries: every leaf whose value differs, or that no longer exists (`—`):

| Cohort | summary path | before | after |
|---|---|---|---|
| PCAWG TCGA SV | `products.cryptic_acceptor_rescue.no_rescuing_acceptor` | 94 | 86 |
| PCAWG TCGA SV | `products.cryptic_acceptor_rescue.not_assessed` | 552 | 560 |
| PCAWG TCGA SV | `products.family_rows_spliced_basis.no product predicted by the screen` | 260 | — |
| PCAWG TCGA SV | `qc.orientation_class.None` | 690 | 620 |
| PCAWG TCGA SV | `qc.orientation_class.sense_sense` | 12346 | 10954 |
| PCAWG TCGA SV | `qc.orientation_flag.not_assessed` | 690 | 620 |
| PCAWG TCGA SV | `qc.orientation_flag.pass` | 12346 | 10954 |
| PCAWG TCGA SV | `qc.partner_sv_flag.flagged` | 2022 | 1799 |
| PCAWG TCGA SV | `qc.partner_sv_flag.pass` | 11014 | 9775 |
| PCAWG TCGA SV | `qc.partner_sv_kind.other` | 638 | 582 |
| PCAWG TCGA SV | `qc.partner_sv_kind.reciprocal` | 1126 | 993 |
| PCAWG TCGA SV | `qc.partner_sv_kind.same_order` | 258 | 224 |
| PCAWG TCGA SV | `qc.readthrough_flag.flagged` | 1027 | 912 |
| PCAWG TCGA SV | `qc.readthrough_flag.pass` | 12009 | 10662 |
| MSK-IMPACT 50k | `products.cryptic_acceptor_rescue.no_rescuing_acceptor` | 26 | 23 |
| MSK-IMPACT 50k | `products.cryptic_acceptor_rescue.not_assessed` | 19 | 22 |
| MSK-IMPACT 50k | `products.family_rows_spliced_basis.no product predicted by the screen` | 17 | — |
| MSK-IMPACT 50k | `qc.orientation_class.None` | 218 | 187 |
| MSK-IMPACT 50k | `qc.orientation_class.sense_sense` | 4979 | 4937 |
| MSK-IMPACT 50k | `qc.orientation_flag.not_assessed` | 218 | 187 |
| MSK-IMPACT 50k | `qc.orientation_flag.pass` | 4979 | 4937 |
| MSK-IMPACT 50k | `qc.partner_sv_flag.not_assessed` | 26 | 20 |
| MSK-IMPACT 50k | `qc.partner_sv_flag.pass` | 5168 | 5101 |
| MSK-IMPACT 50k | `qc.readthrough_flag.flagged` | 181 | 176 |
| MSK-IMPACT 50k | `qc.readthrough_flag.not_assessed` | 142 | 116 |
| MSK-IMPACT 50k | `qc.readthrough_flag.pass` | 4877 | 4835 |

New leaves (no before value): PCAWG TCGA SV 2; MSK-IMPACT 50k 2. Outside the NMD, breakpoint-resolution, domain-survival and source-scan blocks: `products.family_rows_spliced_basis.not_assessed: the screen had no transcript model, so it made no prediction`, `qc.missing_transcript_events_not_counted`.

A `—` for `products.retained_any_domain_survives.*` and `domain_survival.all_retained_products_as_before.*` is a rename, not a removal: the same values are now `products.retained_any_domain_in_model_before_nmd.*` and `domain_survival.modelled_before_nmd_not_survival_evidence.*`, so that no before-NMD count reads as domain survival. Likewise `products.family_rows_spliced_basis.no product predicted by the screen` is renamed `...not_assessed: the screen had no transcript model, so it made no prediction` (review round 3): every row in that bucket had the screen class `no_transcript_model`, so the screen made no prediction there; the count (PCAWG TCGA SV 260, MSK-IMPACT 50k 17 at 7395365) is unchanged.

## Review round 2 corrections (base f0c2308)

Computed by `scripts/intron_splice_model.py --stage review-audit` (`review_round2_changes.summary.json`) from the outputs committed at `f0c2308` and the current ones.

**1. Rejected events.** QC flags exported on rejected events (now all `not_assessed`):

| Cohort | rejected events | flag | before | after |
|---|---|---|---|---|
| PCAWG TCGA SV | 7063 | orientation_flag | 6246 pass, 0 flagged | 0 pass, 0 flagged |
| PCAWG TCGA SV | 7063 | readthrough_flag | 5523 pass, 1540 flagged | 0 pass, 0 flagged |
| PCAWG TCGA SV | 7063 | partner_sv_flag | 5894 pass, 1169 flagged | 0 pass, 0 flagged |
| MSK-IMPACT 50k | 0 | orientation_flag | 0 pass, 0 flagged | 0 pass, 0 flagged |
| MSK-IMPACT 50k | 0 | readthrough_flag | 0 pass, 0 flagged | 0 pass, 0 flagged |
| MSK-IMPACT 50k | 0 | partner_sv_flag | 0 pass, 0 flagged | 0 pass, 0 flagged |

- PCAWG TCGA SV: rejected events that published a screen product before: `a2e67393-50d7-4bcc-9bbd-c695086a936a|SVMERGE93|F11R|PVRL4` (now blank); rejected events that were in product scope before: 8 (now 0); accepted screen rows of rejected (contested) events: 19 rows on 8 events. Their screen columns (support counts included) are kept unchanged for provenance; the new `screen_support_status` says `void: event rejected`, `spliced_product_basis` says `not_assessed`, and they no longer enter the family-row aggregate.
- MSK-IMPACT 50k: rejected events that published a screen product before: none (now blank); rejected events that were in product scope before: 0 (now 0); accepted screen rows of rejected (contested) events: 0 rows on 0 events. Their screen columns (support counts included) are kept unchanged for provenance; the new `screen_support_status` says `void: event rejected`, `spliced_product_basis` says `not_assessed`, and they no longer enter the family-row aggregate.

**2. Census.** Families moved to the partially-assessed category (census data unchanged; only the report's classification):

| Build | from 'every gene has one' | from 'no gene has one' | from 'mixed' | partially assessed or none assessed now |
|---|---|---|---|---|
| GRCh37 | 2 of 585 | 1 of 47 | 10 of 227 | 13 |
| GRCh38 | 61 of 784 | 3 of 86 | 41 of 164 | 105 |

**3. Incomplete sequence.** Negative rescue calls with an unassessed candidate are now `not_assessed`:

| Cohort | change | events | why a candidate was not assessed (events) |
|---|---|---|---|
| PCAWG TCGA SV | no_rescuing_acceptor -> not_assessed | 398 | 3' break in a UTR or outside the transcript (previously skipped silently): 6; inserted intron > 2000 nt: 392 |
| PCAWG TCGA SV | retained product / splice-site status changes | 0 | no retained stop and no donor/acceptor score in the committed data involves a base outside ACGT |
| MSK-IMPACT 50k | no_rescuing_acceptor -> not_assessed | 9 | 3' break in a UTR or outside the transcript (previously skipped silently): 2; inserted intron > 2000 nt: 7 |
| MSK-IMPACT 50k | retained product / splice-site status changes | 0 | no retained stop and no donor/acceptor score in the committed data involves a base outside ACGT |

**4. NMD-aware headline.** Retained products by `retained_domain_survival_evidence`:

| Cohort | modelled sequence keeps any domain (before NMD; was the headline) | NMD-predicted | NMD not assessed | no domain kept | **domain survives NMD** | and a determined breakpoint |
|---|---|---|---|---|---|---|
| PCAWG TCGA SV | 444 | 472 | 3 | 4 | 17 | 0 |
| MSK-IMPACT 50k | 25 | 33 | 0 | 3 | 1 | 1 |

**5. Product breakpoint status needs an assessed product** (per-end resolutions unchanged):

| Cohort | product | status changes |
|---|---|---|
| PCAWG TCGA SV | retained | none |
| PCAWG TCGA SV | spliced | none |
| MSK-IMPACT 50k | retained | determined -> not_assessed: 4615 |
| MSK-IMPACT 50k | spliced | determined -> not_assessed: 4619 |

**Did any candidate, tier, flag or named case move?**

- PCAWG TCGA SV: sequence-layer tiers and metrics unchanged (metrics columns changed: none; sequence-layer columns changed: none, the product breakpoint statuses of item 5). Screen classes, tiers and candidates are untouched (identity check). In this round QC flags changed only on rejected events (item 1). Named cases that moved: CHURC1::CHURC1-FNTB `b38d0777-4901` cryptic_acceptor_rescue no_rescuing_acceptor -> not_assessed; GNA14::GNAQ `0448206f-3ade` cryptic_acceptor_rescue no_rescuing_acceptor -> not_assessed.
- MSK-IMPACT 50k: sequence-layer tiers and metrics unchanged (metrics columns changed: none; sequence-layer columns changed: {'retained_breakpoint_status': 11, 'spliced_breakpoint_status': 16}, the product breakpoint statuses of item 5). Screen classes, tiers and candidates are untouched (identity check). In this round QC flags changed only on rejected events (item 1). Named cases that moved: CDKN2B::CDKN2A `P-0031864-T01` retained_breakpoint_status determined -> not_assessed, spliced_breakpoint_status determined -> not_assessed; GABPA::ERG `P-0023818-T01` spliced_breakpoint_status determined -> not_assessed.

**Column-level changes** (rows whose value differs, per column; no column is removed):

| Cohort | table | compared with | columns | rows changed per column | removed |
|---|---|---|---|---|---|
| PCAWG TCGA SV | events | d07f95f (before additions) | 97 -> 124 | alternative_convention_retained_reason 12384, cryptic_acceptor_rescue 398, cryptic_acceptor_rescue_detail 398, orientation_class 6246, orientation_flag 6246, orientation_reason 7063, partner_sv_flag 7063, partner_sv_kind 1169, partner_sv_reason 7063, product_scope 8, readthrough_flag 7063, readthrough_reason 7063, retained_reason 12384, splice_evidence_reason 12384, spliced_product_basis 7063 | none |
| PCAWG TCGA SV | family_rows | d07f95f (before additions) | 180 -> 207 | cryptic_acceptor_rescue 714, cryptic_acceptor_rescue_detail 714, orientation_class 38, orientation_flag 38, orientation_reason 108, partner_sv_flag 108, partner_sv_kind 14, partner_sv_reason 108, product_scope 38, readthrough_flag 108, readthrough_reason 108, spliced_product_basis 108 | none |
| PCAWG TCGA SV | events | f0c2308 (review base) | 122 -> 124 | alternative_convention_retained_reason 12384, cryptic_acceptor_rescue 398, cryptic_acceptor_rescue_detail 398, orientation_class 6246, orientation_flag 6246, orientation_reason 7063, partner_sv_flag 7063, partner_sv_kind 1169, partner_sv_reason 7063, product_scope 8, readthrough_flag 7063, readthrough_reason 7063, retained_breakpoint_reason 19603, retained_nmd_reason 12384, retained_reason 12384, screen_predicts_product 7063, splice_evidence_reason 12384, spliced_breakpoint_reason 19619, spliced_nmd_reason 12384, spliced_product_basis 7063 | none |
| PCAWG TCGA SV | family_rows | f0c2308 (review base) | 204 -> 207 | cryptic_acceptor_rescue 714, cryptic_acceptor_rescue_detail 714, orientation_class 38, orientation_flag 38, orientation_reason 108, partner_sv_flag 108, partner_sv_kind 14, partner_sv_reason 108, product_scope 38, readthrough_flag 108, readthrough_reason 108, retained_breakpoint_reason 339, spliced_breakpoint_reason 372, spliced_product_basis 108 | none |
| MSK-IMPACT 50k | events | d07f95f (before additions) | 97 -> 124 | alternative_convention_retained_reason 5147, cryptic_acceptor_rescue 9, cryptic_acceptor_rescue_detail 9, orientation_class 986, orientation_flag 986, orientation_reason 1119, retained_reason 5147, splice_evidence_reason 5147 | none |
| MSK-IMPACT 50k | family_rows | d07f95f (before additions) | 146 -> 173 | cryptic_acceptor_rescue 12, cryptic_acceptor_rescue_detail 12, orientation_class 9, orientation_flag 9, orientation_reason 11 | none |
| MSK-IMPACT 50k | events | f0c2308 (review base) | 122 -> 124 | alternative_convention_retained_reason 5147, cryptic_acceptor_rescue 9, cryptic_acceptor_rescue_detail 9, retained_breakpoint_reason 5163, retained_breakpoint_status 4615, retained_nmd_reason 5147, retained_reason 5147, splice_evidence_reason 5147, spliced_breakpoint_reason 5162, spliced_breakpoint_status 4619, spliced_nmd_reason 5147 | none |
| MSK-IMPACT 50k | family_rows | f0c2308 (review base) | 170 -> 173 | cryptic_acceptor_rescue 12, cryptic_acceptor_rescue_detail 12, retained_breakpoint_reason 30, retained_breakpoint_status 11, spliced_breakpoint_reason 18, spliced_breakpoint_status 16 | none |

Against d07f95f the MSK changes are `orientation_class` and `orientation_flag` (the 927-event fix and its 59 not-assessed moves) and `orientation_reason`, which also changes text on events whose class did not change; the `*_reason` columns elsewhere change because the out-of-scope reason now names the accepted shared-family gate. The reproducible command for the same comparison is `python scripts/intron_splice_column_diff.py <commit> <files>`.

## Review round 3 corrections (base 7395365)

Computed by `scripts/intron_splice_model.py --stage review-audit --review-round round3` (`review_round3_changes.summary.json`) from the outputs committed at `7395365` and the current ones.

**1. An unavailable screen prediction is not a domain absence.** The sequence layer now says `no_chimeric_domain` only for a measured screen class (out of frame, not split on both, premature stop at the junction) on a product the screen built; a class that means the screen could not predict (`no_transcript_model`, `splice_site_unresolved`, `frame_convention_dependent`) is `not_assessed`. `spliced_tier` mirrors that status for these rows (no record was ever scored), so no HEURISTIC tier changed. Rows moved, by screen class:

| Cohort | change | rows |
|---|---|---|
| PCAWG TCGA SV | no_transcript_model: no_chimeric_domain -> not_assessed | 963 |
| PCAWG TCGA SV | splice_site_unresolved: no_chimeric_domain -> not_assessed | 4 |
| PCAWG TCGA SV | spliced status totals | no_chimeric_domain 1127, record 7 -> no_chimeric_domain 160, not_assessed 967, record 7 |
| PCAWG TCGA SV | sequence-layer metrics columns changed | none |
| MSK-IMPACT 50k | frame_convention_dependent: no_chimeric_domain -> not_assessed | 1 |
| MSK-IMPACT 50k | no_transcript_model: no_chimeric_domain -> not_assessed | 17 |
| MSK-IMPACT 50k | splice_site_unresolved: no_chimeric_domain -> not_assessed | 1 |
| MSK-IMPACT 50k | spliced status totals | no_chimeric_domain 88, record 2 -> no_chimeric_domain 69, not_assessed 19, record 2 |
| MSK-IMPACT 50k | sequence-layer metrics columns changed | none |

The corrected spliced-versus-retained cross-tab is in *Follow-up additions, C*. Events and family rows: `screen_predicts_product` is now blank (not `False`) when no screen row predicted and a row had no transcript model, and `spliced_product_basis` says so:

| Cohort | events: screen_predicts_product | family rows relabelled |
|---|---|---|
| PCAWG TCGA SV | False -> blank 169 | 260 |
| MSK-IMPACT 50k | False -> blank 27 | 17 |

**2. A missing transcript voids QC like a rejection** (the documented rule). Events with an end whose region is `no_transcript_model` now export every QC flag `not_assessed` and are excluded from the QC totals:

| Cohort | missing-transcript events | flag | before | after |
|---|---|---|---|---|
| PCAWG TCGA SV | 1462 | orientation_flag | 1392 pass, 0 flagged, 70 not_assessed | 0 pass, 0 flagged |
| PCAWG TCGA SV | 1462 | readthrough_flag | 1347 pass, 115 flagged, 0 not_assessed | 0 pass, 0 flagged |
| PCAWG TCGA SV | 1462 | partner_sv_flag | 1239 pass, 223 flagged, 0 not_assessed | 0 pass, 0 flagged |
| PCAWG TCGA SV |  | all three `pass` before | 1114 | 0 |
| MSK-IMPACT 50k | 73 | orientation_flag | 42 pass, 0 flagged, 31 not_assessed | 0 pass, 0 flagged |
| MSK-IMPACT 50k | 73 | readthrough_flag | 42 pass, 5 flagged, 26 not_assessed | 0 pass, 0 flagged |
| MSK-IMPACT 50k | 73 | partner_sv_flag | 67 pass, 0 flagged, 6 not_assessed | 0 pass, 0 flagged |
| MSK-IMPACT 50k |  | all three `pass` before | 39 | 0 |

**3. A possible stop anywhere in the translated sequence blocks a rescue or NMD call.** The cryptic-acceptor rescue now scans the kept 5' CDS prefix, the inserted intron and the 3' side up to its CDS for a codon that could be a stop (a base outside ACGT), and the spliced NMD call does the same over the fused CDS. The audit also found two places where a rescue candidate the check does not model was called negative or skipped: an acceptor in a non-coding exon before the CDS, and an acceptor past a non-final coding exon (the product would need an exon that is not modelled). Both are now `not_assessed`:

| Cohort | change | events | family rows | why (events) |
|---|---|---|---|---|
| PCAWG TCGA SV | no_rescuing_acceptor -> not_assessed | 8 | 15 | acceptor in a non-coding exon before the CDS (previously called negative) 5, acceptor past a non-final coding exon (previously skipped silently) 3 |
| PCAWG TCGA SV | retained / splice-site / product-breakpoint status changes | 0 |  |  |
| MSK-IMPACT 50k | no_rescuing_acceptor -> not_assessed | 3 | 8 | acceptor past a non-final coding exon (previously skipped silently) 3 |
| MSK-IMPACT 50k | retained / splice-site / product-breakpoint status changes | 0 |  |  |

**Did any candidate, tier, flag or named case move?**

- PCAWG TCGA SV: QC flags moved only on the missing-transcript events of item 2 (to `not_assessed`); rescue calls only as in item 3; sequence-layer metrics unchanged; screen classes, HEURISTIC tiers and candidates untouched. Named cases that moved: none.
- MSK-IMPACT 50k: QC flags moved only on the missing-transcript events of item 2 (to `not_assessed`); rescue calls only as in item 3; sequence-layer metrics unchanged; screen classes, HEURISTIC tiers and candidates untouched. Named cases that moved: CDKN2B::CDKN2A `P-0031864-T01` screen_predicts_product False -> blank, spliced_product_basis no product predicted by the screen -> not_assessed: the screen had no transcript model, so it made no prediction; GABPA::ERG `P-0023818-T01` screen_predicts_product False -> blank, spliced_product_basis no product predicted by the screen -> not_assessed: the screen had no transcript model, so it made no prediction.

**Column-level changes against 7395365:**

| Cohort | table | columns | rows changed per column | removed |
|---|---|---|---|---|
| PCAWG TCGA SV | events | 124 -> 125 | cryptic_acceptor_rescue 8, cryptic_acceptor_rescue_detail 8, orientation_class 1392, orientation_flag 1392, orientation_reason 1462, partner_sv_flag 1462, partner_sv_kind 223, partner_sv_reason 1462, readthrough_flag 1462, readthrough_reason 1462, screen_predicts_product 169, spliced_product_basis 169 | none |
| PCAWG TCGA SV | family_rows | 207 -> 208 | cryptic_acceptor_rescue 15, cryptic_acceptor_rescue_detail 15, spliced_product_basis 260 | none |
| MSK-IMPACT 50k | events | 124 -> 125 | cryptic_acceptor_rescue 3, cryptic_acceptor_rescue_detail 3, orientation_class 42, orientation_flag 42, orientation_reason 73, partner_sv_flag 67, partner_sv_reason 73, readthrough_flag 47, readthrough_reason 73, screen_predicts_product 27, spliced_product_basis 27 | none |
| MSK-IMPACT 50k | family_rows | 173 -> 174 | cryptic_acceptor_rescue 8, cryptic_acceptor_rescue_detail 8, spliced_product_basis 17 | none |

## Named cases

### PCAWG TCGA SV

**MAP3K3::STRADA** — 1 event(s), 1 in product scope.

- Sample `aacaba97-ecde`: 5' intron 16 (82 nt past the donor, 1048 nt before the acceptor); 3' intron 8 (1668 nt past the donor, 1405 nt before the acceptor). Screen (unchanged): PF00069 tandem_duplication_or_insertion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 582 aa; 3' CDS frame out_of_frame; domains kept whole: PF00564 (5'); truncated: PF00069 (5') (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 2045 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  Spliced product NMD: not predicted (the stop codon is at or past the last exon-exon junction).
  MaxEntScan: 5' donor 6.64 wild-type -> 6.64 as joined (exon 16 donor unchanged); 3' acceptor 10.05 wild-type -> 10.05 as joined (exon 9 acceptor unchanged); best cryptic donor 8.23 at +40, acceptor 5.85 at -43; rescue: no_rescuing_acceptor.
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**GNA14::GNAQ** — 1 event(s), 1 in product scope.

- Sample `0448206f-3ade`: 5' intron 2 (82887 nt past the donor, 11660 nt before the acceptor); 3' intron 5 (63350 nt past the donor, 2446 nt before the acceptor). Screen (unchanged): PF00503 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 122 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF00503 (5') (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 85427 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  Spliced product NMD: not predicted (the stop codon is at or past the last exon-exon junction).
  MaxEntScan: 5' donor 10.19 wild-type -> 10.19 as joined (exon 2 donor unchanged); 3' acceptor 10.27 wild-type -> 10.27 as joined (exon 6 acceptor unchanged); best cryptic donor 5.56 at +70, acceptor 5.13 at -11; rescue: not_assessed (2 of 2 candidate acceptor(s) not assessed; 3.78 at +70: would insert 2376 nt (not assessed); 3.58 at +88: would insert 2358 nt (not assessed)).
  QC: orientation pass (sense_sense); read-through pass (GNA14 is not upstream of GNAQ); partner SV pass (no other SV of this donor links the two genes).

**ABCA6::ABCA10** — 1 event(s), 1 in product scope.

- Sample `81a8b064-e735`: 5' intron 2 (1666 nt past the donor, 1442 nt before the acceptor); 3' intron 28 (5923 nt past the donor, 1228 nt before the acceptor). Screen (unchanged): PF00005 not_split_on_both, PF12698 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 52 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF12698 (5') (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 4001 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  Spliced product NMD: not predicted (the stop codon is at or past the last exon-exon junction).
  MaxEntScan: 5' donor 7.12 wild-type -> 7.12 as joined (exon 2 donor unchanged); 3' acceptor 9.63 wild-type -> 9.63 as joined (exon 29 acceptor unchanged); best cryptic donor 5.46 at -74, acceptor 6.96 at -34; rescue: no_rescuing_acceptor (3.49 at +18: out of frame).
  QC: orientation pass (sense_sense); read-through pass (ABCA6 is not upstream of ABCA10); partner SV pass (no other SV of this donor links the two genes).

**AKR1C2::AKR1C3** — 1 event(s), 1 in product scope.

- Sample `642e1379-1061`: 5' intron 2 (825 nt past the donor, 23 nt before the acceptor); 3' intron 7 (1520 nt past the donor, 1425 nt before the acceptor). Screen (unchanged): PF00248 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 88 aa; 3' CDS frame in_frame; domains kept whole: none; truncated: PF00248 (5') (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 2318 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  Spliced product NMD: not predicted (the stop codon is at or past the last exon-exon junction).
  MaxEntScan: 5' donor 8.56 wild-type -> 8.56 as joined (exon 2 donor unchanged); 3' acceptor 6.86 wild-type -> 6.86 as joined (exon 8 acceptor unchanged); best cryptic donor 5.73 at +54, acceptor 3.72 at +79; rescue: no_rescuing_acceptor (3.72 at +79: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**KIAA1919::SLC16A10** — 1 event(s), 1 in product scope.

- Sample `f848b66f-bd9e`: 5' intron 1 (1121 nt past the donor, 1409 nt before the acceptor); 3' intron 3 (20156 nt past the donor, 8771 nt before the acceptor). Screen (unchanged): PF07690 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 31 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF07690 (5') (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 10196 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  Spliced product NMD: not predicted (the stop codon is at or past the last exon-exon junction).
  MaxEntScan: 5' donor 7.54 wild-type -> 7.54 as joined (exon 1 donor unchanged); 3' acceptor 8.78 wild-type -> 8.78 as joined (exon 4 acceptor unchanged); best cryptic donor 9.27 at -68, acceptor 3.69 at -22; rescue: no_rescuing_acceptor.
  QC: orientation pass (sense_sense); read-through pass (KIAA1919 is not upstream of SLC16A10); partner SV pass (no other SV of this donor links the two genes).

**NFASC::NTRK1** — 1 event(s), 1 in product scope.

- Sample `2fdab641-d73b`: 5' intron 21 (682 nt past the donor, 4716 nt before the acceptor); 3' intron 8 (416 nt past the donor, 8 nt before the acceptor). Screen (unchanged): PF13895 splice_site_unresolved; spliced product basis: no spliced product: a break is inside the splice site it relies on.
  Retained-intron product: first stop in five prime intron, 825 aa; 3' CDS frame in_frame; domains kept whole: PF07679 (5'), PF07679 (5'), PF07679 (5'), PF07679 (5'), PF07679 (5'), PF00041 (5'), PF00041 (5'), PF13895 (5'); truncated: none (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 1710 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  MaxEntScan: 5' donor 7.35 wild-type -> 7.35 as joined (exon 21 donor unchanged); 3' acceptor 9.33 wild-type -> -2.09 as joined (exon 9 acceptor: 12 of 23 bases from the 5' partner); best cryptic donor 7.85 at +22, acceptor 8.68 at -4; rescue: no_rescuing_acceptor.
  QC: orientation pass (sense_sense); read-through pass (NFASC is not upstream of NTRK1); partner SV pass (no other SV of this donor links the two genes).

**LNPEP::ERAP2** — 1 event(s), 1 in product scope.

- Sample `fca08ee9-b480`: 5' intron 1 (26557 nt past the donor, 16407 nt before the acceptor); 3' intron 4 (2389 nt past the donor, 7 nt before the acceptor). Screen (unchanged): PF01433 splice_site_unresolved, PF11838 splice_site_unresolved; spliced product basis: no spliced product: a break is inside the splice site it relies on.
  Retained-intron product: first stop in five prime intron, 157 aa; 3' CDS frame in_frame; domains kept whole: none; truncated: none (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 27999 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  MaxEntScan: 5' donor 10.13 wild-type -> 10.13 as joined (exon 1 donor unchanged); 3' acceptor 6.84 wild-type -> 2.73 as joined (exon 5 acceptor: 13 of 23 bases from the 5' partner); best cryptic donor 3.16 at +7, acceptor 11.76 at -71; rescue: rescuing_acceptor_found (6.71 at +29: in frame from ERAP2 c.872, 0 nt inserted; 3' domains PF11838:intact, PF01433:truncated; 4.74 at +61: out of frame).
  QC: orientation pass (sense_sense); read-through pass (LNPEP is not upstream of ERAP2); partner SV pass (no other SV of this donor links the two genes).

**ISY1::ISY1-RAB43** — 2 event(s), 2 in product scope.

- Sample `d5372745-95cf`: 5' coding exon 7, c.312; 3' intron 5 (9551 nt past the donor, 1209 nt before the acceptor). Screen (unchanged): PF06246 no_transcript_model; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in three prime intron, 106 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF06246 (5') (alternative convention: stop in three prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 2048 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  Spliced product NMD: **predicted (`likely_not_translated`)**, stop 839 nt upstream of the last exon-exon junction.
  MaxEntScan: 5' donor absent (the break is upstream of the exon 7 donor, which is not in the junction); 3' acceptor 10.62 wild-type -> 10.62 as joined (exon 6 acceptor unchanged); best cryptic donor -2.00 at -9, acceptor 4.67 at -43; rescue: no_rescuing_acceptor (3.89 at +51: out of frame).
  QC: orientation not_assessed (2 ways to place the two genes on the two BEDPE sites); read-through flagged (annotated read-through gene (GENCODE v19): ISY1-RAB43); partner SV pass (no other SV of this donor links the two genes).

- Sample `e9cb8877-8e83`: 5' intron 10 (1105 nt past the donor, 2333 nt before the acceptor); 3' coding exon 10, c.669. Screen (unchanged): PF06246 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 328 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF06246 (5') (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 1214 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  Spliced product NMD: not predicted (stop within 50 nt).
  MaxEntScan: 5' donor 7.44 wild-type -> 7.44 as joined (exon 10 donor unchanged); 3' acceptor absent (the break is downstream of the exon 10 acceptor, which is not in the junction); best cryptic donor 1.01 at -74, acceptor 9.05 at +76; rescue: rescuing_acceptor_found (9.05 at +76: in frame from ISY1-RAB43 c.745, 0 nt inserted; 3' domains PF06246:truncated).
  QC: orientation not_assessed (2 ways to place the two genes on the two BEDPE sites); read-through flagged (annotated read-through gene (GENCODE v19): ISY1-RAB43); partner SV pass (no other SV of this donor links the two genes).

**CHURC1::CHURC1-FNTB** — 1 event(s), 1 in product scope.

- Sample `b38d0777-4901`: 5' intron 1 (8966 nt past the donor, 491 nt before the acceptor); 3' intron 1 (4278 nt past the donor, 5179 nt before the acceptor). Screen (unchanged): PF06573 clean_reconstitution; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 79 aa; 3' CDS frame in_frame; domains kept whole: none; truncated: PF06573 (5') (alternative convention: stop in five prime intron).
  Retained-intron product NMD: **predicted (`likely_not_translated`)**, stop 15270 nt upstream of the last exon-exon junction. The domains listed above are what the modelled sequence keeps; they are not evidence of a surviving domain, because the product is not expected to be translated.
  Spliced product NMD: not predicted (the stop codon is at or past the last exon-exon junction).
  MaxEntScan: 5' donor 8.19 wild-type -> 8.19 as joined (exon 1 donor unchanged); 3' acceptor 8.88 wild-type -> 8.88 as joined (exon 2 acceptor unchanged); best cryptic donor 8.82 at +78, acceptor 5.11 at -35; rescue: not_assessed (1 of 1 candidate acceptor(s) not assessed; 4.17 at +5: would insert 5174 nt (not assessed)).
  QC: orientation not_assessed (2 ways to place the two genes on the two BEDPE sites); read-through flagged (annotated read-through gene (GENCODE v19): CHURC1-FNTB); partner SV pass (no other SV of this donor links the two genes).


### MSK-IMPACT 50k

**FLI1::ERG** — 1 event(s), 1 in product scope.

- Sample `P-0053737-T01`: 5' coding exon 9, c.1040; 3' coding exon 10, c.1110. Screen (unchanged): PF00178 tandem_duplication_or_insertion, PF02198 not_split_on_both; spliced product basis: direct DNA join of two coding exons (no splicing assumed).
  Retained-intron product: not_applicable (neither break is intronic).
  Spliced product NMD: not predicted (the stop codon is at or past the last exon-exon junction).
  MaxEntScan: 5' donor absent (exon 9 is the last exon (no donor)); 3' acceptor absent (the break is downstream of the exon 10 acceptor, which is not in the junction); best cryptic donor 2.46 at +266, acceptor 6.73 at +200; rescue: rescuing_acceptor_found (6.73 at +200: in frame from ERG c.1310, 0 nt inserted; 3' domains none; 6.28 at +222: out of frame; 5.01 at +169: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**GABPA::ERG** — 1 event(s), 1 in product scope.

- Sample `P-0023818-T01`: 5' intron 9 (2791 nt past the donor, 1426 nt before the acceptor); 3' coding exon 10, c.958. Screen (unchanged): PF00178 no_transcript_model, PF02198 no_transcript_model; spliced product basis: not_assessed: the screen had no transcript model, so it made no prediction.
  Retained-intron product: first stop in five prime intron, 379 aa; 3' CDS frame in_frame; domains kept whole: PF11620 (5'), PF02198 (5'); truncated: PF00178 (5') (alternative convention: stop in five prime intron).
  Retained-intron product NMD: not predicted (the stop codon is at or past the last exon-exon junction). Domain-survival evidence: yes.
  MaxEntScan: 5' donor 10.22 wild-type -> 10.22 as joined (exon 9 donor unchanged); 3' acceptor absent (the break is downstream of the exon 10 acceptor, which is not in the junction); best cryptic donor 2.46 at +418, acceptor 6.73 at +352; rescue: rescuing_acceptor_found (6.73 at +352: out of frame; 6.28 at +374: in frame from ERG c.1332, 0 nt inserted; 3' domains none; 6.05 at +14: in frame from ERG c.972, 0 nt inserted; 3' domains PF00178:truncated; 5.01 at +321: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**HCK::LYN** — 1 event(s), 1 in product scope.

- Sample `P-0053737-T01`: 5' coding exon 10, c.827; 3' coding exon 9, c.857. Screen (unchanged): PF00017 not_split_on_both, PF00018 not_split_on_both, PF07714 frame_convention_dependent; spliced product basis: direct DNA join of two coding exons (no splicing assumed).
  Retained-intron product: not_applicable (neither break is intronic).
  Spliced product NMD: **predicted (`likely_not_translated`)**, stop 437 nt upstream of the last exon-exon junction.
  MaxEntScan: 5' donor absent (the break is upstream of the exon 10 donor, which is not in the junction); 3' acceptor absent (the break is downstream of the exon 9 acceptor, which is not in the junction); best cryptic donor 3.70 at +50, acceptor 5.64 at +76; rescue: no_rescuing_acceptor (5.64 at +76: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**STAT5B::STAT5A** — 1 event(s), 1 in product scope.

- Sample `P-0029972-T01`: 5' coding exon 9, c.1052; 3' coding exon 10, c.1005. Screen (unchanged): PF00017 not_split_on_both, PF01017 not_split_on_both, PF02864 tandem_duplication_or_insertion, PF02865 not_split_on_both; spliced product basis: direct DNA join of two coding exons (no splicing assumed).
  Retained-intron product: not_applicable (neither break is intronic).
  Spliced product NMD: not predicted (the stop codon is at or past the last exon-exon junction).
  MaxEntScan: 5' donor absent (the break is upstream of the exon 9 donor, which is not in the junction); 3' acceptor absent (the break is downstream of the exon 10 acceptor, which is not in the junction); best cryptic donor 6.66 at +100, acceptor 7.50 at +100; rescue: no_rescuing_acceptor (7.50 at +100: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).


## Calibration against same-patient RNA

Among the two supplied RNA comparisons (taken from the task brief, `calibration_rna_evidence.tsv`; not re-derived here and not the result of a search of either cohort for RNA evidence), each is set against both predictions below. **Two cases are not a validation**; they only show whether the two predictions are consistent with what was seen. Split reads for one junction do not exclude other isoforms: the data give no basis to rule out coexisting isoforms (a retained-intron or cryptic-acceptor transcript alongside the one observed).

- **ABCA6::ABCA10** (`81a8b064-e735`): RNA: the exact predicted junction, 14 split reads, in frame. Spliced product: predicted (agrees). Retained-intron product: stop in five prime intron after 52 aa — not what the RNA showed, so the spliced prediction, not retention, matches the observed junction (which does not rule out a coexisting retained isoform). MaxEntScan: donor 7.12 and acceptor 9.63, both unchanged by the join — consistent with the canonical splice the RNA shows.
- **LNPEP::ERAP2** (`fca08ee9-b480`): RNA: skipping of the exon whose splice site the break damages, 1 split read. Screen: `splice_site_unresolved` (no product). MaxEntScan: that acceptor goes from 6.84 wild-type to 2.73 as joined (weaker, consistent with the skip). The cryptic-acceptor check nominates an in-frame cryptic acceptor (6.71 at +29: in frame from ERAP2 c.872, 0 nt inserted), which the single read does not show (nor rules out). Retained-intron product: stop in five prime intron after 157 aa, not what the RNA showed.

## Identity of pre-existing columns

- PCAWG TCGA SV: 1247 family rows, 99 pre-existing columns, content-identical to the screen input: True.
- MSK-IMPACT 50k: 90 family rows, 65 pre-existing columns, content-identical to the screen input: True.
- MSK: the all-events re-run's shared-family rows are checked content-identical to the committed `runs/screen_coverage_fixes_2026-11-30/msk_impact_50k_2026.domain_screen.tsv.gz` before each events stage (the stage stops otherwise).
- No earlier run's output is modified: `git diff --exit-code origin/main -- runs/pcawg_tcga_sv_screen_2026-11-13 runs/screen_coverage_fixes_2026-11-30 runs/domain_screen_pilot_2026-11-10` is clean (see the PR description).

## Limits

- PCAWG TCGA SV: 363 event key(s) shared by more than one screen event (same sample, genes and breakpoints); each key is one event here, all its rows are in the family-row output, and a key whose rows disagree on identity is rejected.
- MSK-IMPACT 50k: 1 event key(s) shared by more than one screen event (same sample, genes and breakpoints); each key is one event here, all its rows are in the family-row output, and a key whose rows disagree on identity is rejected.
- Retained products and splice evidence are built only for accepted events whose accepted transcripts share a Pfam family (whether or not the screen predicts a product); other events are located and flagged only.
- The retained product assumes the whole junction intron is kept and every other intron is spliced normally; partial retention and other cryptic exons are not modelled. NMD is the 50 nt rule on the modelled exon structure only (no 3' UTR sequence, no EJC-independent NMD, no reinitiation).
- Breakpoint resolution uses only what the sources give: no MSK end and no PCAWG end has an interval, so no end is `interval_within_single_intron` here.
- The sequence layer's tier rules were written for two-parent chimeras; for a retained-intron protein `U7_junction_outside_hit` fires by construction when the domain ends before the junction.
- MaxEntScan scores are for annotated-like sites; scoring chimeric sequence is unvalidated, the 3.0 cut-off is a reporting threshold, and the cryptic scan covers only 100 nt either side of the junction (plus a broken 3' coding exon).
- The read-through gene list is GENCODE v19 tags; the adjacency rule uses GENCODE v19 gene bodies and a 200,000 nt gap, a documented choice rather than a validated one.
- MSK partner SVs are linked within one sample; the same SV in a second sample of the same patient is not counted as a second junction.
- The census uses each gene's canonical transcript only.

