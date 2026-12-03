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

- PCAWG TCGA SV: where the screen had located an end, the intron/exon call agrees on 1136 of 1136 ends.
- MSK-IMPACT 50k: where the screen had located an end, the intron/exon call agrees on 95 of 96 ends; the 1 difference(s) are ends the screen moved onto an exon edge with its 1-3 nt near-splice-site snap (an IMPRECISE breakpoint); this table reports the coordinate as called.

## 2. Retained-intron product beside the spliced product

For events the screen built a product for (a shared Pfam family), the retained-intron product is built from the same DNA without splicing out the junction intron (`cfh.mapping.intron_retention`): 5' coding sequence through the last exon before the break, the 5' intron to the break, the 3' intron from the break to the next coding base, then the 3' coding sequence. Intron sequence is streamed from Ensembl REST (GRCh37 host) in 600 nt windows until the first in-frame stop; each fetched piece is anchored by checking the reference bases next to it against the transcript's own CDS. The spliced product is never replaced: every family row keeps the screen's columns and gains `spliced_product_basis`, which labels a splice-mediated product **'predicted, assumes canonical splicing'**.

| Cohort | events in scope | assessed | not applicable | not assessed | stop in 5' CDS | stop in 5' intron | stop in 3' intron | reaches 3' CDS | keeps a whole domain | only truncated domains | keeps any 3' domain |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PCAWG TCGA SV | 652 | 496 | 72 | 84 | 2 | 463 | 31 | 0 | 324 | 120 | 0 |
| MSK-IMPACT 50k | 53 | 37 | 11 | 5 | 1 | 27 | 9 | 0 | 23 | 2 | 0 |

- PCAWG TCGA SV: not applicable — a break is outside the coding region or in a UTR: 62, neither break is intronic: 10; not assessed — ENST00000502978 exon structure gives a 1033 nt CDS but its sequence is 1035 nt: 2, ENST00000605528 CDS length 859 is not a whole codon: 2, a partner has no located transcript: 3, missing or invalid chromosome or breakpoint: 77. Window fetch failures recorded: 0.
  Family rows by `spliced_product_basis`: 'direct DNA join of two coding exons (no splicing assumed)' 2, 'no product predicted by the screen' 278, 'no spliced product: a break is inside the splice site it relies on' 4, 'predicted, assumes canonical splicing' 874.
- MSK-IMPACT 50k: not applicable — a break is outside the coding region or in a UTR: 3, neither break is intronic: 8; not assessed — a partner has no located transcript: 1, missing or invalid chromosome or breakpoint: 4. Window fetch failures recorded: 0.
  Family rows by `spliced_product_basis`: 'direct DNA join of two coding exons (no splicing assumed)' 17, 'no product predicted by the screen' 17, 'no spliced product: a break is inside the splice site it relies on' 1, 'predicted, assumes canonical splicing' 55.

The alternative coordinate convention (3' reported base dropped) is reported in `alternative_convention_retained_*`; first-stop region agrees with the default convention on 496 of 496 PCAWG TCGA SV events, 37 of 37 MSK-IMPACT 50k events.

Events outside the product scope (no shared Pfam family) have no spliced product to compare with; their retained-product and splice-evidence columns are `not_assessed` with the reason 'outside scope'. They are located (section 1) and QC-flagged (section 5).

## 3. Domain-internal intron census

Every Pfam family appearing in any screen (PCAWG, MSK-IMPACT and the four RNA tables): 1062 families. Each domain is projected onto CDS bases (residues s..e cover c.3(s-1)+1..c.3e) on the gene's canonical transcript; a coding-exon boundary strictly inside the domain means splicing can cut it. Genes are those of the screens on each build (GRCh37: DNA cohorts, 9933 genes; GRCh38: RNA cohorts, 3699 genes), plus FEV requested explicitly. A domain is `not_assessed` when the coding exons do not add up to 3 x protein length + 3 (989 of 32890 domain records). Full table: `domain_intron_census.tsv`; per domain: `domain_intron_census_domains.tsv.gz`.

| Build | families | every gene has a domain-internal intron | mixed | no gene has one (only mid-exon DNA breaks can split it) |
|---|---|---|---|---|
| GRCh37 | 859 | 585 | 227 | 47 |
| GRCh38 | 1034 | 784 | 164 | 86 |

- ETS (PF00178), GRCh37: with a domain-internal intron 13 (EHF,ELF1,ELF2,ELF3,ELK3,ERF,ETS1,ETS2,ETV1,ETV4,ETV5,ETV6,GABPA); without 5 (ERG,FEV,FLI1,SPI1,SPIB).
- ETS (PF00178), GRCh38: with a domain-internal intron 4 (EHF,ELF5,ETS1,ETS2); without 3 (ERG,FEV,FLI1).
- ERG: GRCh37: without; GRCh38: without
- FLI1: GRCh37: without; GRCh38: without
- FEV: GRCh37: without; GRCh38: without

The ETS result is read from the data, not assumed: ERG, FLI1 and FEV have no coding-exon boundary inside their ETS domain, so an RNA junction at an annotated splice site cannot split it; only a DNA break inside that exon can.

## 4. Splice-site evidence (MaxEntScan)

Implementation: a port of maxentpy (https://github.com/kepbod/maxentpy, commit b5e69aa, **MIT licence**, verified in its LICENSE file and copied to `src/cfh/mapping/data/maxentscan/LICENSE.maxentpy`), maximum-entropy model only. Its score tables are maxentpy's, derived from the Burge lab MaxEntScan distribution, whose own README says 'Copyright 2004, Gene Yeo, Chris Burge' and asks for citation (Yeo & Burge, J Comput Biol 2004); that upstream notice is not an OSI licence. Parity with the original Perl `score5.pl`/`score3.pl`: 4003 of 4003 sites identical to two decimals (2000 seeded random donors and acceptors plus the upstream examples). Tables use ~0.7 MB. SpliceAI is not used.

**MaxEntScan on a chimeric junction is unvalidated: there is no published precedent for scoring a splice site whose bases come from two genes joined by a rearrangement.** These columns are evidence only; the 6/20 nt `splice_site_unresolved` rule and every class are unchanged.

Columns: the 5' partner's nearest canonical donor (9-mer) and the 3' partner's nearest canonical acceptor (23-mer), wild-type vs as-joined (`absent` when the break leaves that site out of the junction); a cryptic scan of every GT donor and AG acceptor wholly inside the joined sequence 100 nt either side of the junction (extended to the end of a broken 3' coding exon), excluding annotated boundaries, counting sites with MaxEnt >= 3.0 (a reporting cut-off, not a validated threshold); and a cryptic-acceptor rescue check (in frame with the 3' CDS, no stop before it, inserted intron <= 2,000 nt).

| Cohort | events in scope | assessed | donor altered by the join | acceptor altered by the join | events with a cryptic donor >= 3 | with a cryptic acceptor >= 3 | with an in-frame rescuing cryptic acceptor |
|---|---|---|---|---|---|---|---|
| PCAWG TCGA SV | 652 | 568 | 0 of 510 (0 weaker) | 3 of 541 (3 weaker) | 181 | 532 | 6 |
| MSK-IMPACT 50k | 53 | 48 | 1 of 30 (1 weaker) | 1 of 27 (1 weaker) | 31 | 40 | 8 |

## 5. QC flags (flags only; no tier changes)

`orientation_flag`: from the breakend directions (PCAWG BEDPE strands; MSK `Connection_Type` read with the Delly convention, `3to5` = site 1 keeps its lower side, site 2 its higher side) and GENCODE v19 gene strands, a join is `sense_sense`, `five_to_five`, `three_to_three`, or `sense_sense_reversed_partners` (a sense join whose 5' gene is the screen's 3' partner: it makes the opposite fusion). Strands must be exactly ASCII `+`/`-`. `readthrough_flag`: an annotated read-through gene (every GENCODE v19 transcript tagged `readthrough_transcript`), or same chromosome and strand, 5' gene upstream, no protein-coding gene on that strand in between, gene bodies <= 200,000 nt apart. `partner_sv_flag`: another SV in the same tumour sample (PCAWG: one aliquot per donor) touching both genes — `reciprocal` (opposite 5'/3' order), `same_order`, or `other` (not a sense join). Counts exclude events with a rejected or missing transcript (audit line below each table).

**PCAWG TCGA SV**

| Flag | pass | flagged | not_assessed | detail |
|---|---|---|---|---|
| orientation | 12346 | 0 | 690 | sense_sense 12346 |
| read-through | 12009 | 1027 | 0 |  |
| partner SV | 11014 | 2022 | 0 | other 638, reciprocal 1126, same_order 258 |

Audit: 7063 events with a rejected or missing transcript are not counted.

**MSK-IMPACT 50k**

| Flag | pass | flagged | not_assessed | detail |
|---|---|---|---|---|
| orientation | 4109 | 932 | 159 | five_to_five 3, sense_sense 4109, sense_sense_reversed_partners 927, three_to_three 2 |
| read-through | 4877 | 181 | 142 |  |
| partner SV | 5168 | 6 | 26 | reciprocal 6 |

Audit: 0 events with a rejected or missing transcript are not counted.

Check of the MSK `Connection_Type` reading on recurrent fusions: EML4::ALK 217 of 217 sense-sense; KIAA1549::BRAF 43 of 43 sense-sense; CCDC6::RET 48 of 48 sense-sense; EWSR1::FLI1 110 of 110 sense-sense; TMPRSS2::ERG 412 of 737 sense-sense. Of the other TMPRSS2::ERG events, 324 are `sense_sense_reversed_partners`: their breakend directions give ERG::TMPRSS2, i.e. the reciprocal junction of the rearrangement, which MSK labels with the same gene pair. In PCAWG the screened pairs were built as sense pairs, so this re-derivation is a consistency check; 0 events disagree and are flagged.

## Named cases

### PCAWG TCGA SV

**MAP3K3::STRADA** — 1 event(s), 1 with a screen product.

- Sample `aacaba97-ecde`: 5' intron 16 (82 nt past the donor, 1048 nt before the acceptor); 3' intron 8 (1668 nt past the donor, 1405 nt before the acceptor). Screen (unchanged): PF00069 tandem_duplication_or_insertion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 582 aa; 3' CDS frame out_of_frame; domains kept whole: PF00564 (5'); truncated: PF00069 (5') (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 6.64 wild-type -> 6.64 as joined (exon 16 donor unchanged); 3' acceptor 10.05 wild-type -> 10.05 as joined (exon 9 acceptor unchanged); best cryptic donor 8.23 at +40, acceptor 5.85 at -43; rescue: no_rescuing_acceptor.
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**GNA14::GNAQ** — 1 event(s), 1 with a screen product.

- Sample `0448206f-3ade`: 5' intron 2 (82887 nt past the donor, 11660 nt before the acceptor); 3' intron 5 (63350 nt past the donor, 2446 nt before the acceptor). Screen (unchanged): PF00503 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 122 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF00503 (5') (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 10.19 wild-type -> 10.19 as joined (exon 2 donor unchanged); 3' acceptor 10.27 wild-type -> 10.27 as joined (exon 6 acceptor unchanged); best cryptic donor 5.56 at +70, acceptor 5.13 at -11; rescue: no_rescuing_acceptor (3.78 at +70: would insert 2376 nt (not assessed); 3.58 at +88: would insert 2358 nt (not assessed)).
  QC: orientation pass (sense_sense); read-through pass (GNA14 is not upstream of GNAQ); partner SV pass (no other SV of this donor links the two genes).

**ABCA6::ABCA10** — 1 event(s), 1 with a screen product.

- Sample `81a8b064-e735`: 5' intron 2 (1666 nt past the donor, 1442 nt before the acceptor); 3' intron 28 (5923 nt past the donor, 1228 nt before the acceptor). Screen (unchanged): PF00005 not_split_on_both, PF12698 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 52 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF12698 (5') (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 7.12 wild-type -> 7.12 as joined (exon 2 donor unchanged); 3' acceptor 9.63 wild-type -> 9.63 as joined (exon 29 acceptor unchanged); best cryptic donor 5.46 at -74, acceptor 6.96 at -34; rescue: no_rescuing_acceptor (3.49 at +18: out of frame).
  QC: orientation pass (sense_sense); read-through pass (ABCA6 is not upstream of ABCA10); partner SV pass (no other SV of this donor links the two genes).

**AKR1C2::AKR1C3** — 1 event(s), 1 with a screen product.

- Sample `642e1379-1061`: 5' intron 2 (825 nt past the donor, 23 nt before the acceptor); 3' intron 7 (1520 nt past the donor, 1425 nt before the acceptor). Screen (unchanged): PF00248 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 88 aa; 3' CDS frame in_frame; domains kept whole: none; truncated: PF00248 (5') (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 8.56 wild-type -> 8.56 as joined (exon 2 donor unchanged); 3' acceptor 6.86 wild-type -> 6.86 as joined (exon 8 acceptor unchanged); best cryptic donor 5.73 at +54, acceptor 3.72 at +79; rescue: no_rescuing_acceptor (3.72 at +79: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**KIAA1919::SLC16A10** — 1 event(s), 1 with a screen product.

- Sample `f848b66f-bd9e`: 5' intron 1 (1121 nt past the donor, 1409 nt before the acceptor); 3' intron 3 (20156 nt past the donor, 8771 nt before the acceptor). Screen (unchanged): PF07690 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 31 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF07690 (5') (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 7.54 wild-type -> 7.54 as joined (exon 1 donor unchanged); 3' acceptor 8.78 wild-type -> 8.78 as joined (exon 4 acceptor unchanged); best cryptic donor 9.27 at -68, acceptor 3.69 at -22; rescue: no_rescuing_acceptor.
  QC: orientation pass (sense_sense); read-through pass (KIAA1919 is not upstream of SLC16A10); partner SV pass (no other SV of this donor links the two genes).

**NFASC::NTRK1** — 1 event(s), 1 with a screen product.

- Sample `2fdab641-d73b`: 5' intron 21 (682 nt past the donor, 4716 nt before the acceptor); 3' intron 8 (416 nt past the donor, 8 nt before the acceptor). Screen (unchanged): PF13895 splice_site_unresolved; spliced product basis: no spliced product: a break is inside the splice site it relies on.
  Retained-intron product: first stop in five prime intron, 825 aa; 3' CDS frame in_frame; domains kept whole: PF07679 (5'), PF07679 (5'), PF07679 (5'), PF07679 (5'), PF07679 (5'), PF00041 (5'), PF00041 (5'), PF13895 (5'); truncated: none (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 7.35 wild-type -> 7.35 as joined (exon 21 donor unchanged); 3' acceptor 9.33 wild-type -> -2.09 as joined (exon 9 acceptor: 12 of 23 bases from the 5' partner); best cryptic donor 7.85 at +22, acceptor 8.68 at -4; rescue: no_rescuing_acceptor.
  QC: orientation pass (sense_sense); read-through pass (NFASC is not upstream of NTRK1); partner SV pass (no other SV of this donor links the two genes).

**LNPEP::ERAP2** — 1 event(s), 1 with a screen product.

- Sample `fca08ee9-b480`: 5' intron 1 (26557 nt past the donor, 16407 nt before the acceptor); 3' intron 4 (2389 nt past the donor, 7 nt before the acceptor). Screen (unchanged): PF01433 splice_site_unresolved, PF11838 splice_site_unresolved; spliced product basis: no spliced product: a break is inside the splice site it relies on.
  Retained-intron product: first stop in five prime intron, 157 aa; 3' CDS frame in_frame; domains kept whole: none; truncated: none (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 10.13 wild-type -> 10.13 as joined (exon 1 donor unchanged); 3' acceptor 6.84 wild-type -> 2.73 as joined (exon 5 acceptor: 13 of 23 bases from the 5' partner); best cryptic donor 3.16 at +7, acceptor 11.76 at -71; rescue: rescuing_acceptor_found (6.71 at +29: in frame from ERAP2 c.872, 0 nt inserted; 3' domains PF11838:intact, PF01433:truncated; 4.74 at +61: out of frame).
  QC: orientation pass (sense_sense); read-through pass (LNPEP is not upstream of ERAP2); partner SV pass (no other SV of this donor links the two genes).

**ISY1::ISY1-RAB43** — 2 event(s), 2 with a screen product.

- Sample `d5372745-95cf`: 5' coding exon 7, c.312; 3' intron 5 (9551 nt past the donor, 1209 nt before the acceptor). Screen (unchanged): PF06246 no_transcript_model; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in three prime intron, 106 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF06246 (5') (alternative convention: stop in three prime intron).
  MaxEntScan: 5' donor absent (the break is upstream of the exon 7 donor, which is not in the junction); 3' acceptor 10.62 wild-type -> 10.62 as joined (exon 6 acceptor unchanged); best cryptic donor -2.00 at -9, acceptor 4.67 at -43; rescue: no_rescuing_acceptor (3.89 at +51: out of frame).
  QC: orientation not_assessed (2 ways to place the two genes on the two BEDPE sites); read-through flagged (annotated read-through gene (GENCODE v19): ISY1-RAB43); partner SV pass (no other SV of this donor links the two genes).

- Sample `e9cb8877-8e83`: 5' intron 10 (1105 nt past the donor, 2333 nt before the acceptor); 3' coding exon 10, c.669. Screen (unchanged): PF06246 gap_or_deletion; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 328 aa; 3' CDS frame out_of_frame; domains kept whole: none; truncated: PF06246 (5') (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 7.44 wild-type -> 7.44 as joined (exon 10 donor unchanged); 3' acceptor absent (the break is downstream of the exon 10 acceptor, which is not in the junction); best cryptic donor 1.01 at -74, acceptor 9.05 at +76; rescue: rescuing_acceptor_found (9.05 at +76: in frame from ISY1-RAB43 c.745, 0 nt inserted; 3' domains PF06246:truncated).
  QC: orientation not_assessed (2 ways to place the two genes on the two BEDPE sites); read-through flagged (annotated read-through gene (GENCODE v19): ISY1-RAB43); partner SV pass (no other SV of this donor links the two genes).

**CHURC1::CHURC1-FNTB** — 1 event(s), 1 with a screen product.

- Sample `b38d0777-4901`: 5' intron 1 (8966 nt past the donor, 491 nt before the acceptor); 3' intron 1 (4278 nt past the donor, 5179 nt before the acceptor). Screen (unchanged): PF06573 clean_reconstitution; spliced product basis: predicted, assumes canonical splicing.
  Retained-intron product: first stop in five prime intron, 79 aa; 3' CDS frame in_frame; domains kept whole: none; truncated: PF06573 (5') (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 8.19 wild-type -> 8.19 as joined (exon 1 donor unchanged); 3' acceptor 8.88 wild-type -> 8.88 as joined (exon 2 acceptor unchanged); best cryptic donor 8.82 at +78, acceptor 5.11 at -35; rescue: no_rescuing_acceptor (4.17 at +5: would insert 5174 nt (not assessed)).
  QC: orientation not_assessed (2 ways to place the two genes on the two BEDPE sites); read-through flagged (annotated read-through gene (GENCODE v19): CHURC1-FNTB); partner SV pass (no other SV of this donor links the two genes).


### MSK-IMPACT 50k

**FLI1::ERG** — 1 event(s), 1 with a screen product.

- Sample `P-0053737-T01`: 5' coding exon 9, c.1040; 3' coding exon 10, c.1110. Screen (unchanged): PF00178 tandem_duplication_or_insertion, PF02198 not_split_on_both; spliced product basis: direct DNA join of two coding exons (no splicing assumed).
  Retained-intron product: not_applicable (neither break is intronic).
  MaxEntScan: 5' donor absent (exon 9 is the last exon (no donor)); 3' acceptor absent (the break is downstream of the exon 10 acceptor, which is not in the junction); best cryptic donor 2.46 at +266, acceptor 6.73 at +200; rescue: rescuing_acceptor_found (6.73 at +200: in frame from ERG c.1310, 0 nt inserted; 3' domains none; 6.28 at +222: out of frame; 5.01 at +169: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**GABPA::ERG** — 1 event(s), 1 with a screen product.

- Sample `P-0023818-T01`: 5' intron 9 (2791 nt past the donor, 1426 nt before the acceptor); 3' coding exon 10, c.958. Screen (unchanged): PF00178 no_transcript_model, PF02198 no_transcript_model; spliced product basis: no product predicted by the screen.
  Retained-intron product: first stop in five prime intron, 379 aa; 3' CDS frame in_frame; domains kept whole: PF11620 (5'), PF02198 (5'); truncated: PF00178 (5') (alternative convention: stop in five prime intron).
  MaxEntScan: 5' donor 10.22 wild-type -> 10.22 as joined (exon 9 donor unchanged); 3' acceptor absent (the break is downstream of the exon 10 acceptor, which is not in the junction); best cryptic donor 2.46 at +418, acceptor 6.73 at +352; rescue: rescuing_acceptor_found (6.73 at +352: out of frame; 6.28 at +374: in frame from ERG c.1332, 0 nt inserted; 3' domains none; 6.05 at +14: in frame from ERG c.972, 0 nt inserted; 3' domains PF00178:truncated; 5.01 at +321: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**HCK::LYN** — 1 event(s), 1 with a screen product.

- Sample `P-0053737-T01`: 5' coding exon 10, c.827; 3' coding exon 9, c.857. Screen (unchanged): PF00017 not_split_on_both, PF00018 not_split_on_both, PF07714 frame_convention_dependent; spliced product basis: direct DNA join of two coding exons (no splicing assumed).
  Retained-intron product: not_applicable (neither break is intronic).
  MaxEntScan: 5' donor absent (the break is upstream of the exon 10 donor, which is not in the junction); 3' acceptor absent (the break is downstream of the exon 9 acceptor, which is not in the junction); best cryptic donor 3.70 at +50, acceptor 5.64 at +76; rescue: no_rescuing_acceptor (5.64 at +76: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).

**STAT5B::STAT5A** — 1 event(s), 1 with a screen product.

- Sample `P-0029972-T01`: 5' coding exon 9, c.1052; 3' coding exon 10, c.1005. Screen (unchanged): PF00017 not_split_on_both, PF01017 not_split_on_both, PF02864 tandem_duplication_or_insertion, PF02865 not_split_on_both; spliced product basis: direct DNA join of two coding exons (no splicing assumed).
  Retained-intron product: not_applicable (neither break is intronic).
  MaxEntScan: 5' donor absent (the break is upstream of the exon 9 donor, which is not in the junction); 3' acceptor absent (the break is downstream of the exon 10 acceptor, which is not in the junction); best cryptic donor 6.66 at +100, acceptor 7.50 at +100; rescue: no_rescuing_acceptor (7.50 at +100: out of frame).
  QC: orientation pass (sense_sense); read-through pass (different chromosome or strand); partner SV pass (no other SV of this donor links the two genes).


## Calibration against same-patient RNA

Only two events have expressed-junction evidence (taken from the task brief, `calibration_rna_evidence.tsv`; not re-derived here). **Two cases are not a validation**; they only show whether the two predictions are consistent with what was seen.

- **ABCA6::ABCA10** (`81a8b064-e735`): RNA: the exact predicted junction, 14 split reads, in frame. Spliced product: predicted (agrees). Retained-intron product: stop in five prime intron after 52 aa — not what the RNA showed, so here the spliced prediction, not retention, matches. MaxEntScan: donor 7.12 and acceptor 9.63, both unchanged by the join — consistent with the canonical splice the RNA shows.
- **LNPEP::ERAP2** (`fca08ee9-b480`): RNA: skipping of the exon whose splice site the break damages, 1 split read. Screen: `splice_site_unresolved` (no product). MaxEntScan: that acceptor goes from 6.84 wild-type to 2.73 as joined (weaker, consistent with the skip). The cryptic-acceptor check nominates an in-frame cryptic acceptor (6.71 at +29: in frame from ERAP2 c.872, 0 nt inserted), which the single read does not show. Retained-intron product: stop in five prime intron after 157 aa, not what the RNA showed.

## Identity of pre-existing columns

- PCAWG TCGA SV: 1247 family rows, 99 pre-existing columns, content-identical to the screen input: True.
- MSK-IMPACT 50k: 90 family rows, 65 pre-existing columns, content-identical to the screen input: True.
- MSK: the all-events re-run's shared-family rows are checked content-identical to the committed `runs/screen_coverage_fixes_2026-11-30/msk_impact_50k_2026.domain_screen.tsv.gz` before each events stage (the stage stops otherwise).
- No earlier run's output is modified: `git diff --exit-code origin/main -- runs/pcawg_tcga_sv_screen_2026-11-13 runs/screen_coverage_fixes_2026-11-30 runs/domain_screen_pilot_2026-11-10` is clean (see the PR description).

## Limits

- PCAWG TCGA SV: 363 event key(s) shared by more than one screen event (same sample, genes and breakpoints); each key is one event here, all its rows are in the family-row output, and a key whose rows disagree on identity is rejected.
- MSK-IMPACT 50k: 1 event key(s) shared by more than one screen event (same sample, genes and breakpoints); each key is one event here, all its rows are in the family-row output, and a key whose rows disagree on identity is rejected.
- Retained products and splice evidence are built only for events the screen built a product for (a shared Pfam family); other events are located and flagged only.
- The retained product assumes the whole junction intron is kept and every other intron is spliced normally; partial retention, other cryptic exons and NMD are not modelled.
- MaxEntScan scores are for annotated-like sites; scoring chimeric sequence is unvalidated, the 3.0 cut-off is a reporting threshold, and the cryptic scan covers only 100 nt either side of the junction (plus a broken 3' coding exon).
- The read-through gene list is GENCODE v19 tags; the adjacency rule uses GENCODE v19 gene bodies and a 200,000 nt gap, a documented choice rather than a validated one.
- MSK partner SVs are linked within one sample; the same SV in a second sample of the same patient is not counted as a second junction.
- The census uses each gene's canonical transcript only.

