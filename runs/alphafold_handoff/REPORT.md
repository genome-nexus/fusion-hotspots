# AlphaFold handoff export

- Chimera records: 44
- Parent records: 88
- FASTA records and manifest rows: 132 each

| Sequence tier | Chimeras |
| --- | ---: |
| likely_broken | 11 |
| likely_intact | 19 |
| not_assessed | 1 |
| uncertain | 13 |

| Cohort | Chimeras |
| --- | ---: |
| depmap_22q2 | 18 |
| msk_impact_50k_2026 | 2 |
| pcawg_tcga_sv | 7 |
| target_consolidated | 7 |
| target_starfusion | 6 |
| tcga_gtex | 23 |

A chimera can contribute to several cohort counts.

PCAWG TCGA DNA inputs available. Screen: 18 event-family rows / 17 events; 11 rows / 10 events excluded because no scored chimeric protein was available (not_assessed):

- LMNB2::KRT85 (SARC-US::f75d2589-fd7b-49a1-a1c8-0b4726b81f3c, SVMERGE347, PF00038): the junction shifts the reading frame
- RBP2::RBP1 (UCEC-US::e56491af-718f-4ca1-b3cd-0e5b3154697b, SVMERGE66, PF00061): the junction shifts the reading frame
- ZNF69::ZNF844 (SARC-US::c5b0e6be-48b5-40e5-9d90-f9112050aa88, SVMERGE23, PF01352): ZNF844 3' break keeps only 12 nt before the exon 2 splice acceptor (-20..-1), inside the polypyrimidine tract / branch region; whether the joined sequence restores it is unresolved
- NFASC::NTRK1 (GBM-US::3f960d3b-a58c-43d0-a8a4-f3555b399c9d, SVMERGE19, PF13895): NTRK1 3' break keeps only 8 nt before the exon 9 splice acceptor (-20..-1), inside the polypyrimidine tract / branch region; whether the joined sequence restores it is unresolved
- GABRG3::GABRA5 (BRCA-US::5ed024e8-d05e-4c65-9441-eda9930ccc82, SVMERGE126, PF02931): the junction shifts the reading frame
- ARSE::ARSD (KIRP-US::1db41963-a520-47f0-828c-ed5c626507b1, SVMERGE68, PF00884): the junction shifts the reading frame
- LNPEP::ERAP2 (GBM-US::713190ed-c6c1-4695-814b-85ca9b95e6a0, SVMERGE14, PF01433): ERAP2 3' break keeps only 7 nt before the exon 5 splice acceptor (-20..-1), inside the polypyrimidine tract / branch region; whether the joined sequence restores it is unresolved
- LNPEP::ERAP2 (GBM-US::713190ed-c6c1-4695-814b-85ca9b95e6a0, SVMERGE14, PF11838): ERAP2 3' break keeps only 7 nt before the exon 5 splice acceptor (-20..-1), inside the polypyrimidine tract / branch region; whether the joined sequence restores it is unresolved
- SERPINB11::SERPINB12 (GBM-US::bf339349-062f-4ea9-a0b2-d87d3a21099e, SVMERGE57, PF00079): the junction shifts the reading frame
- GPC6::GPC5 (UCEC-US::c88e3901-f3ee-436a-ba80-143c8eab7d69, SVMERGE14, PF01153): the junction shifts the reading frame
- PLIN5::PLIN4 (OV-US::9fb1ba57-2007-4477-b000-2d36f163efd2, SVMERGE308, PF03036): the junction shifts the reading frame

Named pilot cases without a committed scored sequence (not_assessed): GABPA::ERG, HCK::LYN.

No default PCAWG scored records were excluded by selection.
