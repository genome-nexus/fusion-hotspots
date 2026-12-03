# AlphaFold handoff

Use each FASTA record as an independent single-chain protein input. For each chimera,
predict its monomer and run both linked parent monomers with the same model version,
MSA and template policies, recycles, and seeds. In ColabFold, use the FASTA as a batch
of separate monomers with `colabfold_batch chimeras.fasta predictions`.
In AlphaFold, submit one single-protein job per record. Keep
the FASTA IDs in the result filenames. The sequences are the scorer windows,
including up to 30 residues of context on each side of the Pfam domain.

For ETS domains, the preferred follow-up is AlphaFold 3 with one protein chain and
a double-stranded DNA target. Choose a validated ETS binding site for the comparison
and use the same duplex and settings for the chimera and both parent complexes.
In the AF3 JSON, use the FASTA ID as the job name and the unmodified FASTA sequence
as protein chain A. For the duplex add two DNA entries, B and C, each written 5′
to 3′ and reverse-complementary to one another. Record both strands and the settings
with the results.
[AlphaFold 3 input format](https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md)

Compare fold and confidence around the junction and any indel with the parent
controls. A confident fold for a near-identical paralog chimera is weak evidence
for a genuine fusion, DNA binding, or preserved function.

## AlphaFold Server batches

Upload each `alphafold_server_day_XX.json` using the JSON upload control in the
[AlphaFold Server](https://alphafoldserver.com/) web UI, then submit the jobs.
Each file contains at most the configured jobs per day (default 30; maximum 100);
each job still consumes quota. Chimeras come first, followed by parent controls.
The [About page](https://alphafoldserver.com/about) and [EMBL-EBI training](https://www.ebi.ac.uk/training/online/courses/alphafold/alphafold-3-and-alphafold-server/alphafold-server-your-gateway-to-alphafold-3/)
say 30 jobs per day, while the [Guides page](https://alphafoldserver.com/faq) still
says 20. Use the in-product job counter as authoritative. The FAQ at the time of export
reports a midnight UK time reset; check the in-product counter.
Chimera and parent jobs may run on different days; a server model update between
submissions could compromise the matched-model comparison. Record model versions.

These batches contain monomers only. For ETS protein-DNA jobs
(chim_e37f8e6307348429, FLI1::ERG, PF00178), **DNA PLACEHOLDER: supply a validated
ETS binding site and its reverse complement**;
no DNA sequence is provided here. These additional jobs also consume quota.
The [Output Terms](https://alphafoldserver.com/output-terms) restrict outputs to
non-commercial use and prohibit their use to train structure-prediction models or
in docking or screening tools. Review the terms before use.

## Glossary

- **Pilot and screen** — The pilot is the initial survey of cancer fusion calls.
  The screen classifies whether the predicted fusion crosses a shared Pfam protein
  domain and can produce an in-frame chimeric sequence.
- **Scorer** — The sequence assessment compares the chimera and parents using
  Pfam HMMs, UniProt annotations, and available parent structural models.
- **Sequence tiers** — `likely_intact` indicates evidence for preserving the
  domain, `likely_broken` indicates evidence for disruption, `uncertain` indicates
  mixed or inconclusive evidence, and `not_assessed` indicates insufficient input
  for a tier. These are heuristic classifications.
- **Artefact flags** — These checks identify explanations such as paralog
  misalignment, repetitive breakpoints, or recurrence in normal samples.
  `pass` means the assessed check did not flag the observation, `flagged` means
  it did, and `not_assessed` means the check could not be evaluated.
- **SCHEMA-style contacts** — These counts estimate disrupted residue contacts
  by projecting contacts from each parent structure onto the aligned chimera.

## Manifest columns

Both manifests contain the same rows and string values. Each FASTA record has
one row. A parent control is linked to its own chimera even if its sequence also
appears in another triplet.

- `record_id` — Exact FASTA header. Parent IDs append a side suffix to the scorer record ID.
- `record_type` — `chimera`, `parent_5p`, or `parent_3p`.
- `source_record_id`, `source_run`, `sequence_id` — Committed scorer row ID, input dataset, and
  scorer sequence-group ID.
- `selection_reason` — `pcawg_dna_event` marks PCAWG DNA records; `shortlist` takes
  precedence over `named_case`. Other rows
  use `explicit_id` or `filter` according to how they were selected. Parent controls
  inherit the reason from their chimera.
- `cohorts` — Semicolon-delimited cohorts supporting the source chimera.
- `n_samples` — Distinct supporting samples (deduplicated across matching TARGET call sets)
  for pilot rows; PCAWG rows count donors.
- `max_split_reads_one_sample`, `total_split_reads_over_samples` — Maximum split reads in one
  sample and sum of per-sample maxima.
- `five_prime_gene`, `three_prime_gene` — Ordered genes of the source chimera, including on
  parent control rows.
- `five_prime_transcript`, `three_prime_transcript` — Transcript IDs used for the two
  parent translations. Each row carries both IDs.
- `uniprot_5p`, `uniprot_3p` — UniProt accessions from the scorer for the two parents.
- `pfam_family`, `hmm_name`, `hmm_accession` — Pfam family ID, HMM name, and versioned HMM
  accession.
- `junction_class` — Junction classification from the screen.
- `window_start` — 1-based start of the FASTA window in the full translated fusion
  or parent protein. Add `window_start - 1` to a FASTA-local index to map it back.
- `junction_index` — 1-based index in the exported FASTA of the last 5′ residue, including a
  hybrid codon residue when present.
- `inserted_ranges` — Inclusive 1-based ranges in the FASTA, separated by semicolons. `none`
  means the scorer alignment placed no junction insertion or duplication. An inserted range
  can start at the junction residue itself when that residue comes from a hybrid codon.
- `aligned_inserted_residues` — Number of inserted or duplicated residues the scorer
  places at the junction.
- `aligned_deleted_5p`, `aligned_deleted_3p` — Number of residues missing at the junction
  from each parent in the scorer alignment.
- `aligned_deleted_columns` — Number of missing columns at the junction in the scorer's parent
  alignment.
- `pilot_indel_residues` — Signed indel estimate from the relevant pilot or PCAWG DNA screen
  (positive for insertion or duplication, negative for deletion). This estimate can differ
  from the scorer alignment.
- `parent_5p_id`, `parent_3p_id` — FASTA record IDs for the two matched parent controls.
- `tier` — Committed heuristic sequence tier for the chimera.
- `key_annotation_status_5p`, `key_annotation_status_3p`, `key_features_assessed` — Per-parent
  annotation lookup status and whether both parents were assessed.
- `key_retained`, `key_conserved`, `key_swapped`, `key_altered`, `key_unresolved`, `key_lost` —
  Counts of UniProt features in each scorer outcome.
- `schema_E_5p`, `schema_E_3p` — SCHEMA-style broken-contact counts relative to the individual
  parents.
- `paralog_sequence_flag_counts` — paralog-sequence explainability flag.
- `genomic_similarity_flag_counts` — genomic similarity near the breakpoint flag.
- `breakpoint_repeat_flag_counts` — breakpoint repeat flag.
- `sample_burden_flag_counts` — donor or sample burden of paralog calls flag.
- `read_evidence_flag_counts` — read evidence flag.
- `normal_recurrence_flag_counts` — normal-sample recurrence flag.

Flag and indel fields derive from the relevant pilot or PCAWG DNA screen.
Flag columns carry the scorer's comma-delimited status counts across observations,
including any `not_assessed` counts. A `not_applicable` status is untested.
`not_assessed` denotes missing data or failed lookups. `n/a` marks fields that do
not apply to parent controls. Cohort, support and gene fields on parent rows describe the source
fusion's evidence.

This export uses 30 jobs per day and fixed seed 1 for every job. It contains 5 batch files with job counts: 30 / 30 / 30 / 30 / 12.

## Input coverage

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
