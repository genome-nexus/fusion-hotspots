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
- `selection_reason` — `shortlist` takes precedence over `named_case`. Other rows
  use `explicit_id` or `filter` according to how they were selected. Parent controls
  inherit the reason from their chimera.
- `cohorts` — Semicolon-delimited cohorts supporting the source chimera.
- `n_samples` — Distinct supporting biological samples, deduplicated across matching TARGET call
  sets.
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
- `pilot_indel_residues` — Signed indel estimate from the screen (positive for insertion or
  duplication, negative for deletion). This estimate can differ from the scorer alignment.
- `parent_5p_id`, `parent_3p_id` — FASTA record IDs for the two matched parent controls.
- `tier` — Committed heuristic sequence tier for the chimera.
- `key_annotation_status_5p`, `key_annotation_status_3p`, `key_features_assessed` — Per-parent
  annotation lookup status and whether both parents were assessed.
- `key_retained`, `key_conserved`, `key_swapped`, `key_altered`, `key_unresolved`, `key_lost` —
  Counts of UniProt features in each scorer outcome.
- `schema_E_5p`, `schema_E_3p` — SCHEMA-style broken-contact counts relative to the individual
  parents.
- `paralog_sequence_flag_counts` — Pilot paralog-sequence explainability flag.
- `genomic_similarity_flag_counts` — Pilot genomic similarity near the breakpoint flag.
- `breakpoint_repeat_flag_counts` — Pilot breakpoint repeat flag.
- `sample_burden_flag_counts` — Pilot donor or sample burden of paralog calls flag.
- `read_evidence_flag_counts` — Pilot read evidence flag.
- `normal_recurrence_flag_counts` — Pilot normal-sample recurrence flag.

Flag columns carry the scorer's comma-delimited status counts across observations,
including any `not_assessed` counts. A `not_applicable` status is untested.
`not_assessed` denotes missing data or failed lookups. `n/a` marks fields that do
not apply to parent controls. Cohort, support and gene fields on parent rows describe the source
fusion's evidence.

## Input coverage

PCAWG TCGA DNA inputs unavailable (not_assessed; missing chimera_records.json.gz, domain_function_metrics.tsv.gz). Named DNA cases omitted: ABCA6::ABCA10, AKR1C2::AKR1C3, GNA14::GNAQ, KIAA1919::SLC16A10, MAP3K3::STRADA.

Named pilot cases without a committed scored sequence (not_assessed): GABPA::ERG, HCK::LYN.
