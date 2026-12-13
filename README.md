# cripep

Phase 0 is complete and frozen at the `phase-0-frozen` tag. The original
36-candidate input and evidence audit are the historical record of this phase.
Phase 1 begins with the 35-candidate set for cross-species conservation.

## Phase 0 peptide coordinates

Run with Python 3.11 and a local FASTA for the parent proteins. The proposed
benchmark sequences in `data/benchmark_peptides.csv` come from the
`BENCHMARK_RECORDS` table in `promp3 va chahar va jambandi.docx`. Its audit and
mechanism labels are provisional.

```sh
python3.11 scripts/map_peptide_positions.py \
  --peptides data/benchmark_peptides.csv \
  --fasta /path/to/parent_proteins.fasta \
  --output peptide_coordinates.csv
```

Use `--peptides '/path/to/cryptide_36_comparison_FA (1).csv'` to run directly on
the original Persian CSV. Its `کد`, `UniProt accession ثبت‌شده`, and
`توالی ثبت‌شده در فایل` columns correspond to `pep_id`, `uniprot_id`, and
`seq_ref` in the English input. The FASTA accepts
UniProt headers such as `>sp|P30279|CCND2_HUMAN` or plain accessions such as
`>P30279`, plus isoform accessions such as `>P30279-2`. A canonical accession in
the CSV searches that sequence and any of its isoforms supplied in the FASTA.
An explicit isoform accession searches that isoform.

The output preserves the input columns and adds the matched accession, peptide
length, and 1-based inclusive coordinates relative to the matched FASTA record.
`unique_match` and `multiple_matches` are based on the FASTA provided. Each
occurrence gets its own row, including overlapping matches. `no_match` means the
FASTA has a candidate parent or isoform without an exact match. `parent_missing`
means it has neither. Matching is exact and distinguishes leucine from
isoleucine.

### Alternative isoform matches

```sh
python3.11 scripts/map_peptide_positions.py \
  --peptides data/benchmark_peptides.csv \
  --fasta data/parent_proteins.fasta \
  --isoforms-only --output peptide_isoform_matches.csv
```

`checked_isoforms` lists the alternative accessions searched, separated by `|`.
`no_match` means the checked isoforms lack an exact sequence match.
`no_isoform_in_fasta` means the parent is present but its alternative isoforms
are absent from the reference FASTA. The same option works with the Persian CSV.

### BLASTP-short follow-up for the five unmatched peptides

With NCBI BLAST+ available locally, run:

```sh
python3.11 scripts/blastp_short_windows.py --min-window 5 --word-sizes 2 3
```

The default query set is CP20, CP21, CP22, CP23, and CP28. The script searches
each complete peptide and every overlapping window from five residues to one
shorter than the complete peptide. Use `--min-window` and `--max-window` to
change the partial windows and `--blastp /path/to/blastp` if BLAST+ is outside
your `PATH`.

The results are written to `blastp_short_windows.tsv`. `query_kind=full`
identifies whole-peptide searches, and `full_peptide_exact=yes` requires an
ungapped exact match of the entire peptide. Window hits are exploratory and
are neither independent replicates nor evidence that a peptide occurs in a
cell. The default FASTA contains the 21 pilot parents and 10 alternative
isoforms. Use `--fasta` to select a different local reference.

### Whole human reference proteome and rodent orthology

Read the [Materials and Methods and Results](docs/human-proteome-methods-results.md)
for the manuscript draft and the evidence supporting its reported counts.
The [representative alignments](results/human_proteome_all36/alignment_views/representative_alignments.tsv)
include cases illustrated in the [exact-match figure](results/human_proteome_all36/alignment_views/exact_alignments.png)
and the [partial-match figure](results/human_proteome_all36/alignment_views/partial_alignments.png).
The CP24 parent alignment shown in the exact-match figure uses the local parent
panel at an E-value cutoff of 20,000. The table identifies the search scope and
FASTA checksum for every row.

Use the same reference for both sequence searches. The results in
`results/human_proteome_all36/` use UniProtKB release `2026_04`. The current
UniProt endpoint changes releases over time. Check the release header and FASTA
checksum against `run_reference.txt` when reproducing that run.

```zsh
# 1. Download the reference and record the release headers.
work_dir=$(mktemp -d)
curl --fail --silent --show-error --get 'https://rest.uniprot.org/uniprotkb/stream' \
  --data-urlencode 'query=proteome:UP000005640 AND organism_id:9606' \
  --data 'format=fasta' --data 'includeIsoform=true' --data 'compressed=true' \
  --dump-header "$work_dir/uniprot_headers.txt" \
  --output "$work_dir/human_reference.fasta.gz"
gzip -t "$work_dir/human_reference.fasta.gz" && \
  gzip -dc "$work_dir/human_reference.fasta.gz" > "$work_dir/human_reference.fasta"
shasum -a 256 "$work_dir/human_reference.fasta"

# 2. Find every full-length exact placement, including alternate parent genes.
python3.11 -B scripts/scan_human_proteome_exact.py \
  --peptides data/benchmark_peptides.csv --fasta "$work_dir/human_reference.fasta" \
  --output "$work_dir/all_36_exact_hits.tsv"

# 3. Run BLASTP-short with the 36 full-length queries and both word sizes.
python3.11 -B scripts/blastp_short_windows.py \
  --fasta "$work_dir/human_reference.fasta" --ids CP{01..36} \
  --min-window 29 --word-sizes 2 3 --evalue 100 --output "$work_dir/all_36_blastp_short.tsv"

# Optional sensitivity check for the two four-residue peptides.
python3.11 -B scripts/blastp_short_windows.py \
  --fasta "$work_dir/human_reference.fasta" --ids CP24 CP34 \
  --min-window 29 --word-sizes 2 3 --evalue 20000 --output "$work_dir/four_residue_sensitivity.tsv"

# 4. Verify the known and proposed rodent parents against NCBI orthology groups.
python3.11 -B scripts/check_rodent_orthologs.py \
  --peptides data/benchmark_peptides.csv --human-fasta "$work_dir/human_reference.fasta" \
  --uniprot-release 2026_04 --output "$work_dir/rodent_orthologs.tsv"

# 5. Produce one summary row per peptide, keeping exact and BLAST fields separate.
python3.11 -B scripts/summarize_proteome_scan.py \
  --exact "$work_dir/all_36_exact_hits.tsv" --blast "$work_dir/all_36_blastp_short.tsv" \
  --output "$work_dir/all_36_summary.tsv"
```

Step 3 requires the local `blastp` executable. Use `--blastp /path/to/blastp`
when it is outside `PATH`. `--min-window 29` selects the full-length queries only
for this benchmark. Use `--min-window 5` to include all overlapping windows down
to five residues. Step 4 uses the live NCBI Datasets orthology group and the
rodent UniProtKB release named on the command line. Coordinates are 1-based and
inclusive. Exact placements report the amino acid backbone without testing
modifications, cleavage, or intracellular detection. Gene labels are the FASTA
annotations for the records that contain each sequence.

## Phase 1 cross-species conservation

Use [conservation_targets.csv](data/conservation_targets.csv) for the next phase.
It carries forward 35 candidates, including 31 exact human canonical anchors
and four exact rat anchors for CP20, CP21, CP22, and CP28. The rat DBI sequence
anchors CP22, which also has an exact mouse DBI placement in the Phase 0 report.
CP23 was excluded because the reported peptide does not map exactly to its
proposed rodent parent. The 36-row discovery and audit files document that decision.

Start from curated orthologs of the **full parent protein** and retain one
representative sequence per species for the primary comparison. Use the anchor
accession listed in the active set as the first token of its aligned FASTA
header. Record the orthology resource, release, species, transcript selection,
and alignment software and parameters when preparing each alignment. Record
missing orthologs and poorly aligned intervals separately. Searches for a short
peptide string across unrelated proteins can be reported separately as motif
occurrences. Analyze the human and rat anchors with their species labeled.

```zsh
python3.11 -B scripts/score_peptide_conservation.py \
  --targets data/conservation_targets.csv \
  --alignment /path/to/one_parent_ortholog_alignment.fasta \
  --reference P30279 --min-coverage 0.8 --output P30279_conservation.tsv
```

The output reports one row per peptide and ortholog record. Identity is the
fraction of observed anchor positions with identical residues. An internal gap
bounded by known residues counts as a deletion. Terminal gaps and ambiguous
residues reduce coverage. Reference-gap columns are omitted from scoring. The
script scores a window or flank only if its coverage meets the threshold. It
compares peptide identity with the mean identity of the available, immediately
adjacent, nonoverlapping flanks of the same length. At protein termini, only a
full-length flank is used. Report sampling and clade-level summaries before
making a cross-species claim. Conservation of a region embedded in a protein is
sequence evidence for that region. Evidence of equivalent peptide release,
function, or peptide-specific selection requires additional tests.
