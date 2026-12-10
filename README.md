# cripep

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
