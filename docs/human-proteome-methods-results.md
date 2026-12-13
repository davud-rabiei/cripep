# Human proteome mapping and rodent orthology of the CriPep candidates

## Materials and Methods

### Peptide set and human reference proteome

The CriPep candidate set comprised 36 peptides assigned to 21 human parent protein accessions. For each candidate, we retained the peptide identifier, reported amino acid sequence, proposed parent gene and UniProtKB accession. We treated the parent assignment and literature evidence as separate fields. The sequence analysis used the amino acid backbone, with leucine and isoleucine treated as distinct residues. The human reference was UniProtKB proteome UP000005640 (taxonomy ID 9606), release 2026_04, retrieved with alternative isoforms included. The FASTA comprised 286,017 records, of which 42,545 were Swiss-Prot records and 243,472 were TrEMBL records. Software versions, the reference query and the SHA-256 checksum of the uncompressed FASTA are recorded with the results. [Candidate input](../data/benchmark_peptides.csv) · [UniProt reference proteome documentation](https://www.uniprot.org/help/proteome) · [Run record](../results/human_proteome_all36/run_reference.txt)

### Exact sequence search and BLASTP-short

We scanned every human reference sequence for each full-length peptide and retained every exact occurrence, including overlapping placements. Coordinates were recorded relative to each matched FASTA sequence using 1-based inclusive numbering. We classified placements by whether they occurred on the recorded accession, a named isoform of that accession, another accession annotated to the same gene, an accession annotated to a different gene, or a record without a gene symbol. Gene assignments in this comparison were taken from the FASTA headers. We used the exhaustive exact scan to determine whether a peptide sequence occurred in the reference. [Exact-search implementation](../scripts/scan_human_proteome_exact.py)

We also aligned all 36 full-length queries to the same FASTA using the `blastp-short` task in BLAST+ 2.17.0. We ran word sizes of 2 and 3 with PAM30, gap opening and extension costs of 9 and 1, and one-hit seeding. SEG filtering and composition-based statistics were disabled. The initial E-value reporting threshold was 100. We repeated the two four-residue queries at a threshold of 20,000 to assess the sensitivity of hit reporting. For the five candidates without an exact human occurrence, we separately searched every overlapping window from five residues to one residue shorter than the full sequence, as well as the full sequence, using both word sizes and an E-value threshold of 1. We used the BLAST alignments to describe sequence similarity and coverage. Window results were treated as exploratory because overlapping windows share residues and the two word-size settings search the same sequences. [BLAST+ reference](https://doi.org/10.1186/1471-2105-10-421) · [BLASTP-short options](https://www.ncbi.nlm.nih.gov/books/NBK279684/table/appendices.T.blastp_application_options/) · [BLAST implementation](../scripts/blastp_short_windows.py) · [Window-search settings](../results/human_proteome_blastp_short/reference_and_run.txt)

### Rodent-to-human orthology and evidence assessment

We used NCBI Datasets orthology groups to verify the gene relationships for the reported or proposed rodent parents of the five unmatched candidates. We cross-referenced taxonomy IDs and Swiss-Prot accessions to identify the relevant records. Where the peptide matched the rodent parent exactly, we projected its interval onto the canonical human protein using a global Needleman–Wunsch alignment of the full parent sequences. The alignment used scores of +2 for a match, −1 for a mismatch, and −3 per gap residue, with diagonal moves preferred in ties. For a proposed parent without an exact rodent placement, the projection was left unassigned. Literature evidence was recorded separately for detection of the native peptide, sample type and species, and functional testing of the reported sequence or a related form. [NCBI Datasets orthology documentation](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/how-tos/genes/download-ortholog-data-package/) · [Needleman and Wunsch, 1970](https://doi.org/10.1016/0022-2836(70)90057-4) · [Orthology implementation](../scripts/check_rodent_orthologs.py) · [Evidence audit](../gold_benchmark_36.csv)

## Results

### Sequence occurrence and ambiguity of parent assignment

Thirty-one of the 36 peptides had at least one full-length exact match in the human reference proteome. Each of those 31 matched its recorded human accession, producing 1,731 exact placements across all FASTA records. Nineteen peptides also matched a record annotated to at least one other gene. The four-residue peptides Ac-SDKP (CP24) and Cytochrophin-4 (CP34) yielded 1,047 and 226 placements, respectively. Their occurrence in many records limits inference of the parent gene from the peptide sequence alone. [Per-peptide summary](../results/human_proteome_all36/all_36_summary.tsv) · [Exact placements](../results/human_proteome_all36/all_36_exact_hits.tsv)

At the initial BLAST reporting threshold, 29 peptides yielded a full-length exact alignment. The two four-residue sequences yielded no BLAST hits at that threshold. Both yielded exact alignments when the threshold was relaxed, although the exhaustive scan remained the basis for counting placements. The five peptides without an exact match were CP20, CP21, CP22, CP23 and CP28. Searches of the full sequences and their overlapping windows found local similarities without recovery of any of the five complete sequences. [Full-query BLAST results](../results/human_proteome_all36/all_36_blastp_short.tsv) · [Four-residue sensitivity analysis](../results/human_proteome_all36/four_residue_sensitivity.tsv) · [Exploratory window alignments](../results/human_proteome_blastp_short/window_sweep.tsv)

### Rodent ortholog projections

Four unmatched peptides mapped exactly to their reported rodent parent sequences. In all four cases, the aligned region of the human ortholog differed from the rodent peptide. CP22 mapped to both rat and mouse DBI, with the same result for the aligned human interval. For CP23, the mouse *Ppia* and human *PPIA* genes belong to the same NCBI orthology group, but the reported peptide did not match the proposed mouse PPIA sequence. Its parent and corresponding human interval were therefore left unresolved. [Ortholog accessions and residue coordinates](../results/human_proteome_all36/rodent_orthologs.tsv)

| Candidate | Human ortholog protein | Human coordinates | Aligned human sequence | Identical residues |
| --- | --- | --- | --- | --- |
| CP20, FE3 | COX6A1 (P12074) | 25–40 | `SSGAHGEEGSARMWKT` | 14/16 |
| CP21, DBI_36_50 | DBI (P07108) | 36–50 | `TVGDINTERPGMLDF` | 11/15 |
| CP22, ODN | DBI (P07108) | 34–51 | `QATVGDINTERPGMLDFT` | 13/18 |
| CP28, HCNP | PEBP1 (P30086) | 2–12 | `PVDLSKWSGPL` | 6/11 |

### Evidence for detection in human samples

The literature audit found evidence for the exact peptide in human cell extracts for Pep5 and EL28 in HeLa cells, and VFD7 and VFD10 in HEK293 cells. These four peptides represented three recorded parent genes because VFD7 and VFD10 were both assigned to *FKBP1A*. PepH was reported in human postmortem brain tissue extracts without cell-resolved localization. Reference-sequence occurrence and rodent-to-human orthology establish different levels of sequence evidence. Evidence for the release, modification, intracellular detection and activity of a free peptide comes from separate measurements. [Evidence audit](../gold_benchmark_36.csv) · [Pep5 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4059116/) · [EL28 study](https://pubmed.ncbi.nlm.nih.gov/27523479/) · [FKBP12 peptide study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8834644/) · [PepH study](https://pubmed.ncbi.nlm.nih.gov/27321914/)
