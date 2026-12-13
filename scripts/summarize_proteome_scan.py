#!/usr/bin/env python3
"""Summarize exact sequence placements and full-query BLASTP evidence separately."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from scan_human_proteome_exact import INPUT_FIELDS, SCOPES


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact", required=True, type=Path)
    parser.add_argument("--blast", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    exact = defaultdict(list)
    for row in read_tsv(args.exact):
        exact[row["pep_id"]].append(row)
    blast = defaultdict(list)
    for row in read_tsv(args.blast):
        if row["query_kind"] == "full":
            blast[row["peptide_id"]].append(row)
    if not exact or exact.keys() != blast.keys():
        raise ValueError("Exact and full-query BLAST reports must cover the same peptide IDs")

    rows = []
    for peptide_id, placements in exact.items():
        counts = Counter(row["match_scope"] for row in placements)
        exact_total = sum(counts[scope] for scope in SCOPES)
        query_rows = blast[peptide_id]
        hit_rows = [row for row in query_rows if row["hit_status"] == "hit"]
        seeds_exact = {row["word_size"] for row in hit_rows if row["full_peptide_exact"] == "yes"}
        if seeds_exact and not exact_total:
            raise ValueError(f"BLAST reports an exact placement missing from the exact scan: {peptide_id}")
        other_genes = {row["matched_gene"] for row in placements if row["match_scope"] == "different_gene"}
        accessions = {row["matched_accession"] for row in placements if row["matched_accession"]}
        best_evalue = min((row["evalue"] for row in hit_rows), key=float, default="")
        rows.append([*(placements[0][field] for field in INPUT_FIELDS), exact_total, len(accessions),
                     *(counts[scope] for scope in SCOPES), len(other_genes), "|".join(sorted(other_genes)),
                     "|".join(sorted(seeds_exact, key=int)), best_evalue])

    with args.output.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([*INPUT_FIELDS, "exact_placements", "exact_accessions",
                         *(f"{scope}_placements" for scope in SCOPES),
                         "other_annotated_gene_count", "other_annotated_genes",
                         "blast_exact_word_sizes", "blast_best_full_query_evalue"])
        writer.writerows(rows)
    print(f"Summarized {len(rows)} peptides.")


if __name__ == "__main__":
    main()
