#!/usr/bin/env python3
"""Find every exact placement of the benchmark peptides in a human FASTA."""

import argparse
import csv
import re
from collections import Counter
from pathlib import Path


INPUT_FIELDS = ("pep_id", "name", "gene", "uniprot_id", "seq_ref")
HIT_FIELDS = (
    *INPUT_FIELDS, "match_scope", "matched_accession", "matched_gene",
    "uniprot_section", "start_1idx", "end_1idx", "fasta_header",
)
SCOPES = (
    "recorded_accession", "recorded_isoform", "same_gene_other_accession",
    "different_gene", "gene_unannotated",
)


def read_peptides(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        if not set(INPUT_FIELDS).issubset(reader.fieldnames or []):
            raise ValueError(f"Expected peptide columns: {', '.join(INPUT_FIELDS)}")
        peptides = {}
        for row in reader:
            values = {field: (row[field] or "").strip() for field in INPUT_FIELDS}
            peptide_id = values["pep_id"]
            values["seq_ref"] = values["seq_ref"].upper()
            if (not all(values.values()) or peptide_id in peptides
                    or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", values["seq_ref"])):
                raise ValueError(f"Invalid or duplicate peptide on line {reader.line_num}")
            peptides[peptide_id] = values
        if not peptides:
            raise ValueError("The peptide table is empty")
    return peptides


def fasta_records(path):
    with path.open(encoding="ascii") as handle:
        header, fragments = "", []
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    yield header, "".join(fragments)
                header, fragments = line[1:], []
            elif line:
                if not header:
                    raise ValueError("FASTA sequence before a header")
                fragments.append(line)
        if header:
            yield header, "".join(fragments)


def match_scope(peptide, accession, gene):
    if accession == peptide["uniprot_id"]:
        return "recorded_accession"
    if accession.split("-")[0] == peptide["uniprot_id"]:
        return "recorded_isoform"
    if not gene:
        return "gene_unannotated"
    if gene.casefold() == peptide["gene"].casefold():
        return "same_gene_other_accession"
    return "different_gene"


def scan(peptides, fasta):
    hits = []
    seen = set()
    for header, sequence in fasta_records(fasta):
        identity = re.match(r"(sp|tr)\|([^| ]+)\|\S+ ", header)
        if identity is None or not sequence or not re.search(r"\bOX=9606(?:\s|$)", header):
            raise ValueError(f"Expected a nonempty human UniProtKB record: {header}")
        section, accession = identity.groups()
        if accession in seen:
            raise ValueError(f"Duplicate FASTA accession: {accession}")
        seen.add(accession)
        gene_match = re.search(r"\bGN=(\S+)", header)
        gene = gene_match[1] if gene_match else ""
        for peptide in peptides.values():
            motif = peptide["seq_ref"]
            offset = sequence.find(motif)
            while offset != -1:
                hits.append(dict(peptide, match_scope=match_scope(peptide, accession, gene),
                                 matched_accession=accession, matched_gene=gene,
                                 uniprot_section=section, start_1idx=offset + 1,
                                 end_1idx=offset + len(motif), fasta_header=header))
                offset = sequence.find(motif, offset + 1)
    if not seen:
        raise ValueError("The FASTA is empty")
    return hits, len(seen)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peptides", required=True, type=Path, help="Benchmark CSV")
    parser.add_argument("--fasta", required=True, type=Path, help="Human UniProtKB FASTA")
    parser.add_argument("--output", required=True, type=Path, help="TSV of exact placements")
    args = parser.parse_args()
    try:
        peptides = read_peptides(args.peptides)
        hits, n_records = scan(peptides, args.fasta)
        order = {peptide_id: index for index, peptide_id in enumerate(peptides)}
        hits.sort(key=lambda hit: (order[hit["pep_id"]], SCOPES.index(hit["match_scope"]),
                                   hit["matched_accession"], hit["start_1idx"]))
        counts = Counter(hit["pep_id"] for hit in hits)
        with args.output.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=HIT_FIELDS, delimiter="\t")
            writer.writeheader()
            writer.writerows(hits)
            for peptide_id, peptide in peptides.items():
                if not counts[peptide_id]:
                    writer.writerow(dict(peptide, match_scope="no_exact_match"))
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")
    print(f"Scanned {n_records:,} reference records; {len(counts)} of {len(peptides)} peptides had "
          f"at least one exact placement ({len(hits):,} placements).")


if __name__ == "__main__":
    main()
