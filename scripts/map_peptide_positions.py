#!/usr/bin/env python3
"""Map peptide sequences to canonical proteins and isoforms in a local FASTA."""

import argparse
import csv
import re
from pathlib import Path


PEPTIDE_COLUMNS = ("pep_id", "uniprot_id", "seq_ref")
PERSIAN_PEPTIDE_COLUMNS = (
    "کد",
    "UniProt accession ثبت‌شده",
    "توالی ثبت‌شده در فایل",
)
MAPPING_COLUMNS = (
    "match_status",
    "matched_accession",
    "start_1idx",
    "end_1idx",
    "length_aa",
)
PEPTIDE_RESIDUES = re.compile(r"[ACDEFGHIKLMNPQRSTVWYOU]+")
PROTEIN_RESIDUES = re.compile(r"[ACDEFGHIKLMNPQRSTVWYOUBJXZ]+")
ISOFORM_ACCESSION = re.compile(r"(.+)-[0-9]+")
CHECKED_ISOFORMS_COLUMN = "checked_isoforms"


def read_fasta(path):
    proteins = {}
    accession, fragments = None, []

    def save_record():
        sequence = "".join(fragments).upper()
        if not PROTEIN_RESIDUES.fullmatch(sequence):
            raise ValueError(f"{path}: invalid or empty sequence for {accession}")
        proteins[accession] = sequence

    with path.open(encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if accession is not None:
                    save_record()
                tokens = line[1:].split()
                if not tokens:
                    raise ValueError(f"{path}:{line_number}: missing FASTA identifier")
                parts = tokens[0].split("|")
                accession = parts[1] if parts[0] in {"sp", "tr"} and len(parts) == 3 else tokens[0]
                accession = accession.upper()
                if not accession or accession in proteins:
                    raise ValueError(f"{path}:{line_number}: empty or duplicate accession {accession!r}")
                fragments = []
            elif accession is None:
                raise ValueError(f"{path}:{line_number}: sequence precedes FASTA header")
            else:
                fragments.append(line)
    if accession is None:
        raise ValueError(f"{path}: no FASTA records")
    save_record()
    return proteins


def map_peptides(peptide_path, proteins, *, isoforms_only=False):
    isoforms = {}
    for accession in sorted(proteins):
        match = ISOFORM_ACCESSION.fullmatch(accession)
        if match:
            isoforms.setdefault(match[1], []).append(accession)

    mapping_columns = list(MAPPING_COLUMNS)
    if isoforms_only:
        mapping_columns.append(CHECKED_ISOFORMS_COLUMN)

    output = []
    with peptide_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        fields = reader.fieldnames or []
        if set(PEPTIDE_COLUMNS).issubset(fields):
            input_columns = PEPTIDE_COLUMNS
        elif set(PERSIAN_PEPTIDE_COLUMNS).issubset(fields):
            input_columns = PERSIAN_PEPTIDE_COLUMNS
        else:
            raise ValueError(
                f"{peptide_path}: expected columns {', '.join(PEPTIDE_COLUMNS)} "
                f"or {', '.join(PERSIAN_PEPTIDE_COLUMNS)}"
            )
        if len(set(fields)) != len(fields) or set(fields).intersection(mapping_columns):
            raise ValueError(f"{peptide_path}: duplicate or reserved column names")

        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{peptide_path}:{reader.line_num}: wrong number of columns")
            peptide_id, parent, peptide = (row[field].strip() for field in input_columns)
            parent, peptide = parent.upper(), peptide.upper()
            if not peptide_id or not parent or not PEPTIDE_RESIDUES.fullmatch(peptide):
                raise ValueError(f"{peptide_path}:{reader.line_num}: invalid peptide ID, accession, or sequence")

            candidates = ([parent] if parent in proteins else []) + isoforms.get(parent, [])
            if isoforms_only:
                candidates = [accession for accession in candidates if ISOFORM_ACCESSION.fullmatch(accession)]
                row[CHECKED_ISOFORMS_COLUMN] = "|".join(candidates)
            matches = []
            for accession in candidates:
                sequence = proteins[accession]
                index = sequence.find(peptide)
                while index != -1:
                    matches.append((accession, index + 1, index + len(peptide)))
                    index = sequence.find(peptide, index + 1)

            row["length_aa"] = len(peptide)
            if matches:
                row["match_status"] = "unique_match" if len(matches) == 1 else "multiple_matches"
                for accession, start, end in matches:
                    output.append(dict(row, matched_accession=accession, start_1idx=start, end_1idx=end))
            else:
                if candidates:
                    row["match_status"] = "no_match"
                elif isoforms_only and parent in proteins:
                    row["match_status"] = "no_isoform_in_fasta"
                else:
                    row["match_status"] = "parent_missing"
                output.append(row)

    return fields + mapping_columns, output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peptides", required=True, type=Path, help="Input peptide CSV")
    parser.add_argument("--fasta", required=True, type=Path, help="Local parent protein FASTA")
    parser.add_argument("--output", required=True, type=Path, help="Output coordinate CSV")
    parser.add_argument("--isoforms-only", action="store_true", help="Search only alternative isoform records")
    args = parser.parse_args()

    try:
        if args.output.resolve() in {args.peptides.resolve(), args.fasta.resolve()}:
            raise ValueError("output must be separate from both inputs")
        fields, rows = map_peptides(args.peptides, read_fasta(args.fasta), isoforms_only=args.isoforms_only)
        with args.output.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
