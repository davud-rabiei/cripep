#!/usr/bin/env python3
"""Verify NCBI rodent-human ortholog groups and map the peptide interval."""

import argparse
import csv
import json
from contextlib import closing
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

from scan_human_proteome_exact import fasta_records, read_peptides


# CP23 tests a proposed parent because the reported sequence does not match mouse PPIA.
CASES = (
    ("CP20", "10116", "P10818", "1337", "reported_parent"),
    ("CP21", "10116", "P11030", "1622", "reported_parent"),
    ("CP22", "10116", "P11030", "1622", "reported_parent"),
    ("CP22", "10090", "P31786", "1622", "reported_parent"),
    ("CP23", "10090", "P17742", "5478", "proposed_parent"),
    ("CP28", "10116", "P31044", "5037", "reported_parent"),
)
FIELDS = (
    "peptide_id", "peptide_sequence", "rodent_parent_role", "rodent_taxid",
    "rodent_gene", "rodent_gene_id", "rodent_accession", "human_gene",
    "human_gene_id", "human_accession", "ncbi_ortholog_group", "rodent_start_1idx",
    "rodent_end_1idx", "human_start_1idx", "human_end_1idx", "human_aligned_segment",
    "identical_residues", "alignment_columns", "sequence_status", "uniprot_release",
    "ncbi_orthology_url", "uniprot_rodent_url",
)
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id"
UNIPROT = "https://rest.uniprot.org/uniprotkb"


def global_alignment(first, second):
    """Needleman-Wunsch with match +2, mismatch -1 and linear gap -3."""
    gap = -3
    score = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    trace = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    for i in range(1, len(first) + 1):
        score[i][0], trace[i][0] = i * gap, 1
    for j in range(1, len(second) + 1):
        score[0][j], trace[0][j] = j * gap, 2
    for i, a in enumerate(first, 1):
        for j, b in enumerate(second, 1):
            candidates = (score[i - 1][j - 1] + (2 if a == b else -1),
                          score[i - 1][j] + gap, score[i][j - 1] + gap)
            score[i][j] = max(candidates)
            trace[i][j] = candidates.index(score[i][j])
    i, j = len(first), len(second)
    a_aligned, b_aligned = [], []
    while i or j:
        step = trace[i][j]
        a_aligned.append("-" if step == 2 else first[i - 1])
        b_aligned.append("-" if step == 1 else second[j - 1])
        i -= step != 2
        j -= step != 1
    return "".join(reversed(a_aligned)), "".join(reversed(b_aligned))


def project_interval(rodent, human, start, end):
    aligned_rodent, aligned_human = global_alignment(rodent, human)
    occupied = [index for index, residue in enumerate(aligned_rodent) if residue != "-"]
    left, right = occupied[start], occupied[end - 1] + 1
    source, target = aligned_rodent[left:right], aligned_human[left:right]
    human_start = left - aligned_human[:left].count("-")
    human_length = len(target.replace("-", ""))
    identity = sum(a == b and a != "-" for a, b in zip(source, target))
    status = "conserved_exact" if source == target and "-" not in source else "ortholog_segment_differs"
    return (human_start + 1 if human_length else "", human_start + human_length if human_length else "",
            target, identity, len(source), status)


def group_report(human_gene_id):
    query = urlencode([("taxon_filter", taxid) for taxid in ("9606", "10116", "10090")])
    url = f"{DATASETS}/{human_gene_id}/orthologs?{query}"
    with urlopen(url, timeout=30) as reply:
        records = json.load(reply)["reports"]
    return url, [record["gene"] for record in records]


def find_gene(records, accession, taxid, human_gene_id):
    candidates = [gene for gene in records if str(gene["tax_id"]) == taxid
                  and accession in gene.get("swiss_prot_accessions", [])
                  and any(str(group["id"]) == human_gene_id and group["method"] == "NCBI Ortholog"
                          for group in gene.get("gene_groups", []))]
    if len(candidates) != 1:
        raise ValueError(f"Expected a unique NCBI ortholog assignment for {accession}")
    return candidates[0]


def rodent_reference(accessions, release):
    query = urlencode({"query": " OR ".join(f"accession:{acc}" for acc in sorted(accessions)),
                       "format": "fasta", "size": 50})
    url = f"{UNIPROT}/search?{query}"
    with urlopen(url, timeout=30) as reply:
        if reply.headers.get("X-UniProt-Release") != release:
            raise ValueError("The rodent UniProtKB release differs from --uniprot-release")
        records = reply.read().decode("ascii")
    proteins = {}
    for entry in records.split(">")[1:]:
        header, *sequence = entry.splitlines()
        accession = header.split()[0].split("|")[1]
        proteins[accession] = "".join(sequence)
    if set(proteins) != set(accessions):
        raise ValueError("UniProtKB did not return precisely the requested rodent accessions")
    return url, proteins


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peptides", required=True, type=Path)
    parser.add_argument("--human-fasta", required=True, type=Path)
    parser.add_argument("--uniprot-release", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    peptides = read_peptides(args.peptides)
    human_accessions = {peptides[code]["uniprot_id"] for code, *_ in CASES}
    human = {}
    with closing(fasta_records(args.human_fasta)) as records:
        for header, sequence in records:
            accession = header.split()[0].split("|")[1]
            if accession in human_accessions:
                human[accession] = sequence
                if human_accessions == human.keys():
                    break
    if human_accessions != human.keys():
        raise ValueError("The human FASTA is missing an expected ortholog accession")
    rodent_url, rodents = rodent_reference({case[2] for case in CASES}, args.uniprot_release)
    orthologs = {gene_id: group_report(gene_id) for gene_id in dict.fromkeys(case[3] for case in CASES)}

    rows = []
    for code, taxid, accession, gene_id, parent_role in CASES:
        peptide = peptides[code]
        motif, target = peptide["seq_ref"], peptide["uniprot_id"]
        ncbi_url, records = orthologs[gene_id]
        source_gene = find_gene(records, accession, taxid, gene_id)
        target_gene = find_gene(records, target, "9606", gene_id)
        site = rodents[accession].find(motif)
        projection = ["", "", "", "", "", "rodent_peptide_not_exact_parent_unresolved"]
        if site >= 0:
            if rodents[accession].find(motif, site + 1) != -1:
                raise ValueError(f"Multiple exact locations on the rodent parent for {code}")
            projection = project_interval(rodents[accession], human[target], site, site + len(motif))
        rows.append((code, motif, parent_role, taxid, source_gene["symbol"], source_gene["gene_id"],
                     accession, target_gene["symbol"], target_gene["gene_id"], target, gene_id,
                     site + 1 if site >= 0 else "", site + len(motif) if site >= 0 else "",
                     *projection, args.uniprot_release, ncbi_url, rodent_url))
    with args.output.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(FIELDS)
        writer.writerows(rows)
    print(f"Verified {len(rows)} rodent-human gene pairs in NCBI ortholog groups.")


if __name__ == "__main__":
    main()
