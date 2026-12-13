#!/usr/bin/env python3
"""Score a peptide and its flanks in a curated full-protein ortholog alignment."""

import argparse
import csv
import hashlib
import re
from pathlib import Path


RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWYOU")
FIELDS = (
    "pep_id", "reference_accession", "reference_taxid", "ortholog_id",
    "window_start_1idx", "window_end_1idx", "ortholog_window",
    "window_coverage", "window_identity", "left_flank_identity",
    "right_flank_identity", "mean_available_flank_identity", "window_minus_flank_identity",
    "alignment_sha256", "minimum_coverage",
)


def read_alignment(path):
    entries = {}
    identifier = None
    with path.open(encoding="utf-8-sig") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                names = line[1:].split()
                if not names or names[0] in entries:
                    raise ValueError(f"Empty or duplicate FASTA identifier in {path}")
                identifier = names[0]
                entries[identifier] = []
            elif line:
                if identifier is None:
                    raise ValueError(f"Sequence before FASTA header in {path}")
                entries[identifier].append(line.upper())
    aligned = {key: "".join(blocks) for key, blocks in entries.items()}
    if not aligned or len({len(seq) for seq in aligned.values()}) != 1:
        raise ValueError(f"Expected equal-length aligned FASTA records in {path}")
    if any(not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYOUBJXZ?\-]+", seq) for seq in aligned.values()):
        raise ValueError(f"Empty or invalid aligned sequence in {path}")
    return aligned


def compare_window(reference, ortholog, columns, first, last, min_coverage):
    if not columns:
        return "", None, None
    observed = [i for i in columns if ortholog[i] in RESIDUES or
                (ortholog[i] == "-" and first < i < last)]
    coverage = len(observed) / len(columns)
    identity = None
    if observed and coverage >= min_coverage:
        identity = sum(reference[i] == ortholog[i] for i in observed) / len(observed)
    return "".join(ortholog[i] for i in columns), coverage, identity


def score_target(target, aligned, digest, min_coverage):
    accession = target["reference_accession"]
    if accession not in aligned:
        raise ValueError(f"Missing reference FASTA identifier {accession}")
    reference = aligned[accession]
    positions = [i for i, residue in enumerate(reference) if residue != "-"]
    first_1idx = int(target["reference_start_1idx"])
    end = int(target["reference_end_1idx"])
    if not 1 <= first_1idx <= end <= len(positions):
        raise ValueError(f"Invalid coordinates for {target['pep_id']}")
    start = first_1idx - 1
    window = positions[start:end]
    if "".join(reference[i] for i in window) != target["seq_ref"]:
        raise ValueError(f"Reference interval does not match the peptide {target['pep_id']}")
    length = len(window)
    left = positions[start - length:start] if start >= length else []
    right = positions[end:end + length] if len(positions) - end >= length else []

    for key, ortholog in aligned.items():
        if key == accession:
            continue
        known = [i for i, residue in enumerate(ortholog) if residue in RESIDUES]
        first, last = (known[0], known[-1]) if known else (-1, -1)
        segment, coverage, identity = compare_window(reference, ortholog, window, first, last, min_coverage)
        _, _, left_identity = compare_window(reference, ortholog, left, first, last, min_coverage)
        _, _, right_identity = compare_window(reference, ortholog, right, first, last, min_coverage)
        usable_flanks = [value for value in (left_identity, right_identity) if value is not None]
        flank_mean = sum(usable_flanks) / len(usable_flanks) if usable_flanks else None
        delta = identity - flank_mean if identity is not None and flank_mean is not None else None
        scores = [coverage, identity, left_identity, right_identity, flank_mean, delta]
        yield (target["pep_id"], accession, target["reference_taxid"], key,
               first_1idx, end, segment, *(f"{score:.6f}" if score is not None else "" for score in scores),
               digest, min_coverage)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=Path, required=True)
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--reference", required=True, help="Reference accession for this alignment")
    parser.add_argument("--min-coverage", type=float, default=0.8)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 0 < args.min_coverage <= 1:
        parser.error("--min-coverage must be in (0, 1]")
    try:
        with args.targets.open(encoding="utf-8-sig", newline="") as handle:
            targets = [row for row in csv.DictReader(handle, strict=True)
                       if row["reference_accession"] == args.reference]
        if not targets:
            raise ValueError(f"No active targets for {args.reference}")
        aligned = read_alignment(args.alignment)
        if len(aligned) < 2:
            raise ValueError("The alignment needs the reference and at least one ortholog")
        digest = hashlib.sha256(args.alignment.read_bytes()).hexdigest()
        rows = [row for target in targets for row in score_target(target, aligned, digest, args.min_coverage)]
        with args.output.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(FIELDS)
            writer.writerows(rows)
    except (OSError, ValueError, KeyError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")
    print(f"Scored {len(targets)} peptide windows against {len(aligned) - 1} ortholog records.")


if __name__ == "__main__":
    main()
