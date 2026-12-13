#!/usr/bin/env python3
"""Search full benchmark peptides and sliding windows with local BLASTP-short."""

import argparse
import csv
import hashlib
import math
import re
import shutil
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PEPTIDES = ("CP20", "CP21", "CP22", "CP23", "CP28")
BLAST_FIELDS = (
    "qseqid", "sseqid", "qstart", "qend", "sstart", "send", "length",
    "nident", "pident", "gaps", "evalue", "bitscore", "qseq", "sseq",
)
REPORT_FIELDS = (
    "peptide_id", "peptide_name", "recorded_parent", "peptide_length",
    "query_kind", "window_start_1idx", "window_end_1idx", "window_sequence",
    "word_size", "hit_status", "peptide_aligned_start_1idx",
    "peptide_aligned_end_1idx", "full_peptide_exact",
    *BLAST_FIELDS, "blast_version", "subject_fasta_sha256", "evalue_limit",
)


@dataclass(frozen=True)
class Query:
    peptide_id: str
    name: str
    parent: str
    peptide_length: int
    start: int
    sequence: str

    @property
    def end(self):
        return self.start + len(self.sequence) - 1

    @property
    def is_full(self):
        return len(self.sequence) == self.peptide_length


def build_queries(path, peptide_ids, min_window, max_window):
    required = {"pep_id", "name", "uniprot_id", "seq_ref"}
    peptides = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Expected columns: {', '.join(sorted(required))}")
        for row in reader:
            peptide_id = row["pep_id"]
            if peptide_id not in peptide_ids:
                continue
            peptide = (row["seq_ref"] or "").strip().upper()
            if peptide_id in peptides or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{3,29}", peptide):
                raise ValueError(f"Duplicate ID or invalid short peptide: {peptide_id}")
            peptides[peptide_id] = (row["name"], row["uniprot_id"], peptide)

    missing = set(peptide_ids).difference(peptides)
    if missing:
        raise ValueError(f"Missing peptide IDs: {', '.join(sorted(missing))}")

    queries = {}
    for peptide_id in peptide_ids:
        name, parent, peptide = peptides[peptide_id]
        length = len(peptide)
        last_partial = min(length - 1, max_window)
        sizes = [length, *range(min_window, last_partial + 1)]
        for size in sizes:
            for offset in range(length - size + 1):
                query = Query(peptide_id, name, parent, length, offset + 1, peptide[offset:offset + size])
                queries[f"win{len(queries) + 1:06d}"] = query
    return queries


def run_blast(executable, query_fasta, subject_fasta, word_size, evalue, hit_file):
    command = [
        executable, "-task", "blastp-short", "-query", str(query_fasta),
        "-subject", str(subject_fasta), "-word_size", str(word_size),
        "-matrix", "PAM30", "-gapopen", "9", "-gapextend", "1",
        "-comp_based_stats", "0", "-seg", "no", "-window_size", "0",
        "-evalue", str(evalue), "-outfmt", "6 " + " ".join(BLAST_FIELDS),
        "-out", str(hit_file),
    ]
    subprocess.run(command, check=True, capture_output=True, text=True)
    hits = defaultdict(list)
    with hit_file.open(newline="") as handle:
        for fields in csv.reader(handle, delimiter="\t"):
            if len(fields) != len(BLAST_FIELDS):
                raise ValueError("Unexpected column count in BLAST output")
            hit = dict(zip(BLAST_FIELDS, fields))
            hit["qseqid"] = hit["qseqid"].removeprefix("lcl|")
            hits[hit["qseqid"]].append(hit)
    return hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peptides", type=Path, default=PROJECT_ROOT / "data/benchmark_peptides.csv")
    parser.add_argument("--ids", nargs="+", default=DEFAULT_PEPTIDES)
    parser.add_argument("--fasta", type=Path, default=PROJECT_ROOT / "data/parent_proteins.fasta")
    parser.add_argument("--min-window", type=int, default=5)
    parser.add_argument("--max-window", type=int, default=29,
                        help="Maximum partial window length. Full peptides are always searched.")
    parser.add_argument("--word-sizes", type=int, nargs="+", choices=(2, 3), default=(2, 3))
    parser.add_argument("--evalue", type=float, default=20000)
    parser.add_argument("--blastp", default="blastp", help="BLAST+ executable or absolute path")
    parser.add_argument("--output", type=Path, default=Path("blastp_short_windows.tsv"))
    args = parser.parse_args()
    if not 3 <= args.min_window <= args.max_window <= 29:
        parser.error("Require 3 <= --min-window <= --max-window <= 29")
    if not math.isfinite(args.evalue) or args.evalue <= 0:
        parser.error("--evalue must be finite and positive")
    if args.output.exists():
        parser.error(f"Output already exists: {args.output}")
    executable = shutil.which(args.blastp)
    if executable is None:
        parser.error("BLAST+ blastp is required; pass its path with --blastp")

    ids = list(dict.fromkeys(args.ids))
    word_sizes = list(dict.fromkeys(args.word_sizes))
    try:
        queries = build_queries(args.peptides, ids, args.min_window, args.max_window)
        with args.fasta.open("rb") as handle:
            subject_hash = hashlib.file_digest(handle, "sha256").hexdigest()
        version = subprocess.run([executable, "-version"], check=True, capture_output=True,
                                 text=True).stdout.splitlines()[0].strip()

        with TemporaryDirectory(prefix="cripep-blastp-") as temp_dir:
            query_fasta = Path(temp_dir, "queries.fasta")
            query_fasta.write_text("".join(f">{key}\n{query.sequence}\n" for key, query in queries.items()),
                                   encoding="ascii")
            rows = []
            for word_size in word_sizes:
                hits = run_blast(executable, query_fasta, args.fasta, word_size, args.evalue,
                                 Path(temp_dir, "hits.tsv"))
                if unknown := hits.keys() - queries.keys():
                    raise ValueError(f"Unexpected BLAST query IDs: {', '.join(sorted(unknown))}")
                for key, query in queries.items():
                    for hit in hits.get(key, [{}]):
                        row = {
                            "peptide_id": query.peptide_id, "peptide_name": query.name,
                            "recorded_parent": query.parent, "peptide_length": query.peptide_length,
                            "query_kind": "full" if query.is_full else "window",
                            "window_start_1idx": query.start, "window_end_1idx": query.end,
                            "window_sequence": query.sequence, "word_size": word_size,
                            "qseqid": key, "hit_status": "hit" if hit else "no_hit",
                            "blast_version": version, "subject_fasta_sha256": subject_hash,
                            "evalue_limit": args.evalue,
                        }
                        if hit:
                            row.update(hit)
                            row["peptide_aligned_start_1idx"] = query.start + int(hit["qstart"]) - 1
                            row["peptide_aligned_end_1idx"] = query.start + int(hit["qend"]) - 1
                            row["full_peptide_exact"] = "yes" if (
                                query.is_full and hit["qseq"] == hit["sseq"] == query.sequence
                            ) else "no"
                        rows.append(row)
        with args.output.open("x", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=REPORT_FIELDS, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    except subprocess.CalledProcessError as error:
        parser.exit(1, f"BLAST failed: {(error.stderr or str(error)).strip()}\n")
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")
    print(f"Searched {len(queries)} queries at {len(word_sizes)} word sizes; wrote {len(rows)} rows to {args.output}")


if __name__ == "__main__":
    main()
