#!/usr/bin/env python3
"""
Write a minimal, deterministic alignment fixture for the regression tests.

Outputs a short random contig (FASTA) and a small set of paired-end reads taken
from it without errors. One pair is an exact copy of another under a different
read name, so duplicate marking has something to find.
"""

import argparse
import gzip
import random
from pathlib import Path

SEED = 42
CONTIG_NAME = "fixture_contig"
CONTIG_LENGTH = 1000
READ_LENGTH = 100
INSERT_LENGTH = 300
UNIQUE_PAIRS = 19
START_STEP = 35
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def build_contig(rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(CONTIG_LENGTH))


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def build_pairs(contig: str) -> list[tuple[str, str, str]]:
    """Return (name, forward_read, reverse_read) tuples in FR orientation."""
    starts = [index * START_STEP for index in range(UNIQUE_PAIRS)]
    named_starts = [(f"pair{index}", start) for index, start in enumerate(starts)]
    named_starts.append(("duplicate_of_pair0", starts[0]))

    pairs = []
    for name, start in named_starts:
        fragment = contig[start : start + INSERT_LENGTH]
        pairs.append(
            (name, fragment[:READ_LENGTH], reverse_complement(fragment[-READ_LENGTH:]))
        )
    return pairs


def write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt") as handle:
        for name, sequence in records:
            handle.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out_dir", type=Path, help="Existing output directory.")
    parser.add_argument(
        "--sample", default="sample", help="Prefix of the FASTQ file names."
    )
    args = parser.parse_args()
    if not args.out_dir.is_dir():
        parser.error(f"output directory does not exist: {args.out_dir}")

    contig = build_contig(random.Random(SEED))
    (args.out_dir / "reference.fasta").write_text(f">{CONTIG_NAME}\n{contig}\n")

    pairs = build_pairs(contig)
    for mate in (1, 2):
        write_fastq(
            args.out_dir / f"{args.sample}_{mate}.clean.fastq.gz",
            [(pair[0], pair[mate]) for pair in pairs],
        )


if __name__ == "__main__":
    main()
