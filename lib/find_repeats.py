#!/usr/bin/env python3
"""
Print the repeated regions of a genome, in BED format.

Usage:
  find_repeats.py genome.fasta > genome.fasta.repeats.bed

Short reads cannot be placed with certainty in these regions, so a variant
found there needs other evidence. The rule follows the one that Tenaillon et al.
applied to the genomes of the Long-Term Evolution Experiment (Nature, 2016,
https://doi.org/10.1038/nature18959):

  1. find every stretch of 20 bp that also occurs elsewhere in the genome, on
     either strand;
  2. join the stretches that overlap or are at most 5 bp apart;
  3. keep the regions of at least 30 bp.

The authors keep 35 bp or more, and add by hand a tandem repeat of 31 bp whose
number of copies cannot be told from short reads. A minimum of 30 bp includes it
without a special case.

Each region starts one base early, because VCF writes an indel at the base
before it.
"""

import sys
from array import array
from collections.abc import Iterable, Iterator
from itertools import chain, pairwise

WORD_LENGTH = 20
MAX_GAP = 5
MIN_LENGTH = 30

BASE_CODES = {"A": 0, "C": 1, "G": 2, "T": 3}
NO_WORD = -1


def read_contigs(lines: Iterable[str]) -> Iterator[tuple[str, str]]:
    """Yield the name and the upper-case sequence of each FASTA record."""
    name, chunks = "", []
    for line in lines:
        if line.startswith(">"):
            if name:
                yield name, "".join(chunks)
            name, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.strip().upper())
    if name:
        yield name, "".join(chunks)


def words_of(sequence: str) -> Iterator[int]:
    """Yield the word that starts at each position, encoded as a number.

    A word and its reverse complement share one number. A word with a symbol
    other than A, C, G or T gives NO_WORD.
    """
    keep = (1 << 2 * WORD_LENGTH) - 1
    first_base = 2 * (WORD_LENGTH - 1)
    forward = reverse = known = 0
    for position, base in enumerate(sequence, start=1):
        code = BASE_CODES.get(base)
        if code is None:
            code = known = 0
        else:
            known += 1
        forward = (forward << 2 | code) & keep
        reverse = reverse >> 2 | (3 - code) << first_base
        if position >= WORD_LENGTH:
            yield min(forward, reverse) if known >= WORD_LENGTH else NO_WORD


def words_seen_twice(words: Iterable[int]) -> set[int]:
    repeated = {word for word, following in pairwise(sorted(words)) if word == following}
    repeated.discard(NO_WORD)
    return repeated


def repeated_regions(words: Iterable[int], repeated: set[int]) -> Iterator[tuple[int, int]]:
    """Yield each region as a 0-based [start, end) interval."""
    start, end = 0, -MAX_GAP - 1
    for position, word in enumerate(words):
        if word not in repeated:
            continue
        if position - end > MAX_GAP:
            if end - start >= MIN_LENGTH:
                yield start, end
            start = position
        end = position + WORD_LENGTH
    if end - start >= MIN_LENGTH:
        yield start, end


def main(arguments: list[str]) -> None:
    if len(arguments) != 1:
        sys.exit("Usage: find_repeats.py GENOME_FASTA > REPEATS_BED")
    with open(arguments[0]) as fasta:
        contigs = [(name, array("q", words_of(seq))) for name, seq in read_contigs(fasta)]
    repeated = words_seen_twice(chain.from_iterable(words for _, words in contigs))

    print("# Repeated regions, as defined in lib/find_repeats.py")
    for name, words in contigs:
        for start, end in repeated_regions(words, repeated):
            print(name, max(start - 1, 0), end, sep="\t")


if __name__ == "__main__":
    main(sys.argv[1:])
