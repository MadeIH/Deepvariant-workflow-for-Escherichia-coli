"""Unit tests for lib/find_repeats.py. Standard library only."""

import contextlib
import io
import random
import sys
import tempfile
import unittest
from pathlib import Path

LIB_DIR = Path(__file__).resolve().parents[1] / "lib"
sys.path.insert(0, str(LIB_DIR))

import find_repeats  # noqa: E402

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def random_sequence(length, seed):
    return "".join(random.Random(seed).choices("ACGT", k=length))


def regions_of(genome):
    """Run the script on a genome, given as {contig: sequence}."""
    with tempfile.TemporaryDirectory() as folder:
        fasta = Path(folder) / "genome.fasta"
        fasta.write_text("".join(f">{name} text\n{seq}\n" for name, seq in genome.items()))
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            find_repeats.main([str(fasta)])
    rows = [line.split("\t") for line in output.getvalue().splitlines() if line[0] != "#"]
    return [(name, int(start), int(end)) for name, start, end in rows]


def repeated_bases(sequence):
    """Bases in a word found more than once, by comparing every pair of words."""
    size = find_repeats.WORD_LENGTH
    words = [sequence[i : i + size] for i in range(len(sequence) - size + 1)]
    strands = [(word, reverse_complement(word)) for word in words]
    bases = set()
    for i, word in enumerate(words):
        if any(word in pair for j, pair in enumerate(strands) if j != i):
            bases.update(range(i, i + size))
    return bases


def join_bases(bases):
    """The [start, end) intervals of some bases, joined as the script does."""
    intervals = []
    for base in sorted(bases):
        if intervals and base - intervals[-1][1] <= find_repeats.MAX_GAP:
            intervals[-1][1] = base + 1
        else:
            intervals.append([base, base + 1])
    return [(start, end) for start, end in intervals if end - start >= find_repeats.MIN_LENGTH]


class FindRepeatsTest(unittest.TestCase):
    def setUp(self):
        self.element = random_sequence(60, seed=1)
        # The bases next to each copy of the element differ, so that it ends there.
        self.spacers = [
            first + random_sequence(198, seed=seed) + last
            for seed, (first, last) in enumerate((("A", "A"), ("C", "C"), ("G", "G")), start=2)
        ]

    def test_both_copies_are_reported_on_either_strand(self):
        for copy in (self.element, reverse_complement(self.element)):
            genome = self.spacers[0] + self.element + self.spacers[1] + copy + self.spacers[2]
            # A region starts one base early, for the indels at its first base.
            self.assertEqual(
                regions_of({"chr": genome}), [("chr", 199, 260), ("chr", 459, 520)]
            )

    def test_a_copy_in_another_contig_counts(self):
        genome = {
            "one": self.spacers[0] + self.element + self.spacers[1],
            "two": self.element + self.spacers[2],
        }
        self.assertEqual(regions_of(genome), [("one", 199, 260), ("two", 0, 60)])

    def test_unique_sequence_has_no_regions(self):
        self.assertEqual(regions_of({"chr": "".join(self.spacers)}), [])

    def test_short_repeats_are_left_out(self):
        for length, regions in ((29, 0), (30, 2)):
            copy = self.element[:length]
            genome = self.spacers[0] + copy + self.spacers[1] + copy + self.spacers[2]
            self.assertEqual(len(regions_of({"chr": genome})), regions, length)

    def test_close_regions_are_joined(self):
        """Two repeats of 20 bp, too short on their own, count if they are close."""
        # The bases between them differ in each copy.
        for gap, regions in ((5, 2), (6, 0)):
            genome = self.spacers[0]
            for filler, spacer in zip(("ACGTCA", "CATGAC"), self.spacers[1:], strict=True):
                genome += self.element[:20] + filler[:gap] + self.element[20:40] + spacer
            self.assertEqual(len(regions_of({"chr": genome})), regions, gap)

    def test_tandem_repeat_is_reported(self):
        """The 31 bp tract of REL606, whose number of copies varies."""
        genome = self.spacers[0] + "CAGC" * 7 + "CAG" + self.spacers[2]
        self.assertEqual(regions_of({"chr": genome}), [("chr", 199, 231)])

    def test_unknown_bases_are_not_a_repeat(self):
        genome = self.spacers[0] + "N" * 60 + self.spacers[1] + "N" * 60
        self.assertEqual(regions_of({"chr": genome}), [])

    def test_lower_case_sequence_is_read(self):
        genome = self.spacers[0] + self.element + self.spacers[1] + self.element.lower()
        self.assertEqual(len(regions_of({"chr": genome})), 2)

    def test_matches_a_comparison_of_all_words(self):
        """Genomes with copies of random length, place and strand."""
        for seed in range(20):
            rng = random.Random(seed)
            genome = random_sequence(400, seed=seed + 100)
            for _ in range(3):
                start = rng.randrange(300)
                copy = genome[start : start + rng.randint(15, 90)]
                place = rng.randrange(len(genome))
                copy = rng.choice((copy, reverse_complement(copy)))
                genome = genome[:place] + copy + genome[place:]
            expected = [
                ("chr", max(start - 1, 0), end)
                for start, end in join_bases(repeated_bases(genome))
            ]
            self.assertEqual(regions_of({"chr": genome}), expected, seed)


if __name__ == "__main__":
    unittest.main()
