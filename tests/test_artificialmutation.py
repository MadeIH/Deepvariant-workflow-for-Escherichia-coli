"""Unit tests for synthetic_test/scripts/artificialmutation.py.

Standard library only. Run them normally and with -O, which drops assert
statements:

    python3 -m unittest discover --start-directory tests
    python3 -O -m unittest discover --start-directory tests
"""

import argparse
import contextlib
import io
import random
import sys
import unittest
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "synthetic_test" / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import artificialmutation as mutation  # noqa: E402

MARGIN = 250


def random_sequence(length, seed=1):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def mutate(seq, seed=42, **options):
    """Run mutate_contig with the command line defaults unless overridden."""
    settings = {
        "margin": MARGIN,
        "density": 20.0,
        "titv": 2.1,
        "cluster_prob": 0.12,
        "with_indels": False,
        "ins_frac": 0.25,
        "del_frac": 0.25,
        "max_indel_len": 10,
    }
    settings.update(options)
    args = argparse.Namespace(**settings)
    with contextlib.redirect_stderr(io.StringIO()):
        return mutation.mutate_contig("contig", seq, args, random.Random(seed))


class LeftNormalizeTest(unittest.TestCase):
    def test_deletion_moves_to_the_start_of_a_homopolymer(self):
        # GGC AAAA TGG: deleting the last A is deleting the first one.
        self.assertEqual(
            mutation.left_normalize("GGCAAAATGG", 5, "AA", "A"), (2, "CA", "C")
        )

    def test_insertion_moves_to_the_start_of_a_tandem_repeat(self):
        self.assertEqual(
            mutation.left_normalize("TTGCACACATT", 6, "A", "ACA"), (2, "G", "GCA")
        )

    def test_shared_flanking_bases_are_trimmed(self):
        self.assertEqual(
            mutation.left_normalize("TTACGTT", 2, "ACG", "ATG"), (3, "C", "T")
        )

    def test_shift_stops_at_the_first_position(self):
        self.assertEqual(
            mutation.left_normalize("AAAAT", 2, "AA", "A"), (0, "AA", "A")
        )


class IndelRepeatSpanTest(unittest.TestCase):
    def test_deletion_span_covers_the_whole_homopolymer(self):
        self.assertEqual(
            mutation.indel_repeat_span("GGCAAAATGG", 2, "CA", "C"), (2, 6)
        )

    def test_insertion_span_covers_the_whole_tandem_repeat(self):
        self.assertEqual(
            mutation.indel_repeat_span("TTGCACACATT", 2, "G", "GCA"), (2, 8)
        )

    def test_substitution_span_is_the_reference_allele(self):
        self.assertEqual(mutation.indel_repeat_span("ACGTACGT", 3, "T", "A"), (3, 3))


class HomopolymerTest(unittest.TestCase):
    def test_longest_run(self):
        self.assertEqual(mutation.max_homopolymer_run(""), 0)
        self.assertEqual(mutation.max_homopolymer_run("ACGT"), 1)
        self.assertEqual(mutation.max_homopolymer_run("AAACCCCG"), 4)

    def test_window_is_cut_at_the_contig_ends(self):
        self.assertEqual(mutation.local_homopolymer_len("AAAAGCGT", 0, 1), 4)
        self.assertEqual(mutation.local_homopolymer_len("GCGTAAAA", 7, 8), 4)

    def test_mutation_that_joins_two_runs_is_counted(self):
        seq = "CCCAAATAAACCC"
        self.assertEqual(mutation.local_homopolymer_len(seq, 6, 7), 3)
        self.assertEqual(mutation.local_homopolymer_len(seq, 6, 7, alt="A"), 7)


class MutateContigTest(unittest.TestCase):
    def setUp(self):
        self.seq = random_sequence(5000)

    def test_the_seed_decides_the_result(self):
        self.assertEqual(mutate(self.seq), mutate(self.seq))
        self.assertNotEqual(mutate(self.seq)[0], mutate(self.seq, seed=43)[0])

    def test_ambiguous_bases_are_never_mutated(self):
        seq = self.seq[:2000] + "N" * 500 + self.seq[2500:]
        mutant, variants = mutate(seq, with_indels=True)
        self.assertTrue(variants)
        self.assertTrue(all("N" not in v["ref"] + v["alt"] for v in variants))
        self.assertEqual(mutant.count("N"), 500)

    def test_contig_ends_are_left_untouched(self):
        for with_indels in (False, True):
            mutant, variants = mutate(self.seq, with_indels=with_indels)
            self.assertEqual(mutant[:MARGIN], self.seq[:MARGIN])
            self.assertEqual(mutant[-MARGIN:], self.seq[-MARGIN:])
            for v in variants:
                self.assertGreaterEqual(v["pos0"], MARGIN)
                self.assertLessEqual(v["pos0"] + len(v["ref"]), len(self.seq) - MARGIN)

    def test_short_contig_is_returned_unchanged(self):
        short = random_sequence(50)
        self.assertEqual(mutate(short), (short, []))

    def test_truth_variants_rebuild_the_mutant(self):
        mutant, variants = mutate(self.seq, with_indels=True)
        self.assertEqual({v["vtype"] for v in variants}, {"SNP", "INS", "DEL"})

        rebuilt, end_of_previous = self.seq, len(self.seq)
        # Applied from the end, so that earlier positions do not move.
        for v in reversed(variants):
            start, end = v["pos0"], v["pos0"] + len(v["ref"])
            self.assertLessEqual(end, end_of_previous, "variants overlap")
            self.assertEqual(self.seq[start:end], v["ref"])
            rebuilt = rebuilt[:start] + v["alt"] + rebuilt[end:]
            end_of_previous = start
        self.assertEqual(mutant, rebuilt)

    def test_indels_are_left_normalized(self):
        _, variants = mutate(self.seq, with_indels=True)
        for v in variants:
            normalized = mutation.left_normalize(self.seq, v["pos0"], v["ref"], v["alt"])
            self.assertEqual(normalized, (v["pos0"], v["ref"], v["alt"]))


if __name__ == "__main__":
    unittest.main()
