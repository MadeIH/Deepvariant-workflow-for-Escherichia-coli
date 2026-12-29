"""Unit tests for sra_test/scripts/site_mapq.py. Standard library only."""

import sys
import unittest
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "sra_test" / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import site_mapq  # noqa: E402


def read(start, cigar, mapq=60, flag=0, chrom="chr"):
    """A SAM line with only the fields that matter here."""
    return f"r\t{flag}\t{chrom}\t{start}\t{mapq}\t{cigar}\t*\t0\t0\t*\t*\n"


class ReferenceSpanTest(unittest.TestCase):
    def test_only_reference_consuming_operations_count(self):
        self.assertEqual(site_mapq.reference_span(0, "10M"), 10)
        self.assertEqual(site_mapq.reference_span(0, "3S4M2I1M5D2M6H"), 12)
        self.assertEqual(site_mapq.reference_span(0, "2M40N2M"), 44)
        self.assertEqual(site_mapq.reference_span(0, "3=1X3="), 7)

    def test_a_read_without_aligned_bases_covers_its_start(self):
        self.assertEqual(site_mapq.reference_span(0, "10S"), 1)
        self.assertEqual(site_mapq.reference_span(0, "*"), 1)
        self.assertEqual(site_mapq.reference_span(site_mapq.FLAG_UNMAPPED, "10M"), 1)


class SummarizeTest(unittest.TestCase):
    def test_first_and_last_covered_positions_count(self):
        stats = site_mapq.summarize(
            [("chr", 9), ("chr", 10), ("chr", 19), ("chr", 20)], [read(10, "10M", 30)]
        )
        self.assertEqual(stats[("chr", 9)], (0, 0, 0))
        self.assertEqual(stats[("chr", 10)], (1, 30, 0))
        self.assertEqual(stats[("chr", 19)], (1, 30, 0))
        self.assertEqual(stats[("chr", 20)], (0, 0, 0))

    def test_reads_add_up_and_mapq_zero_is_counted(self):
        stats = site_mapq.summarize(
            [("chr", 15)], [read(10, "10M", 60), read(12, "2M50D2M", 0)]
        )
        self.assertEqual(stats[("chr", 15)], (2, 60, 1))

    def test_each_chromosome_has_its_own_sites(self):
        stats = site_mapq.summarize(
            [("a", 5), ("b", 5)], [read(1, "10M", chrom="a"), read(1, "10M", chrom="c")]
        )
        self.assertEqual(stats[("a", 5)], (1, 60, 0))
        self.assertEqual(stats[("b", 5)], (0, 0, 0))

    def test_a_repeated_site_counts_each_read_once(self):
        stats = site_mapq.summarize([("chr", 5), ("chr", 5)], [read(1, "10M")])
        self.assertEqual(stats[("chr", 5)], (1, 60, 0))


class FormatRowTest(unittest.TestCase):
    def test_mean_has_one_decimal(self):
        self.assertEqual(site_mapq.format_row("a\tb", (3, 100, 1)), "a\tb\t33.3\t1")

    def test_site_without_reads(self):
        self.assertEqual(site_mapq.format_row("a", (0, 0, 0)), "a\t0.0\t0")


if __name__ == "__main__":
    unittest.main()
