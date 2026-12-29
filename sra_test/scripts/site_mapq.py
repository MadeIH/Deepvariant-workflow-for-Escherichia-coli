#!/usr/bin/env python3
"""
Append the mean MAPQ and the number of MAPQ 0 reads to a table of sites.

Usage:
  samtools view -M -L sites.bed input.bam | site_mapq.py sites.tsv

The table has one site per line, with the chromosome in column 2 and the
1-based position in column 3. A read counts for a site if a region query
(samtools view CHROM:POS-POS) would return it, so the BAM is read only once
with the same result.
"""

import re
import sys
from bisect import bisect_left
from collections.abc import Iterable

Site = tuple[str, int]
Stats = tuple[int, int, int]  # reads, sum of MAPQ, reads with MAPQ 0

CIGAR_OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")
REFERENCE_CONSUMING = frozenset("MDN=X")
FLAG_UNMAPPED = 4


def reference_span(flag: int, cigar: str) -> int:
    """Reference positions covered by a read, as htslib computes them."""
    if flag & FLAG_UNMAPPED:
        return 1
    length = sum(
        int(size)
        for size, operation in CIGAR_OPERATION.findall(cigar)
        if operation in REFERENCE_CONSUMING
    )
    return max(length, 1)


def summarize(sites: Iterable[Site], sam_lines: Iterable[str]) -> dict[Site, Stats]:
    """Accumulate the statistics of every read over every site it covers."""
    totals: dict[Site, list[int]] = {site: [0, 0, 0] for site in sites}
    positions: dict[str, list[int]] = {}
    for chrom, pos in sorted(totals):
        positions.setdefault(chrom, []).append(pos)

    for line in sam_lines:
        fields = line.split("\t", 6)
        flag, chrom, start, mapq = int(fields[1]), fields[2], int(fields[3]), int(fields[4])
        on_chrom = positions.get(chrom, [])
        end = start + reference_span(flag, fields[5]) - 1
        for index in range(bisect_left(on_chrom, start), len(on_chrom)):
            if on_chrom[index] > end:
                break
            total = totals[(chrom, on_chrom[index])]
            total[0] += 1
            total[1] += mapq
            total[2] += mapq == 0

    return {site: (total[0], total[1], total[2]) for site, total in totals.items()}


def format_row(row: str, stats: Stats) -> str:
    reads, mapq_sum, mapq_zero = stats
    mean = mapq_sum / reads if reads else 0.0
    return f"{row}\t{mean:.1f}\t{mapq_zero}"


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit("Usage: site_mapq.py SITES_TSV < alignments.sam")
    with open(sys.argv[1]) as handle:
        rows = handle.read().splitlines()
    sites = [(fields[1], int(fields[2])) for fields in (row.split("\t") for row in rows)]
    stats = summarize(sites, sys.stdin)
    for row, site in zip(rows, sites, strict=True):
        print(format_row(row, stats[site]))


if __name__ == "__main__":
    main()
