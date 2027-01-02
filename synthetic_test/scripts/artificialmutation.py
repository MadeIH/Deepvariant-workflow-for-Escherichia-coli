#!/usr/bin/env python3
"""
SNP (and optional indel) injector for controlled benchmarking
in haploid bacterial genomes (e.g., E. coli).

Generates:
  1) Mutant genome in FASTA format (to feed into a read simulator).
  2) Standard truth VCF (VCFv4.2, GT=1) to compute precision, recall, and F1.
"""

import argparse
import os
import random
import sys
from datetime import datetime, timezone
from itertools import pairwise
from typing import TypedDict

TRANSITIONS = {"A": "G", "G": "A", "C": "T", "T": "C"}
TRANSVERSIONS = {
    "A": ("C", "T"),
    "G": ("C", "T"),
    "C": ("A", "G"),
    "T": ("A", "G"),
}
VALID_BASES = {"A", "C", "G", "T"}

# SNPs of a micro-cluster are at most this far apart, in bp.
CLUSTER_DISTANCE = 25

# Path accepted by open().
StrPath = str | os.PathLike[str]


class Variant(TypedDict):
    """One injected variant. pos0 is 0-based; ref and alt follow VCF rules."""

    contig: str
    pos0: int
    vtype: str
    subtype: str
    ref: str
    alt: str
    clustered: bool
    hp: int


def read_fasta(path: StrPath) -> list[tuple[str, str]]:
    """Return (name, upper-case sequence) for each record.

    Raises ValueError for input that would otherwise be dropped or misread.
    """
    records: list[tuple[str, str]] = []
    name: str | None = None
    chunks: list[str] = []
    with open(path, "r") as fh:
        for number, line in enumerate(fh, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                words = line[1:].split()
                if not words:
                    raise ValueError(f"{path}, line {number}: header without a name")
                name = words[0]
                chunks = []
            elif name is None:
                raise ValueError(
                    f"{path}, line {number}: sequence before the first '>' header"
                )
            else:
                chunks.append(line)
        if name is not None:
            records.append((name, "".join(chunks).upper()))
    return records


def write_fasta(path: StrPath, records: list[tuple[str, str]], width: int = 70) -> None:
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


def max_homopolymer_run(window: str) -> int:
    if not window:
        return 0
    max_run = cur_run = 1
    for i in range(1, len(window)):
        if window[i] == window[i - 1]:
            cur_run += 1
            if cur_run > max_run:
                max_run = cur_run
        else:
            cur_run = 1
    return max_run


def local_homopolymer_len(
    seq: str,
    start: int,
    end: int,
    alt: str | None = None,
    span_end: int | None = None,
    pad: int = 6,
) -> int:
    ref_right = min(len(seq), (span_end + 1 if span_end is not None else end) + pad)
    left = max(0, start - pad)
    ref_hp = max_homopolymer_run(seq[left:ref_right])
    if alt is None:
        return ref_hp
    mut_right = min(len(seq), end + pad)
    mut_window = seq[left:start] + alt + seq[end:mut_right]
    return max(ref_hp, max_homopolymer_run(mut_window))


def left_normalize(seq: str, pos0: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Left-align and trim a variant (Tan et al. 2015 / bcftools norm)."""
    while ref[-1] == alt[-1]:
        if len(ref) > 1 and len(alt) > 1:
            ref = ref[:-1]
            alt = alt[:-1]
        elif pos0 > 0:
            pos0 -= 1
            prev = seq[pos0]
            ref = prev + ref[:-1]
            alt = prev + alt[:-1]
        else:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        pos0 += 1
    return pos0, ref, alt


def indel_repeat_span(seq: str, norm_pos: int, ref: str, alt: str) -> tuple[int, int]:
    """Return inclusive 0-based (span_lo, span_hi) of the equivalent indel repeat tract."""
    seq_len = len(seq)
    if len(ref) > len(alt):
        del_len = len(ref) - len(alt)
        r_start = norm_pos + 1
        r_end = norm_pos + del_len
        while r_end + 1 < seq_len and seq[r_start] == seq[r_end + 1]:
            r_start += 1
            r_end += 1
        return norm_pos, r_end
    elif len(alt) > len(ref):
        cur_ins = alt[len(ref) :]
        r_pos = norm_pos
        while r_pos + 1 < seq_len and cur_ins[0] == seq[r_pos + 1]:
            cur_ins = cur_ins[1:] + cur_ins[0]
            r_pos += 1
        return norm_pos, r_pos
    return norm_pos, norm_pos + len(ref) - 1


def sample_snp(ref_base: str, titv: float, rng: random.Random) -> tuple[str, str]:
    p_ti = titv / (titv + 1.0)
    if rng.random() < p_ti:
        return TRANSITIONS[ref_base], "TI"
    return rng.choice(TRANSVERSIONS[ref_base]), "TV"


def sample_indel_len(max_len: int, rng: random.Random) -> int:
    """Realistic length distribution skewed toward short indels (1-5 bp) with tail up to max_len."""
    if max_len < 1:
        raise ValueError("max_indel_len must be >= 1")
    buckets = [
        (0.70, 1, min(5, max_len)),
        (0.20, 6, min(15, max_len)),
        (0.10, 16, max_len),
    ]
    valid = [(w, lo, hi) for w, lo, hi in buckets if lo <= hi]
    weights = [w for w, _, _ in valid]
    _, lo, hi = rng.choices(valid, weights=weights, k=1)[0]
    return rng.randint(lo, hi)


def random_seq_by_gc(length: int, gc_frac: float, rng: random.Random) -> str:
    at_prob = (1.0 - gc_frac) / 2.0
    gc_prob = gc_frac / 2.0
    bases = ["A", "T", "G", "C"]
    weights = [at_prob, at_prob, gc_prob, gc_prob]
    return "".join(rng.choices(bases, weights=weights, k=length))


def is_free(blocked: set[int], lo: int, hi: int) -> bool:
    return all(p not in blocked for p in range(lo, hi + 1))


def apply_variants(contig: str, seq: str, variants: list[Variant]) -> str:
    """Return seq with the variants applied. They must be sorted by position.

    The checks raise instead of using assert, which python -O removes: a wrong
    mutant genome would invalidate the benchmark without any sign.
    """
    chunks: list[str] = []
    cur = 0
    for v in variants:
        p = v["pos0"]
        ref_len = len(v["ref"])
        if p < cur:
            raise RuntimeError(f"Overlapping variants at {contig}:{p}")
        if seq[p : p + ref_len] != v["ref"]:
            raise RuntimeError(f"REF allele does not match the sequence at {contig}:{p}")
        chunks.append(seq[cur:p])
        chunks.append(v["alt"])
        cur = p + ref_len
    chunks.append(seq[cur:])
    return "".join(chunks)


def mark_clusters(variants: list[Variant]) -> None:
    """Mark the SNPs that have another SNP within CLUSTER_DISTANCE.

    Two SNPs can also be that close by chance, which is just as hard to call.
    """
    snps = sorted((v for v in variants if v["vtype"] == "SNP"), key=lambda v: v["pos0"])
    for left, right in pairwise(snps):
        if right["pos0"] - left["pos0"] <= CLUSTER_DISTANCE:
            left["clustered"] = right["clustered"] = True


def mutate_contig(
    contig: str, seq: str, args: argparse.Namespace, rng: random.Random
) -> tuple[str, list[Variant]]:
    seq_len = len(seq)
    margin = min(args.margin, seq_len // 10)
    if seq_len < 2 * margin + 100:
        print(
            f"WARNING [{contig}]: contig too short ({seq_len} bp) to mutate; skipping.",
            file=sys.stderr,
        )
        return seq, []

    gc_count = seq.count("G") + seq.count("C")
    acgt_count = gc_count + seq.count("A") + seq.count("T")
    gc_frac = (gc_count / acgt_count) if acgt_count > 0 else 0.50

    total_target = max(1, int(round((seq_len / 1000.0) * args.density)))
    if args.with_indels:
        n_ins = int(round(total_target * args.ins_frac))
        n_del = int(round(total_target * args.del_frac))
        n_snps = max(0, total_target - n_ins - n_del)
    else:
        n_snps, n_ins, n_del = total_target, 0, 0

    blocked: set[int] = set()
    variants: list[Variant] = []

    # 1. Insert deletions and insertions first (left-normalized, blocking repeat tract)
    indel_max_pos = seq_len - margin - args.max_indel_len - 2
    for vtype, target in (("DEL", n_del), ("INS", n_ins)):
        if target <= 0:
            continue
        if indel_max_pos < margin:
            print(
                f"WARNING [{contig}]: contig too short ({seq_len} bp) for indels up to "
                f"{args.max_indel_len} bp with margin {margin} bp; skipping {target} {vtype}.",
                file=sys.stderr,
            )
            continue
        added = 0
        attempts = 0
        max_attempts = max(200, target * 40)
        while added < target and attempts < max_attempts:
            attempts += 1
            pos = rng.randint(margin, indel_max_pos)
            length = sample_indel_len(args.max_indel_len, rng)

            if vtype == "DEL":
                raw_ref = seq[pos : pos + 1 + length]
                if not (set(raw_ref) <= VALID_BASES):
                    continue
                raw_alt = seq[pos]
                subtype = f"DEL_{length}BP"
            else:
                anchor = seq[pos]
                if anchor not in VALID_BASES:
                    continue
                # 40% tandem duplication (more realistic/challenging), 60% random sequence matching local GC
                if rng.random() < 0.40 and pos >= length:
                    tandem = seq[pos - length + 1 : pos + 1]
                    if set(tandem) <= VALID_BASES:
                        ins_bases, subtype = tandem, "TANDEM"
                    else:
                        ins_bases, subtype = random_seq_by_gc(length, gc_frac, rng), "RAND"
                else:
                    ins_bases, subtype = random_seq_by_gc(length, gc_frac, rng), "RAND"
                raw_ref = anchor
                raw_alt = anchor + ins_bases

            norm_pos, ref, alt = left_normalize(seq, pos, raw_ref, raw_alt)
            span_lo, span_hi = indel_repeat_span(seq, norm_pos, ref, alt)

            if span_lo < margin or span_hi > seq_len - margin - 1:
                continue
            if not (set(ref) <= VALID_BASES and set(alt) <= VALID_BASES):
                continue
            if not (set(seq[span_lo : span_hi + 1]) <= VALID_BASES):
                continue

            buf_lo = max(0, span_lo - 4)
            buf_hi = min(seq_len - 1, span_hi + 4)
            if not is_free(blocked, buf_lo, buf_hi):
                continue

            hp = local_homopolymer_len(
                seq, norm_pos, norm_pos + len(ref), alt=alt, span_end=span_hi
            )
            blocked.update(range(buf_lo, buf_hi + 1))
            variants.append(
                {
                    "contig": contig,
                    "pos0": norm_pos,
                    "vtype": vtype,
                    "subtype": subtype,
                    "ref": ref,
                    "alt": alt,
                    "clustered": False,
                    "hp": hp,
                }
            )
            added += 1

        if added < target:
            print(
                f"WARNING [{contig}]: only placed {added}/{target} {vtype} "
                f"after {attempts} attempts (density or spacing constraints).",
                file=sys.stderr,
            )

    # 2. Insert SNPs with Ti/Tv bias and local micro-clusters
    snps_added = 0
    attempts = 0
    max_attempts = max(500, n_snps * 30)
    while snps_added < n_snps and attempts < max_attempts:
        attempts += 1
        pos = rng.randint(margin, seq_len - margin - 1)
        ref_base = seq[pos]
        if ref_base not in VALID_BASES or not is_free(blocked, pos - 1, pos + 1):
            continue

        spawn_cluster = (rng.random() < args.cluster_prob) and (snps_added + 1 < n_snps)
        alt_base, subtype = sample_snp(ref_base, args.titv, rng)
        hp = local_homopolymer_len(seq, pos, pos + 1, alt=alt_base)
        blocked.update(range(pos - 1, pos + 2))
        variants.append(
            {
                "contig": contig,
                "pos0": pos,
                "vtype": "SNP",
                "subtype": subtype,
                "ref": ref_base,
                "alt": alt_base,
                "clustered": False,
                "hp": hp,
            }
        )
        snps_added += 1

        if spawn_cluster:
            cluster_extra = rng.choice([1, 2])
            for _ in range(cluster_extra):
                if snps_added >= n_snps:
                    break
                for _try in range(15):
                    offset = rng.choice([-1, 1]) * rng.randint(3, CLUSTER_DISTANCE)
                    npos = pos + offset
                    if not (margin <= npos <= seq_len - margin - 1):
                        continue
                    nref = seq[npos]
                    if nref not in VALID_BASES or not is_free(blocked, npos - 1, npos + 1):
                        continue
                    nalt, nsub = sample_snp(nref, args.titv, rng)
                    nhp = local_homopolymer_len(seq, npos, npos + 1, alt=nalt)
                    blocked.update(range(npos - 1, npos + 2))
                    variants.append(
                        {
                            "contig": contig,
                            "pos0": npos,
                            "vtype": "SNP",
                            "subtype": nsub,
                            "ref": nref,
                            "alt": nalt,
                            "clustered": False,
                            "hp": nhp,
                        }
                    )
                    snps_added += 1
                    break

    if snps_added < n_snps:
        print(
            f"WARNING [{contig}]: only placed {snps_added}/{n_snps} SNP "
            f"after {attempts} attempts (density or spacing constraints).",
            file=sys.stderr,
        )

    mark_clusters(variants)

    # 3. Apply all edits in a single linear pass (sorted by ascending position)
    variants.sort(key=lambda v: v["pos0"])
    return apply_variants(contig, seq, variants), variants


def write_vcf(
    path: StrPath,
    contigs: list[tuple[str, int]],
    all_variants: list[Variant],
    genotype: str = "1",
) -> None:
    today = datetime.now(timezone.utc).strftime("%Y%m%d")
    gt_desc = (
        "Known truth haploid genotype"
        if genotype == "1"
        else "Known truth homozygous alternate genotype"
    )
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##fileDate={today}\n")
        fh.write("##source=artificialmutation.py\n")
        for cname, clen in contigs:
            fh.write(f"##contig=<ID={cname},length={clen}>\n")
        fh.write('##INFO=<ID=VTYPE,Number=1,Type=String,Description="Variant type (SNP, INS, DEL)">\n')
        fh.write('##INFO=<ID=SUBTYPE,Number=1,Type=String,Description="Class (TI/TV for SNP; TANDEM/RAND/DEL_nBP for indels)">\n')
        fh.write('##INFO=<ID=HP,Number=1,Type=Integer,Description="Max local homopolymer length (ref/alt) within +/-6 bp window">\n')
        fh.write('##INFO=<ID=CLUSTERED,Number=0,Type=Flag,Description="SNP with another SNP within 25 bp">\n')
        fh.write(f'##FORMAT=<ID=GT,Number=1,Type=String,Description="{gt_desc}">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tECOLI_MUTANT\n")

        for v in all_variants:
            info_parts = [
                f"VTYPE={v['vtype']}",
                f"SUBTYPE={v['subtype']}",
                f"HP={v['hp']}",
            ]
            if v["clustered"]:
                info_parts.append("CLUSTERED")
            info = ";".join(info_parts)
            fh.write(
                f"{v['contig']}\t{v['pos0'] + 1}\t.\t{v['ref']}\t{v['alt']}\t"
                f".\tPASS\t{info}\tGT\t{genotype}\n"
            )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Inject SNPs (and optional indels) into a bacterial genome."
    )
    parser.add_argument("-r", "--ref", required=True, help="Original reference FASTA.")
    parser.add_argument("-o", "--out-fasta", required=True, help="Output mutant FASTA.")
    parser.add_argument("-v", "--out-vcf", required=True, help="Output truth VCF (truth.vcf).")
    parser.add_argument(
        "--density",
        type=float,
        default=2.0,
        help="Variants per 1,000 bp (default: 2.0 -> ~200 in 100 kb; ~9,200 in whole genome).",
    )
    parser.add_argument(
        "--titv",
        type=float,
        default=2.1,
        help="Transition/Transversion ratio for SNPs (default: 2.1, the usual value for human "
        "genomes; spontaneous mutations of wild-type E. coli give 1.3, Lee et al. 2012).",
    )
    parser.add_argument(
        "--cluster-prob",
        type=float,
        default=0.10,
        help="Probability of spawning a local SNP micro-cluster within 3-25 bp (default: 0.10).",
    )
    parser.add_argument(
        "--with-indels",
        action="store_true",
        help="Include indels in addition to SNPs (85%% SNPs, 7.5%% INS, 7.5%% DEL by default).",
    )
    parser.add_argument("--ins-frac", type=float, default=0.075, help="Insertion fraction when --with-indels is set.")
    parser.add_argument("--del-frac", type=float, default=0.075, help="Deletion fraction when --with-indels is set.")
    parser.add_argument("--max-indel-len", type=int, default=30, help="Maximum indel length in bp (default: 30).")
    parser.add_argument("--margin", type=int, default=250, help="Unmutated margin at contig ends in bp.")
    parser.add_argument(
        "--genotype",
        choices=("1", "1/1"),
        default="1",
        help="Genotype written in truth VCF ('1' haploid by default; '1/1' for diploid compatibility).",
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed for reproducibility.")
    args = parser.parse_args()

    if args.density <= 0:
        sys.exit("ERROR: --density must be > 0.")
    if args.max_indel_len < 1:
        sys.exit("ERROR: --max-indel-len must be >= 1.")
    if args.margin < 0:
        sys.exit("ERROR: --margin must be >= 0.")
    if args.ins_frac < 0 or args.del_frac < 0 or (args.ins_frac + args.del_frac) > 1.0:
        sys.exit("ERROR: --ins-frac and --del-frac must be >= 0 and sum to <= 1.0.")

    rng = random.Random(args.seed)
    try:
        records = read_fasta(args.ref)
    except ValueError as error:
        sys.exit(f"ERROR: {error}")
    if not records:
        sys.exit("ERROR: No sequences found in FASTA file.")

    mut_records: list[tuple[str, str]] = []
    contigs_meta: list[tuple[str, int]] = []
    all_variants: list[Variant] = []

    for name, seq in records:
        contigs_meta.append((name, len(seq)))
        mut_seq, variants = mutate_contig(name, seq, args, rng)
        mut_records.append((name, mut_seq))
        all_variants.extend(variants)

    write_fasta(args.out_fasta, mut_records)
    write_vcf(args.out_vcf, contigs_meta, all_variants, genotype=args.genotype)

    # Summary statistics
    n_snp = sum(1 for v in all_variants if v["vtype"] == "SNP")
    n_ti = sum(1 for v in all_variants if v["subtype"] == "TI")
    n_tv = sum(1 for v in all_variants if v["subtype"] == "TV")
    n_ins = sum(1 for v in all_variants if v["vtype"] == "INS")
    n_del = sum(1 for v in all_variants if v["vtype"] == "DEL")
    n_clu = sum(1 for v in all_variants if v["clustered"])
    n_hp4 = sum(1 for v in all_variants if v["hp"] >= 4)
    obs_titv = (n_ti / n_tv) if n_tv > 0 else float("inf")

    print(f"Mutant genome written to : {args.out_fasta}")
    print(f"Truth VCF written to     : {args.out_vcf}")
    print(f"Total variants           : {len(all_variants)}")
    print(f"  SNPs                   : {n_snp} (Ti={n_ti}, Tv={n_tv}, Ti/Tv={obs_titv:.2f}, clustered={n_clu})")
    print(f"  Insertions             : {n_ins}")
    print(f"  Deletions              : {n_del}")
    print(f"  Near homopolymer >= 4  : {n_hp4}")


if __name__ == "__main__":
    main()
