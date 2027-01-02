# Interpretation Guide

How to read the report that [`global_summary.sh`](../global_summary.sh) writes to `runs/<RUN_ID>/report/`: what looks normal, what deserves attention, what to do about it, and what each file cannot prove.

For installation and execution, see the [README](../README.md).

**Contents**

1. [Background: a human model on a haploid genome](#1-background-a-human-model-on-a-haploid-genome)
2. [What each test can tell you](#2-what-each-test-can-tell-you)
3. [Before reading any variant](#3-before-reading-any-variant)
4. [Test 1: synthetic benchmark](#4-test-1-synthetic-benchmark)
5. [Test 2: real SRA data](#5-test-2-real-sra-data)
6. [Manual review in IGV](#6-manual-review-in-igv)
7. [DeepVariant vs. bcftools](#7-deepvariant-vs-bcftools)
8. [Sharing and archiving a run](#8-sharing-and-archiving-a-run)
9. [What this evaluation supports](#9-what-this-evaluation-supports)
10. [References](#10-references)

> **About the numbers in this guide.** Filter thresholds come from [`config.sh`](../config.sh) and the review scripts. Every other cut-off is a rule of thumb for deciding where to look first, not a validated standard. Judge each run by its own `summary_metrics_report.txt`.

## 1. Background: a human model on a haploid genome

DeepVariant looks for candidate sites and classifies each one with a neural network. Since version 1.8.0 it has two:

- **A small model** sees every candidate first. It does not use images, but a short table of numbers: depth, allele fraction, base and mapping quality, strand, and the allele fractions of the 25 bases on each side. If it is confident, its answer is final.
- **A convolutional neural network (CNN)** gets the candidates that are left. It sees the reads around the site as an image-like *pileup*, the method that made DeepVariant known ([Poplin et al., 2018](#10-references)).

The `MID` field of the VCF files names the model behind each call. With the default settings, the small model makes every call of Test 1 and 24 of the 25 final calls of Test 2, so **these tests say little about the CNN**. To run the CNN alone, DeepVariant has the option `--disable_small_model`, which this pipeline does not use.

Both models learn sequencing error patterns from training data, so DeepVariant needs neither base quality recalibration nor a long list of hand-tuned filters.

The pretrained models learned from **diploid human genomes**, where a site can be homozygous reference (`0/0`), heterozygous (`0/1`) or homozygous alternate (`1/1`). The *E. coli* chromosome is **haploid**, so `0/1` is not a valid genotype for it. The pipeline handles this in two steps:

1. `--haploid_contigs` tells DeepVariant not to consider heterozygous probabilities on the listed contigs. The names are read from the reference `.fai`, so they always match.
2. `bcftools +fixploidy` rewrites the remaining genotypes from diploid to haploid notation (`1/1` becomes `1`). The same step drops the `PL` field, whose diploid values are not valid for a haploid genotype, and any alternate allele that DeepVariant considered but did not call. The raw VCF keeps both.

Neither step retrains the model or adds bacterial knowledge to it. They also have a side effect that matters throughout this guide: **a site with mixed reads can no longer appear as heterozygous.** It becomes `RefCall`, `NoCall` or a `PASS` call with a low `GQ`, so a mixture has to be looked for among the sites that were discarded. The [review list](#6-manual-review-in-igv) collects those with enough reads.

The pipeline does not include a control run without `--haploid_contigs`, so the size of its effect has not been measured here.

### Terms used in the report

| Term | Meaning |
| --- | --- |
| `DP` | Read depth at the site |
| `AD` | Reads supporting each allele |
| `VAF` | Variant allele fraction: the share of reads supporting the variant. In a pure haploid sample, a real variant should be close to 1.0 |
| `QUAL`, `GQ` | Phred-scaled confidence in the variant and in the genotype |
| `MAPQ` | Mapping quality. `0` usually means the read fits equally well in several places |
| `PASS` | Accepted by DeepVariant as a variant |
| `RefCall` | Candidate site that DeepVariant judged to be reference |
| `NoCall` | Candidate site that DeepVariant judged to be reference with a `GQ` below 20, so it gives no genotype. The VCF header describes it as a site without reads, but these sites have them |
| `Repeat` | Final call in a repeat of the reference, where short reads cannot be placed with certainty. Set by this pipeline, and counted apart |
| gVCF | VCF that also describes the regions without variants |
| TP, FP, FN | True positive, false positive, false negative |

## 2. What each test can tell you

| | Test 1: synthetic | Test 2: real data |
| --- | --- | --- |
| **Report folder** | `test1_synthetic/` | `test2_sra_real/` |
| **Purpose** | Check the haploid workflow against an exact truth set | Observe behaviour with real noise, adapters and coverage |
| **Reference** | K-12 MG1655 (`NC_000913.3`), first 100 kb | B REL606 (`CP000819.1`), full chromosome |
| **Reads** | SNPs injected by `artificialmutation.py`, then 2×150 bp pairs from `wgsim` | `SRR2584863`, [a clone](#the-sample-of-test-2) from the Long-Term Evolution Experiment (LTEE) |
| **Preparation** | `bwa mem` | `fastp`, then `bwa mem` |
| **Final filter** | `PASS`, `DP ≥ 10`, `GQ ≥ 20` | `PASS`, `DP ≥ 10`, `GQ ≥ 20` |
| **Judged by** | Exact match with `truth.vcf.gz` | `VAF`, `RefCall`, IGV and agreement with `bcftools` |

Four design choices affect interpretation:

- **SNP micro-clusters.** Isolated SNPs are easy for most callers. The injector also places some SNPs 3–25 bp apart, so that the model sees other differences around the site. The truth set marks every SNP with another one within 25 bp as `CLUSTERED`.
- **A close reference.** Accuracy of bacterial SNP calling drops as the sample diverges from the reference ([Bush et al., 2020](#10-references)). REL606 is the LTEE ancestor, which keeps that bias small. Expect harder conditions with a distant reference.
- **Repeats are counted apart.** Where the reference repeats itself, as in insertion sequences (IS), ribosomal operons and short tandem repeats, a read may come from another copy. The calls of both callers and the planted variants get `FILTER = Repeat` there. They stay in the VCF files, but the report leaves them out of every count and shows them on a line of their own. The rule follows the one that [Tenaillon et al. (2016)](#10-references) applied to the LTEE genomes. It covers 3.5% of REL606 and 0.3% of the 100 kb of Test 1. [`find_repeats.py`](../lib/find_repeats.py) explains it.
- **No duplicate marking by default.** This sample has few duplicates: `samtools markdup` finds 1% of the reads, and marking them gives the same final calls. Check the duplication rate reported by `fastp` before accepting this default for another dataset. Set `SRA_MARKDUP=yes` to change it.

### The sample of Test 2

| | |
| --- | --- |
| **Clone** | REL7179B, isolated from LTEE population Ara-3 after 15,000 generations |
| **Ancestor and reference** | REL606, `CP000819.1` |
| **Sequencing** | Illumina HiSeq 2500, whole genome, 1,553,259 pairs of 2×150 bp |
| **Archive records** | Run `SRR2584863`, BioSample `SAMN04096083`, study `PRJNA295606` (`SRP064605`) |
| **Publication** | [Tenaillon et al., 2016](#10-references) |

The sample is a clone, so its reads should come from a single genotype. Its authors checked the mutations of every clone against the reads and published them in the [LTEE-Ecoli](https://github.com/barricklab/LTEE-Ecoli) repository. This pipeline does not use that list yet.

## 3. Before reading any variant

Confirm that the run is complete and the data are sound. A problem here invalidates everything downstream.

### Did the run finish?

Open `runs/<RUN_ID>/run_metadata.txt`. A complete run ends with `STATUS : SUCCESS`. A failed run ends with `STATUS : FAILED`, and a run stopped by Ctrl-C, `kill` or a closed terminal ends with `STATUS : INTERRUPTED`. A run also fails if no read maps to the reference. Both states name the step, whose output is in `logs/<step>.log`. **If there is no `STATUS` line, the run is still in progress or was killed with no chance to record it (`kill -9`, power loss); treat it as incomplete.**

The `TESTS` line shows which tests the run included, and `Run Parameters` lists every setting it used. `global_summary.sh --run-dir` reads them back, so a report can be rebuilt without repeating them.

Then look for a `[WARNING] Expected files not found` block at the end of `summary_metrics_report.txt`. It is expected for a test you skipped, and a problem otherwise.

### Are the reads and alignments sound?

| File | Normal | Alert | Action | What NOT to conclude |
| --- | --- | --- | --- | --- |
| `SRR2584863_fastp.html`, `.json` | GC near 50% for *E. coli*; higher Q30 after filtering | Shifted GC; a large share of reads discarded | Review adapters, base quality and possible contamination before calling variants | Good read quality does not prove the sample is the expected strain |
| `*.sorted.flagstat.txt` | At least 95% of reads mapped, most in proper pairs | Less than 85% mapped | Suspect contamination or an unsuitable reference | High mapping does not prove the sample is pure |
| `*.coverage.txt` | Nearly all bases covered; mean depth of at least 20–30× | Mean depth below 15×, or long uncovered regions | Inspect the region in the gVCF (`MIN_DP`) and the BAM | **An uncovered region is not automatically a deletion.** It is a hypothesis until IGV or an assembly supports it |

The BAM and gVCF files are not copied into the report. For Test 2 they are in `runs/<RUN_ID>/sra_test/output/`.

## 4. Test 1: synthetic benchmark

Every planted variant is known, so each call can be labelled. A match requires the same contig, position, reference allele and alternate allele.

`wgsim` gives every base the same quality: Q27 with the default error rate. The real reads of Test 2 range from Q2 to Q41. Base quality is one of the inputs of DeepVariant, so this test cannot show how well the model uses it.

| File in `test1_synthetic/` | Normal | Alert | Action | What NOT to conclude |
| --- | --- | --- | --- | --- |
| `benchmark_vs_truth/benchmark_metrics.tsv` | `FP = 0` and `FN = 0`, or very close | Any increase after changing the configuration | Open the matching VCF below | **A perfect F1 does not demonstrate accuracy on real data.** It confirms that the workflow and haploid conversion work on simulated SNPs |
| `benchmark_vs_truth/FN_truth_only.vcf` | Empty | Planted variants that were missed | Look up each position in the raw VCF to find the cause (see below) | A missed variant is not necessarily a model error; the filter may have removed it |
| `benchmark_vs_truth/FP_deepvariant_only.vcf` | Empty | Calls that were never planted | Check `VAF`, alignment and variant notation | An FP next to an FN at the same site may be one variant written in two ways |
| `ecoli_haploid_final.variants.tsv` | `GT = 1`; `VAF` of at least 0.90 | Low `VAF`, or `DP` far above the mean | Inspect the site in IGV | Lower `QUAL` or `GQ` in a cluster is not proof of an error |
| `ecoli_wgsim.visual_report.html` | One `VAF` peak near 1.0 | A second peak, for example near 0.5 | Find the sites behind it in the `.variants.tsv` table | Aggregate plots do not replace checking individual sites |

### Tracing a false negative

The raw DeepVariant VCF is not copied into the Test 1 report. Query it in the run folder, replacing `<POS>` with the missed position:

```bash
bcftools view -H -r NC_000913.3:<POS> \
  runs/<RUN_ID>/synthetic_test/output/ecoli_wgsim/ecoli_wgsim.vcf.gz
```

| What you find | Likely cause |
| --- | --- |
| No record | The site never became a candidate; check coverage and alignment |
| `RefCall` or `NoCall` | The model rejected the site or could not decide |
| `PASS` with `DP < 10` or `GQ < 20` | The variant was called, then removed by the pipeline filter |

### Lower confidence inside SNP clusters

`QUAL` and `GQ` tend to be lower where SNPs sit close together, because both models also look at the bases around each site. Read this as a sign of local complexity. Do not call it *calibration*: that would require comparing the reported Phred probabilities with a measured error rate, which this test does not do.

## 5. Test 2: real SRA data

This test does not use a truth set, so no file in this section can show that a call is correct. The aim is to find calls that deserve doubt.

| File in `test2_sra_real/` | Normal | Alert | Action | What NOT to conclude |
| --- | --- | --- | --- | --- |
| `SRR2584863_dv.vcf.gz` (raw calls) | No heterozygous genotypes; most `RefCall` and `NoCall` sites with low `VAF` | Any heterozygous genotype, or many discarded sites in the [review list](#6-manual-review-in-igv) | Heterozygous: confirm that `--haploid_contigs` matches the `.fai`. Discarded sites: see [intermediate allele fractions](#when-allele-fractions-are-intermediate) | **Zero heterozygous calls does not prove a pure sample.** It only shows that haploid mode was applied. There is no "correct" number of `RefCall` sites either |
| `SRR2584863_dv.haploid.vcf.gz` | Calls with `GT = 1`, most of them `PASS` and a few `Repeat` | Far more variants than expected for a close reference | Confirm sample identity and reference before reading individual variants | Passing the filters does not validate a variant. `Repeat` does not mean false either: short reads alone cannot confirm the call |
| `SRR2584863_dv.haploid.variants.tsv` | `VAF` of at least 0.90 | `VAF` below 0.85, or `DP` well above the mean | Suspect a collapsed repeat, prophage or insertion sequence (IS); inspect in IGV | High depth is not stronger evidence if reads from several copies pile up at one site |
| `SRR2584863_dv.haploid.stats.txt` | Counts that match the summary | Unexpected excess of indels or multiallelic sites | Review those sites first | **Do not use the human Ti/Tv of about 2.1 as a filter.** There is no fixed expected value for bacteria, and few variants make the ratio unstable |
| `SRR2584863_dv.visual_report.html` | One `VAF` peak near 1.0 | A second peak, or a long low-quality tail | Use it as an overview, then go to the tables | Aggregate plots do not replace checking individual sites |

### When allele fractions are intermediate

Haploid mode hides mixtures from the genotype column and from the final calls. A variant carried by part of the reads is discarded as `RefCall`, `NoCall` or `PASS` with a low `GQ`, so **a mixed sample can give a short and clean list of final variants**. The warning sign is a long review list. In a simulated mixture at 60× depth, that list held 98% of the SNPs present in 30–80% of the reads, and about half of those present in 20%.

Common explanations are:

- contamination or a mixture of strains;
- reads from similar repeats mapped to the same place;
- multicopy regions or plasmids;
- a subpopulation carrying the variant;
- the edge of a large deletion, or of a mobile element inserted in the sample. Several sites within a few dozen bases, next to clipped reads, point to this.

If many sites are affected, check sample purity with a dedicated tool such as Kraken2 or ConFindr before reporting variants. Neither is part of this pipeline.

### Structural changes are not reported

DeepVariant and `bcftools` look for SNPs and short indels. A large deletion, a new copy of a mobile element or a rearrangement is in none of the lists of the report, although such changes are common in bacteria. In the BAM file they show as a region without reads, or as many reads clipped at the same position. This sample has both:

- **A deletion.** No read covers positions 3,895,001 to 3,901,452. These 6.5 kb include the gene *rbsB* and follow a copy of IS150. The LTEE populations lost the ability to use ribose through deletions of this kind ([Cooper et al., 2001](#10-references)). The only call that `bcftools` makes and DeepVariant does not, at 3,901,455, is next to the edge of the deletion, so it is probably an artefact.
- **An insertion.** At position 4,613,019, reads are clipped on both sides, as they are next to a new copy of a mobile element. Most of the `RefCall` and `NoCall` sites in the review list are within 40 bp of it.

To find such changes, use a tool made for them. The LTEE authors used breseq ([Deatherage & Barrick, 2014](#10-references)).

## 6. Manual review in IGV

[`review_sites_sra.sh`](../sra_test/scripts/review_sites_sra.sh) selects the doubtful final calls of Test 2, and the discarded candidates with `DP ≥ 10` and `VAF ≥ 0.20`:

| Category | Rule | Question to answer |
| --- | --- | --- |
| `PASS_lowVAF` | Final call with `VAF < 0.85` | Is this accepted call real? |
| `PASS_repeat` | Final call in a repeat | Do the reads belong here? Look at `MEAN_MAPQ` and `MAPQ0_READS` |
| `PASS_lowGQ` | Called, but removed because `GQ < 20` | Is this a real variant with weak evidence, or a mixture? |
| `RefCall`, `NoCall` | Judged to be reference | Did the model reject something real, or is this a mixture? |

Two kinds of site are not listed. Accepted variants with `VAF` between 0.85 and 0.90 are in the `.variants.tsv` table. Calls removed because `DP < 10` have too few reads to judge.

| File | Use |
| --- | --- |
| `SRR2584863_review_sites.tsv` | Table of sites with depth, `VAF`, mean `MAPQ` and number of `MAPQ = 0` reads |
| `SRR2584863_review_sites.bed` | The same sites as 100 bp-flanked regions, to load as an IGV track |
| `SRR2584863_igv_batch.txt` | IGV script that opens each site and saves a snapshot |

- **Normal:** a short list concentrated in regions known to be difficult.
- **Alert:** many ambiguous sites spread across the genome, which is what a mixed sample looks like.

### Steps

1. In IGV Desktop, choose **Tools > Run Batch Script** and select the `_igv_batch.txt` file. It loads the reference, BAM and raw VCF, and saves images in `runs/<RUN_ID>/sra_test/output/review/snapshots/`.
2. The script contains absolute paths from the machine that ran the pipeline. On another computer, load the reference, BAM and `.bed` file by hand.
3. Compare each site with the checklist below.

| What you see | What it suggests |
| --- | --- |
| Long run of a single base | Homopolymer; indels here are less reliable |
| Many `MAPQ = 0` reads | Repeated sequence; the read origin is ambiguous |
| Many soft-clipped read ends at one position | Large indel, IS element or structural change |
| Variant supported by one strand only | Possible sequencing or alignment artefact |
| Both alleles well supported across the region | Mixture, or a collapsed repeat |

Record a decision for each site (keep, mask or discard) and the reason for it.

**What NOT to conclude:** a site on the list is not automatically a false positive. It needs human judgement before being reported.

## 7. DeepVariant vs. bcftools

`comparison_dv_vs_bcftools/` splits the final calls of both tools by exact match of position and alleles.

| File | Contents |
| --- | --- |
| `shared.vcf` | Variants found by both |
| `only_deepvariant.vcf` | Variants found only by DeepVariant |
| `only_bcftools.vcf` | Variants found only by `bcftools` |

- **Normal:** strong agreement on isolated, well-covered SNPs, with differences limited to indels or low-`MAPQ` regions.
- **Alert:** widespread disagreement, especially on isolated SNPs.

**What NOT to conclude:** agreement does not prove that both are right. The two callers read the same BAM and reference, so they can repeat the same alignment error.

### Normalization and remaining differences

The same indel can often be written at more than one position. Without a common notation, one variant could be counted as two disagreements. `global_summary.sh` therefore runs `bcftools norm` on both call sets before intersecting them, and on the calls and the truth set of Test 1. This left-aligns indels, and splits multiallelic sites and blocks of neighbouring changes. Callers such as FreeBayes write two close SNPs as one block, which would otherwise count as an error although it is right. A block that mixes an indel with other changes can be split in more than one way, so it may still look different.

The three files above contain the normalized records. An indel may therefore appear there at a different position than in `SRR2584863_dv.haploid.vcf.gz`, which keeps DeepVariant's original notation. They also include the calls in repeats, which the report counts apart.

Before inspecting a difference in IGV, check whether the other caller found the variant and its **filter** removed it. The two filters are not equivalent:

| Calls | Filter |
| --- | --- |
| DeepVariant | `PASS`, `DP ≥ 10`, `GQ ≥ 20` |
| `bcftools` | `QUAL ≥ 20`, `DP ≥ 10` |

Even `DP` differs: DeepVariant ignores reads with a `MAPQ` below 5, and `bcftools` counts them.

## 8. Sharing and archiving a run

### Verify that report files are intact

```bash
cd runs/<RUN_ID>/report
sha256sum -c MANIFEST.sha256
```

Every line should end in `OK`. This shows that files have not changed since the report was created. It says nothing about whether the results are correct.

### Verify the inputs

```bash
cd runs/<RUN_ID>
sha256sum -c checksums_inputs.sha256
```

Paths in this file are relative to the run folder, so run the command from there, also for the copy in `report/INPUT_CHECKSUMS.sha256`. Reference genomes and raw reads live in the shared cache outside the run folder: if the cache was refreshed or the run folder was moved, those lines fail.

### Compare two runs

```bash
./compare_runs.sh runs/<RUN_A> runs/<RUN_B>
```

Use this command to test reproducibility, and do not compare the two manifests: reports contain timestamps and file paths that differ on every run. `compare_runs.sh` ignores VCF headers and compares the variant records and key metrics. It takes the sample name from `run_metadata.txt`, and a file that cannot be read counts as a failure.

So far, repeated runs on one machine have given identical records, also with the neural networks limited to the AVX2 instructions of older processors. No run on a different computer has been compared yet.

If a comparison fails, look for the first cause in this order:

1. missing files, for example from a run that did not finish;
2. different input hashes in `checksums_inputs.sha256`;
3. different versions or parameters in `run_metadata.txt`.

**What NOT to conclude:** a reproducible result is not necessarily a correct one. The same mistake can be repeated exactly.

### Before publishing a run folder

`run_metadata.txt`, `commands.log` and the IGV script record the host name or absolute paths of your machine. Review them before making a run public.

## 9. What this evaluation supports

**It can support** that DeepVariant 1.10.0 runs on CPU for a genome of this size, that the workflow yields haploid calls, that planted SNPs can be recovered in a controlled setting, and that results can be checked for reproducibility.

**It cannot support** a claim of accuracy on real bacterial samples, superiority over another caller, or validity for other strains and distant references.

Closing that gap requires a real or realistic truth set, a control without `--haploid_contigs`, and normalized comparisons with tools established in bacterial genomics such as Snippy, FreeBayes, `bcftools` and GATK. These are listed in the [roadmap](../README.md#roadmap).

## 10. References

1. Poplin, R., Chang, P.-C., Alexander, D., Schwartz, S., Colthurst, T., Ku, A., Newburger, D., Dijamco, J., Nguyen, N., Afshar, P. T., Gross, S. S., Dorfman, L., McLean, C. Y., & DePristo, M. A. (2018). A universal SNP and small-indel variant caller using deep neural networks. *Nature Biotechnology*, 36(10), 983–987. <https://doi.org/10.1038/nbt.4235>
2. Bush, S. J., Foster, D., Eyre, D. W., Clark, E. L., De Maio, N., Shaw, L. P., Stoesser, N., Peto, T. E. A., Crook, D. W., & Walker, A. S. (2020). Genomic diversity affects the accuracy of bacterial single-nucleotide polymorphism-calling pipelines. *GigaScience*, 9(2), giaa007. <https://doi.org/10.1093/gigascience/giaa007>
3. Tenaillon, O., Barrick, J. E., Ribeck, N., Deatherage, D. E., Blanchard, J. L., Dasgupta, A., Wu, G. C., Wielgoss, S., Cruveiller, S., Médigue, C., Schneider, D., & Lenski, R. E. (2016). Tempo and mode of genome evolution in a 50,000-generation experiment. *Nature*, 536(7615), 165–170. <https://doi.org/10.1038/nature18959>
4. Cooper, V. S., Schneider, D., Blot, M., & Lenski, R. E. (2001). Mechanisms causing rapid and parallel losses of ribose catabolism in evolving populations of *Escherichia coli* B. *Journal of Bacteriology*, 183(9), 2834–2841. <https://doi.org/10.1128/JB.183.9.2834-2841.2001>
5. Deatherage, D. E., & Barrick, J. E. (2014). Identification of mutations in laboratory-evolved microbes from next-generation sequencing data using *breseq*. *Methods in Molecular Biology*, 1151, 165–188. <https://doi.org/10.1007/978-1-4939-0554-6_12>
