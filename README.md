# DeepVariant Workflow for *Escherichia coli*

![DeepVariant 1.10.0](https://img.shields.io/badge/DeepVariant-1.10.0-4a4a4a)
![Docker: digest-pinned](https://img.shields.io/badge/Docker-digest--pinned-4a4a4a)
![Conda: dv-ecoli-repro](https://img.shields.io/badge/Conda-dv--ecoli--repro-4a4a4a)
![Shell: Bash](https://img.shields.io/badge/Shell-Bash-4a4a4a)
[![License: MIT](https://img.shields.io/badge/License-MIT-4a4a4a)](LICENSE)

A reproducible Bash pipeline that runs Google DeepVariant, a variant caller trained on human genomes, on a haploid bacterium.
It scores the calls against a known synthetic truth set, then compares them with `bcftools` on real Illumina data.

> **Experimental, off-label use.** DeepVariant's pretrained models were built for diploid human samples. This repository evaluates how the tool behaves on *E. coli*; it is not a validated bacterial or clinical pipeline.

## How it works

```mermaid
flowchart TD
    CFG["config.sh<br/>versions, seeds, thresholds"] --> RUN["run_all.sh<br/>creates runs/RUN_ID/"]

    RUN --> SYN
    RUN --> SRA

    subgraph SYN["Test 1: synthetic_test/ (known truth)"]
        S1["Trim K-12 reference<br/>to 100 kb"] --> S2["Inject SNPs and<br/>simulate reads"]
        S2 --> S3["bwa mem"]
        S3 --> S4["DeepVariant<br/>haploid mode"]
        S4 --> S5["Filter, mark repeats,<br/>ploidy 1"]
    end

    subgraph SRA["Test 2: sra_test/ (real reads)"]
        R1["Fetch SRR2584863<br/>and REL606"] --> R2["fastp"]
        R2 --> R3["bwa mem"]
        R3 --> R4["DeepVariant<br/>haploid mode"]
        R3 --> R5["bcftools call<br/>--ploidy 1"]
        R4 --> R6["Filter, mark repeats, ploidy 1,<br/>list sites for IGV"]
    end

    S5 --> SUM["global_summary.sh<br/>runs/RUN_ID/report/"]
    R5 --> SUM
    R6 --> SUM
    SUM --> CMP["compare_runs.sh<br/>run A vs. run B"]
```

| | Test 1: synthetic | Test 2: real data |
| --- | --- | --- |
| **Question** | Does the haploid workflow recover variants we planted? | How does it behave on real sequencing noise, and where does it disagree with `bcftools`? |
| **Reference** | *E. coli* K-12 MG1655, `NC_000913.3`, first 100 kb | *E. coli* B REL606, `CP000819.1`, full chromosome |
| **Reads** | Simulated 2×150 bp (`wgsim`) | `SRR2584863`, Illumina 2×150 bp |
| **Evidence** | TP, FP, FN, precision, recall and F1 | Concordance, allele fractions and manual review; no truth set |

The real sample is clone REL7179B of the Long-Term Evolution Experiment (LTEE) with *E. coli*, isolated from population Ara-3 after 15,000 generations. REL606 is the ancestor of the experiment. [The guide](docs/GUIDE.md#the-sample-of-test-2) gives its archive records.

## Engineering and reproducibility highlights

- **Pinned software.** `environment.yml` fixes the version of every tool it lists, and `conda-linux-64.lock` fixes every package, their dependencies included. `config.sh` pins the DeepVariant image by SHA256 digest, so a moved tag cannot change the caller.
- **Controlled sources of variation.** Mutation and read simulation use seed `42`, `fastp` runs on one thread to keep read order stable, `bwa mem` uses a fixed batch size (`-K 100000000`), and FASTQ files are compressed without timestamps (`gzip -n`).
- **Contained execution.** DeepVariant runs as the calling user (`--user "$(id -u):$(id -g)"`) instead of root. Reference and BAM mounts are read-only (`:ro`), and `MPLCONFIGDIR=/tmp` keeps Matplotlib from needing a writable home directory.
- **Isolated runs.** Each execution gets its own `runs/<RUN_ID>/` folder, created atomically, with a private copy of the reference genome. The pipeline refuses to reuse an existing folder. A run ID, like an SRA ID (`--sra-id` or `SRA_ID`), may contain letters, digits, `.`, `_` and `-`, and must start with a letter or digit.
- **Safe shared cache.** Downloads and indexing are serialized with `flock`, and files are renamed into place only when complete, so parallel runs can share one cache. Indexes are rebuilt when they do not match their FASTA, and a complete cache may be read-only.
- **Audit trail.** Every run stores its tool versions and parameters (`run_metadata.txt`), the commands of each step (`commands.log`), input hashes (`checksums_inputs.sha256`) and report hashes (`report/MANIFEST.sha256`). Failed and interrupted runs are recorded as such, and both hash files can be checked with `sha256sum -c`.
- **A testable reproducibility claim.** `compare_runs.sh` diffs variant records and key metrics between two runs, and exits non-zero if anything differs.

## Quick start

**Requirements:** Linux x86-64, Conda (or Mamba), Docker usable without `sudo`, and `flock` (part of `util-linux`). The DeepVariant image is a download of about 2 GB.

### 1. Set up

```bash
git clone https://github.com/MadeIH/Deepvariant-workflow-for-Escherichia-coli.git
cd Deepvariant-workflow-for-Escherichia-coli
conda create --name dv-ecoli-repro --file conda-linux-64.lock
conda activate dv-ecoli-repro
```

The lockfile installs the exact packages that were tested. To change a dependency, edit `environment.yml`, then rebuild the lockfile:

```bash
conda env create --name dv-ecoli-update --file environment.yml
conda list --name dv-ecoli-update --explicit --md5 > conda-linux-64.lock
```

### 2. Run the synthetic test

This is the fastest way to check an installation. It takes a few minutes at most once the image is downloaded, and uses the reference already in the repository.

```bash
./run_all.sh --run-id demo_A --skip-sra
cat runs/demo_A/report/summary_metrics_report.txt
```

The summary ends with a `[WARNING]` listing missing Test 2 files. That is expected with `--skip-sra`.

### 3. Check that it reproduces

```bash
./run_all.sh --run-id demo_B --skip-sra
./compare_runs.sh runs/demo_A runs/demo_B
```

### 4. Run the full evaluation

This adds Test 2, which downloads the reads from NCBI SRA on first use. Allow about 1 GB of disk space for the cached reads and one run, plus about 0.5 GB for each further run.

```bash
./run_all.sh --run-id full_A
./run_all.sh --run-id full_B
./compare_runs.sh runs/full_A runs/full_B
```

Two run folders can be compared when they include the same tests. `compare_runs.sh` stops with an error if one skipped a test that the other ran.

| `run_all.sh` option | Effect |
| --- | --- |
| `--run-id NAME` | Names the run folder (default: UTC timestamp) |
| `--skip-synthetic` / `--skip-sra` | Skips Test 1 / Test 2 |
| `--force-download` | Downloads references and reads again, even if cached |

## Reading the results

Start with `runs/<RUN_ID>/report/summary_metrics_report.txt`. The **[Interpretation Guide](docs/GUIDE.md)** explains how to read the report: what looks normal, what should worry you, what to do next, and what the output does *not* prove.

## Repository layout

```text
.
├── config.sh                  # Versions, seeds, thresholds and paths
├── environment.yml            # Direct dependencies and their versions
├── conda-linux-64.lock        # Exact packages of the dv-ecoli-repro environment
├── run_all.sh                 # Runs every step into runs/<RUN_ID>/
├── global_summary.sh          # Builds the consolidated report
├── compare_runs.sh            # Checks two runs for identical results
├── lib/
│   ├── alignments.sh          # Checks on alignments
│   ├── cache.sh               # Locking and atomic installation of cached files
│   ├── checksums.sh           # Input hashes of a run
│   ├── cli.sh                 # Command line validation
│   ├── deepvariant.sh         # DeepVariant image, input mounts and container
│   ├── find_repeats.py        # Repeats of a reference, where calls are not reliable
│   ├── paths.sh               # Path resolution
│   ├── run_metadata.sh        # Scope and settings of a run, written and read back
│   ├── steps.sh               # Step execution, failures and signals
│   └── variants.sh            # From DeepVariant calls to the final haploid calls
├── .github/workflows/ci.yml   # ShellCheck, regression and unit tests
├── docs/
│   ├── GUIDE.md               # How to interpret the results
│   └── ADR-001-orchestrator-scope.md  # Why the orchestrator is Bash
├── synthetic_test/
│   ├── scripts/               # Test 1 steps and the SNP injector
│   └── input/                 # K-12 genome; the 100 kb trim is created here
├── sra_test/
│   ├── scripts/               # Test 2 steps
│   └── input/                 # REL606 genome; indexes and SRA reads are cached here
├── tests/
│   ├── test_regressions.sh    # Fast script tests; no Docker image needed
│   ├── test_*.py              # Unit tests for the Python helpers
│   ├── cases/                 # Test functions, grouped by topic
│   └── fixtures/              # Generator for the test inputs
└── runs/<RUN_ID>/             # Created at run time, not part of the repository
    ├── run_metadata.txt
    ├── commands.log
    ├── checksums_inputs.sha256
    ├── logs/                  # One log per step
    ├── synthetic_test/        # Test 1 working files
    ├── sra_test/              # Test 2 working files
    └── report/                # Consolidated deliverables
```

Only the two full reference genomes are versioned. Indexes, the trimmed reference, simulated reads, alignments and results are generated, so to run a single step by hand, run the steps before it first.

Every step script can also run on its own; use `--help` to see its options. The consolidated report is only built for run folders, with `./global_summary.sh --run-dir runs/<RUN_ID>`.

## Configuration

Defaults live in [`config.sh`](config.sh). Override any of them with an environment variable, without editing the file:

```bash
MAX_THREADS=4 FILTER_MIN_DP=15 ./run_all.sh --run-id stricter_depth
```

| Variable | Default | Purpose |
| --- | --- | --- |
| `DEEPVARIANT_VERSION`, `DEEPVARIANT_DIGEST` | `1.10.0`, `sha256:962e5a83…` | Exact caller image; change both together |
| `DEEPVARIANT_MODEL_TYPE` | `WGS` | Pretrained model |
| `MAX_THREADS` | `8` | Upper limit on CPU threads and DeepVariant shards |
| `FASTP_THREADS` | `1` | Keep at `1` for a stable read order |
| `BWA_BATCH_BASES` | `100000000` | Fixed `bwa mem -K` batch size |
| `SRA_ID`, `SRA_REF_ACCESSION` | `SRR2584863`, `CP000819.1` | Reads and reference genome of Test 2; each is downloaded once and cached under its own name |
| `MUT_SEED`, `WGSIM_SEED` | `42`, `42` | Seeds for SNP injection and read simulation |
| `FILTER_MIN_DP`, `FILTER_MIN_GQ` | `10`, `20` | Minimum depth and genotype quality for final DeepVariant calls |
| `BCFTOOLS_MIN_QUAL` | `20` | Minimum `QUAL` for `bcftools` calls, which also use `FILTER_MIN_DP` |
| `SRA_MARKDUP` | `no` | Set to `yes` to mark duplicates with `samtools markdup` |

## Tests

With the Conda environment active, run both suites after changing a script. They generate their own inputs and need neither Docker nor network access.

Regression tests for the Bash scripts:

```bash
./tests/test_regressions.sh
```

Unit tests for the Python helpers, standard library only:

```bash
python3 -m unittest discover --start-directory tests
```

[GitHub Actions](.github/workflows/ci.yml) runs both suites (the unit tests also with `python3 -O`) and ShellCheck on every pull request and on every push to `main`.

## Scope and caveats

- **No diploid control.** The pipeline does not run DeepVariant without `--haploid_contigs`, so the effect of that option is taken from its documentation, not measured here.
- **The synthetic test checks mechanics, not real-world accuracy.** It contains SNPs only. `wgsim` does not reproduce the systematic errors of a real sequencer, and it gives every base the same quality, although base quality is one of the inputs of DeepVariant.
- **Small variants only.** DeepVariant and `bcftools` look for SNPs and short indels. Large deletions, new copies of mobile elements and rearrangements are out of scope, and the report does not list them although this sample has some. The guide shows [where to look](docs/GUIDE.md#structural-changes-are-not-reported).
- **Agreement is not truth.** Test 2 does not use a truth set. DeepVariant and `bcftools` also read the same BAM, so they can share alignment errors.
- **Repeats are counted apart.** Short reads cannot be placed with certainty in about 3.5% of an *E. coli* genome. Calls there are marked `Repeat` and left out of the counts, because agreement between callers does not confirm them either.
- **The callers are filtered differently.** Both call sets are normalized with `bcftools norm` before they are compared, but their quality filters are not equivalent. The guide explains [how to read the remaining differences](docs/GUIDE.md#normalization-and-remaining-differences).
- **One sample, one close reference.** Results do not transfer automatically to other strains, coverages or more distant references.
- **Reproducibility was checked on one machine.** Repeated runs give identical records there, with 1, 2 or 4 shards in Test 1, and on the real sample also with the neural networks limited to the AVX2 instructions of older processors. No run on a different computer has been compared yet.
- **One machine, no resume.** Bash runs the steps one after another, and a failed run starts over. [ADR-001](docs/ADR-001-orchestrator-scope.md) records why, and when to move to a workflow manager.

## Related work

DeepVariant has been evaluated on bacteria before, with earlier versions:

- **Bush et al. (2020)** [[2]](#references) compared 209 pipelines on real Illumina reads of bacteria. One that used DeepVariant had the highest mean precision, but comparatively low recall. The authors expected to have underestimated DeepVariant: its model was trained on human data, and there were not enough bacterial truth sets to train another.
- **Hall et al. (2024)** [[4]](#references) compared callers on Oxford Nanopore reads of 14 bacterial species. With the most accurate basecalling model, Clair3 and DeepVariant beat the traditional callers, and even Illumina sequencing.
- **Olson et al. (2015)** [[5]](#references) reviewed how to evaluate variant callers on microbes. They recommend validating a caller on microbial data even if it was validated on human data, repeating simulations with different seeds, and reporting the uncertainty of each metric.

This repository looks at DeepVariant 1.10.0 in haploid mode, with Illumina reads of *E. coli*, and at whether its results can be reproduced.

## Roadmap

- [ ] Add a control run without `--haploid_contigs`
- [ ] Add indels to the synthetic benchmark (`artificialmutation.py --with-indels` already generates them)
- [ ] Compare against Snippy, FreeBayes and GATK
- [ ] Publish a release with a DOI

## How to cite

Use **Cite this repository** on GitHub, which reads [`CITATION.cff`](CITATION.cff), and give the commit you ran (`git rev-parse HEAD`), because there is no release with a DOI yet. Please cite the tools and the data too:

| Used for | Tool or data | Reference |
| --- | --- | --- |
| Variant calling | DeepVariant | [[1]](#references) |
| Variant calling, BAM and VCF files | BCFtools and SAMtools | [[6]](#references) |
| Alignment | BWA-MEM | [[7]](#references) |
| Quality control | fastp | [[8]](#references) |
| Manual review | IGV | [[9]](#references) |
| Read simulation | wgsim | <https://github.com/lh3/wgsim> |
| Download of the reads | SRA Toolkit | <https://github.com/ncbi/sra-tools> |
| Reference of Test 1 | K-12 MG1655, `NC_000913.3` | [[10]](#references) |
| Reference of Test 2 | B REL606, `CP000819.1` | [[11]](#references) |
| Reads of Test 2 | `SRR2584863` | [[3]](#references) |
| Repeats of a genome | The rule behind `lib/find_repeats.py` | [[3]](#references) |

## References

1. Poplin, R., et al. (2018). A universal SNP and small-indel variant caller using deep neural networks. *Nature Biotechnology*, 36(10), 983–987. <https://doi.org/10.1038/nbt.4235>
2. Bush, S. J., et al. (2020). Genomic diversity affects the accuracy of bacterial single-nucleotide polymorphism-calling pipelines. *GigaScience*, 9(2), giaa007. <https://doi.org/10.1093/gigascience/giaa007>
3. Tenaillon, O., et al. (2016). Tempo and mode of genome evolution in a 50,000-generation experiment. *Nature*, 536(7615), 165–170. <https://doi.org/10.1038/nature18959>
4. Hall, M. B., et al. (2024). Benchmarking reveals superiority of deep learning variant callers on bacterial nanopore sequence data. *eLife*, 13, RP98300. <https://doi.org/10.7554/eLife.98300>
5. Olson, N. D., et al. (2015). Best practices for evaluating single nucleotide variant calling methods for microbial genomics. *Frontiers in Genetics*, 6, 235. <https://doi.org/10.3389/fgene.2015.00235>
6. Danecek, P., et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*, 10(2), giab008. <https://doi.org/10.1093/gigascience/giab008>
7. Li, H. (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv*. <https://doi.org/10.48550/arXiv.1303.3997>
8. Chen, S., et al. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884–i890. <https://doi.org/10.1093/bioinformatics/bty560>
9. Robinson, J. T., et al. (2011). Integrative genomics viewer. *Nature Biotechnology*, 29(1), 24–26. <https://doi.org/10.1038/nbt.1754>
10. Blattner, F. R., et al. (1997). The complete genome sequence of *Escherichia coli* K-12. *Science*, 277(5331), 1453–1462. <https://doi.org/10.1126/science.277.5331.1453>
11. Jeong, H., et al. (2009). Genome sequences of *Escherichia coli* B strains REL606 and BL21(DE3). *Journal of Molecular Biology*, 394(4), 644–652. <https://doi.org/10.1016/j.jmb.2009.09.052>

## License

Released under the [MIT License](LICENSE).
