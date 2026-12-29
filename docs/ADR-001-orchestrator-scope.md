# ADR-001: Bash stays the orchestrator at the current scope

- **Status:** Accepted
- **Date:** 2026-12-29

## Context

The pipeline answers one question: how does DeepVariant behave on *E. coli*, and can the result be reproduced? A run processes one synthetic benchmark and one SRA sample on one machine.

`run_all.sh` calls the step scripts one after another. Shared behaviour lives in `lib/`: locking of the download cache, step logging, recording of failures and interruptions, input checksums and container handling.

## Decision

Keep Bash as the orchestrator. Do not adopt a workflow manager while the pipeline stays within the scope above.

The reasons:

- A clone, the Conda lockfile and Docker are enough to run it. Nextflow would add a Java runtime and its own language; Snakemake would add its own packages and rule files to the environment.
- The steps form a short, mostly linear chain, so there is little for a scheduler to plan.
- What the evaluation needs, traceability and reproducibility, is already covered: isolated run folders, recorded versions, parameters and hashes, and `compare_runs.sh`.

## Consequences

Accepted limits:

- **No resume.** A failed or interrupted run starts again in a new run folder. Only the downloaded files and their indexes are reused.
- **No parallel steps.** Test 1 and Test 2 run one after the other. Parallelism is limited to the threads and shards inside each tool.
- **One sample per run**, set with `SRA_ID`.
- **One machine.** There is no support for cluster schedulers.
- Retries, logging and cleanup are our own code, and need their own tests.

To keep a later migration affordable, every step stays a separate script that takes its inputs and outputs as options. Each one can then become a process or a rule without rewriting what it does.

## When to revisit

Move to Nextflow or Snakemake when any of these becomes a requirement:

1. Cohorts: more than three samples or strains in one analysis.
2. Resuming from a failed step, reusing the outputs whose inputs did not change.
3. Running independent steps in parallel, such as Test 1 and the branches of Test 2.
4. Running on an HPC cluster or a job queue such as SLURM.

Extending `lib/` to cover any of these would mean writing a workflow manager of our own.

## Alternatives considered

Nextflow and Snakemake. Both provide the four capabilities listed above, and both cost more to install, learn and maintain than the current scope justifies.
