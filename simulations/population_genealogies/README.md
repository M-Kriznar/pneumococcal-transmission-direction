# Historical genealogy workflows: execution notes

The fast reproduction path is `python reproduce.py` from the repository root. The following describes the recovered production-style workflows for users wishing to regenerate inputs and trees. These steps require substantial disk space and computation; they have not been independently execution-tested as a complete pipeline. Builders may remove temporary directories or FASTQs, so use a separate working copy. Original parameters, seeds, conditions and command-line flags have been retained.

## Software and paths

Use compatible Python 3 for generation, minimap2 and samtools for mapping, and the historical Phyloscanner environment (Python 2 tree-generation script, R analysis script, MAFFT and RAxML). The local Phyloscanner Git revision is recorded in `environment/phyloscanner_local_version.txt` at repository root; the production cluster revision is unconfirmed. The recovered SLURM launchers retain original resource requests and array layout; use `sbatch --partition YOUR_PARTITION` to override the historical `compute` partition.

Before submitting jobs, activate the necessary environment or set `PHYLOSCANNER_SETUP` to a shell script that prepares it. Historical modules included samtools 1.17. Set the following to **absolute paths** valid on the execution host (the scripts change directories during execution):

- `PHYLOSCANNER_DIR`: directory containing `phyloscanner_make_trees.py` and `phyloscanner_analyse_trees.R`.
- `REFERENCE_FASTA`: supplied `reference/KK0981.fasta` or an identical reference.
- `RUN_ROOT`: the appropriate experiment's `runs` directory, copied to shared storage when submitting from another system.

Logs from the recovered jobs use relative SLURM log filenames in the submission directory. The reconstructed sweep uses SLURM's default log naming. Set the scheduler output location with `sbatch --output` and `--error` if required.

## Main 100× replication (40 runs)

The workflow directory is `phyloscanner_four_condition_10seed_replication_v4/`. The builder expects a parent directory containing `reference.fasta` (a copy of KK0981). Set `BASE` to that directory. From a working copy of the repository root:

```bash
REPO="$PWD"
BASE="$REPO/simulation_work/base_v4"
mkdir -p "$BASE"
cp "$REPO/reference/KK0981.fasta" "$BASE/reference.fasta"
WORKFLOW="$REPO/simulations/population_genealogies/phyloscanner_four_condition_10seed_replication_v4"
bash "$WORKFLOW/build_replicates.sh" "$BASE"
bash "$WORKFLOW/map_locally.sh" "$WORKFLOW/runs"
```

The builder uses seeds 1034–1043, generating the four conditions BN1, BN5, T99 and CA_32v32_DAY0. It keeps the 1× and 10× rates preceding 100× to preserve the original random-number indexing. `map_locally.sh` produces and audits the BAM files. With the environment configured on the execution host, set `RUN_ROOT` to the corresponding runs directory and submit `run_four_condition_10seed.slurm`. After trees are generated, run `analyse_all_40.sh` with `RUN_ROOT` and `PHYLOSCANNER_DIR` set. The original R analysis settings are retained. The 40 saved relationship summaries are in `source_data/figure3/figure3_inputs.zip`.

## Mutation-rate sweep (120 runs)

Use the separate `mutation_by_structure_sweep_v4/` directory. Run `build_replicates.sh` with the same parent directory containing the reference; this version generates the 1×, 10× and 1000× runs, maps and audits BAMs, and removes FASTQs after its audit. It deliberately does not regenerate the authoritative 100× experiment. It creates `runs/mu_<rate>x/<condition>/seed_<seed>/`. The copied historical `map_locally.sh`, `run_four_condition_10seed.slurm` and `analyse_all_40.sh` in this directory are the earlier 100× variants, not the 120-run workflow; do not use them to drive this sweep.

Set `RUN_ROOT` to the sweep's `runs` directory and submit `run_mutation_by_structure_v4_reconstructed.slurm`. This is a reconstructed launcher, not a recovered original. For R analysis of its trees, `analyse_mutation_sweep_reconstructed.sh` applies the recovered 100× R invocation to the 120-run directory layout (syntax-tested only). The original 120-run numerical summary table is supplied in `source_data/figure3/mutation_by_structure_per_seed.csv`. See `figures/plot_figure3.py` for the exact downstream assembly of the 100× and other-rate results.

## Preliminary and additional scenarios

`best_case_mu_sweep_symmetric_v4/` contains the base generator and a recovered FASTQ regeneration script. The other `phyloscanner_*_v4/` directories contain generators and mapping scripts for intermediate bottlenecks, varying shared ancestry and source turnover; corresponding launchers are under `bottleneck_common_ancestor_v4/`, `confounding_v4_100x/`, `extreme_confounding_v4_100x/` and `symmetric_v4_errorfree/`. The `build_conditions.sh` scripts require a parent directory with the reference and the prior base generator's `sweep_output` genomes; inspect their explicit prerequisites before use. Their results are not all represented by the principal 160-run source tables. Do not treat these exploratory scripts as part of the four-condition replicated sweep.
