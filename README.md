# Pneumococcal transmission direction inference

Code and source data accompanying the manuscript **The potential of phylogenetic inference to reveal the direction of pneumococcal transmission from cross-sectional carriage samples**.

## Reproduce the main numerical results and figures

The supplied aggregate ancestry data allow reproduction of the empirical pair-level results, Figure 2 and Figure 3 without raw sequencing reads, a cluster, or a Phyloscanner installation. From the repository root, using Python 3 in a virtual environment:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r environment/requirements-validation.txt
python reproduce.py
```

`reproduce.py` writes to `reproduced/` by default (or a directory specified with `--outdir`). It regenerates the empirical results from the 13 ancestry summaries, both Figure 2 panels, the per-pair exact binomial tests, and Figure 3 from 160 simulated runs. It checks all empirical pair-level summary columns against the supplied reference table, compares both Figure 3 numerical tables within floating-point tolerance, and verifies the reference genome checksum. Existing source data are not overwritten.

To regenerate the earlier sequencing-parameter heatmap as well, run `python reproduce.py --legacy`. That dataset is a recovered subset of the historical simulations, not a complete reconstruction of the earlier experiment.

## Repository structure

| Directory | Contents |
| --- | --- |
| `empirical/` | Empirical processing and ancestry summary scripts; historical workflow notes |
| `simulations/population_genealogies/` | Controlled genealogy simulations, generation and mapping scripts, and SLURM launchers |
| `simulations/sampling_and_sequencing/` | Historical sampling and sequencing workflows and example configurations |
| `source_data/figure2/` | Pseudonymised empirical ancestry summaries, putative directions, pair-level reference table and provenance |
| `source_data/figure3/` | 120 mutation-sweep per-seed summaries and 40 original 100× ancestry summaries, with pooled and per-seed reference tables |
| `source_data/sampling_and_sequencing/` | Recovered historical aggregate data |
| `figures/` | Original figure-generation scripts |
| `reference/` | KK0981 reference genome (AP017971.1) |
| `environment/` | Validation dependencies and Phyloscanner software provenance |
| `validation/` | Previously regenerated numerical outputs and release validation report |

## Empirical results

Sample labels use `SAMPLE_NN` (with historical suffixes where present); the two-digit study labels and all putative source–recipient assignments are preserved, including the corrected 14–16 and 15–17 pairs. No laboratory identifier mapping or raw participant sequencing reads are provided. These are pseudonyms, not a claim of irreversible anonymisation. The numbers and classifications of trees are unchanged.

The 13 ancestry-summary CSVs were transcribed from the original Phyloscanner output recovered from archived analyses and corrected reruns, then pseudonymised. They are not byte-identical copies. Source archive/member names are recorded in `source_data/figure2/summary_provenance.csv`.

For the empirical results alone:

```bash
python empirical/summarise_empirical_pairwise_portable.py \
  source_data/figure2/relationship_summaries \
  --directions source_data/figure2/directions.txt \
  --outdir reproduced/empirical
```

The portable summary script accepts both suffixed and unsuffixed sample identifiers; the historical analysis version is retained with anonymised examples. The checked results are 18,070 evaluated trees, 1,679 directional trees, 1,042 supporting the putative direction, 637 opposing it, and 9 of 13 concordant pairs. Nine pairs have nominal two-sided exact binomial p-values below 0.05 (seven concordant and two reverse). These tests are nominal, not adjusted for dependence among windows or multiple testing.

### Individual figure commands

```bash
mkdir -p reproduced/figure2/barplot reproduced/figure2/scatter
python figures/make_figure3_barplot.py \
  source_data/figure2/per_pair_summary_13pairs.csv \
  --outdir reproduced/figure2/barplot
python figures/make_concordance_scatter.py \
  source_data/figure2/per_pair_summary_13pairs.csv \
  --outdir reproduced/figure2/scatter
python figures/plot_figure3.py \
  --mutation-per-seed source_data/figure3/mutation_by_structure_per_seed.csv \
  --hundred-x-zip source_data/figure3/figure3_inputs.zip \
  --outdir reproduced/figure3
```

`make_figure3_barplot.py` retains its historical filename; it generates Figure 2A in the current manuscript. Generated figure files are deliberately excluded from the repository in accordance with the journal submission checklist. The supplied scripts regenerate them locally; pixel-identical rendering across platforms is not guaranteed.

## Principal simulations

The main simulation framework varies population genealogy and phylogenetic signal:

- BN1: single-lineage transmission bottleneck.
- BN5: five-lineage transmission bottleneck.
- T99: 99% representation of the transmitted founder clade in the sampled source.
- CA_32v32_DAY0: independently sampled descendants of shared ancestral founders, without direct transmission. Support for the nominal source-to-recipient orientation in this condition is not transmission accuracy.

Baseline substitution rate: 1.38 × 10⁻⁶ substitutions per site per year. Multipliers: 1, 10, 100 and 1000. Replicates: seeds 1034–1043. Error-free 10-kb reads, approximately 100× source and 50× recipient coverage. The independent 100× experiment contains 40 runs; the subsequent sweep adds 120 runs at 1×, 10× and 1000×. The two sets of generation scripts are preserved separately to retain the original rate indexing and seeds. See [workflow execution notes](simulations/population_genealogies/README.md) for directory conventions, inputs, software and launchers.

The numerical source tables for the 160 principal runs are supplied; the 100× experiment also includes its 40 original host-relationship summary files. The preliminary single-replicate explorations are represented by their recovered generator and launcher code, not independently verified source tables.

## Earlier sampling and sequencing simulations

The recovered aggregate table covers 32 combinations: sampling times 5, 10, 30 and 90 days; read lengths 100, 200 and 250 bp; coverage 30, 100, 200 and 400×; one to four replicates per combination. It does not cover all parameter ranges described in the earlier simulation Methods. The historical heatmap can be generated with `python reproduce.py --legacy` or:

```bash
python figures/make_simulation_heatmaps.py \
  source_data/sampling_and_sequencing/aggregated_by_parameters.csv \
  --outdir reproduced/sampling_and_sequencing
```

The historical workflow scripts and recovered PacBio configuration examples are retained for transparency, but their inclusion does not establish that each is the exact production configuration for the reported results. Docker-internal paths and software installation paths are kept where they are part of the relevant environment. External data directories are configured using `BASE_DIR`, `DEP_DIR` or the script's arguments. Some historical dependencies, including custom images and input files, must be supplied separately.

## Empirical processing and external dependencies

The original empirical processing commands are retained with configurable paths and pseudonymised examples. `empirical/1_Raw_Data/data/pacbio_workflow.txt` is an exploratory command record (originally named with a `.py` extension), not an executable Python or shell pipeline. It contains alternative methods and failed exploratory commands. Do not execute it as a batch script. Raw data and participant-to-sample mappings must be obtained separately through the relevant data access process.

Historical tools include Phyloscanner, Python, R, samtools, minimap2, MAFFT, RAxML, Gubbins, Nextclade, Snakemake, ART, PBSIM, and others used in the original scripts. See individual scripts for command-line settings. The local Phyloscanner revision and repository URL are recorded in `environment/phyloscanner_local_version.txt`; identity with the original cluster installation is unverified. Cluster-specific paths have been replaced with user-configurable paths, without changing analysis parameters. Installation and execution of these historical workflows require compatible tools and data.

Reference: *Streptococcus pneumoniae* KK0981, accession AP017971.1. SHA256: `02d3af8de87ea95a079c7ff4a0dcaf697c7cc3d252fd7629fab52670ddb0c635`.

## Reproducibility scope

Verified on the sanitised release copy: empirical ancestry summaries to pair-level statistics; both Figure 2 panels; Figure 3 generation and both numerical source tables; the historical partial heatmap; reference genome integrity; Python and shell syntax for executable scripts. See `validation/release_validation.txt` for the checks and environment used. Previously generated numerical outputs are retained under `validation/`; generated image files are omitted from this release.

Not independently verified: end-to-end runs starting from raw empirical reads or simulated genomes; complete historical sequencing-simulation data; preliminary single-replicate result tables; exact production software environments; Figure 1 generation; pixel-identical rendering. The mutation-sweep SLURM launcher was reconstructed from recovered production settings and has been syntax-tested, not execution-tested. The older 100× launchers retained in the mutation-sweep directory are historical copies, not the drivers of the 120-run sweep.

## Citation and permissions

Please cite the accompanying manuscript when using this repository. A formal bibliographic citation can be added when the manuscript is published. Third-party software remains subject to its own licensing terms. A repository-wide open-source licence has not been assigned in this package; the authors should confirm it and the permission to release the pseudonymised source data before publishing. The repository does not include raw empirical sequencing data.
