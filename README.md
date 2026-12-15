# Pneumococcal transmission direction inference

Code and source data for *The potential of phylogenetic inference to reveal the direction of pneumococcal transmission from cross-sectional carriage samples*.

## Reproduce the results

From the repository root, run these commands in Bash with Python 3 available.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r environment/requirements-validation.txt
python reproduce.py
```

The script uses the supplied ancestry summaries and simulation outputs to regenerate the empirical pair-level results, the nominal binomial tests, and Figures 2 and 3. It compares the regenerated tables with the supplied reference tables and checks the reference genome checksum. The quick start runs locally with the Python dependencies above.

Outputs go to `reproduced/` by default. To use `--outdir`, choose a directory outside `source_data/` so the supplied reference tables remain available for comparison. Run `python reproduce.py --legacy` to also regenerate the sequencing-parameter heatmap from the recovered subset.

## Source data

**Figure 2.** The 13 Phyloscanner relationship summaries were transcribed from archived analyses and corrected reruns. Sample labels were replaced with `SAMPLE_NN` pseudonyms, with historical suffixes where present. Tree counts, classifications and the final putative directions were retained, including the assignments for pairs 14–16 and 15–17. The raw PacBio reads and laboratory identifier key fall outside this release. See the [source archive and file names](source_data/figure2/summary_provenance.csv).

Of 18,070 evaluated trees, 1,679 were directional. Of those, 1,042 supported the putative direction and 637 supported the reverse. Nine of 13 pairs had majority support for the putative direction. The two-sided exact binomial p-values are nominal because the tests account for neither dependence between windows nor multiple comparisons.

**Figure 3.** The [100× experiment](source_data/figure3/figure3_inputs.zip) includes 40 original host-relationship summaries. The [mutation-rate sweep](source_data/figure3/mutation_by_structure_per_seed.csv) contributes 120 per-seed summaries at 1×, 10× and 1000×. Both used seeds 1034–1043 and a baseline of 1.38 × 10⁻⁶ substitutions per site per year. The four conditions are BN1 (one-lineage bottleneck), BN5 (five-lineage bottleneck), T99 (99% representation of the transmitted founder clade in the sampled source), and CA_32v32_DAY0 (shared ancestry without direct transmission). In the shared-ancestry condition, directional support refers to the assigned orientation.

**Earlier sequencing simulations.** The recovered table covers 32 combinations of sampling time (5, 10, 30 and 90 days), read length (100, 200 and 250 bp) and coverage (30, 100, 200 and 400×), with one to four replicates per combination. It represents part of the earlier experiment. See the [aggregate table](source_data/sampling_and_sequencing/aggregated_by_parameters.csv).

## Run individual steps

```bash
# Empirical pair-level summary
python empirical/summarise_empirical_pairwise_portable.py \
  source_data/figure2/relationship_summaries \
  --directions source_data/figure2/directions.txt \
  --outdir reproduced/empirical

mkdir -p reproduced/figure2/barplot reproduced/figure2/scatter

# Figure 2A keeps the historical script name and writes Figure3_* files
python figures/make_figure3_barplot.py \
  source_data/figure2/per_pair_summary_13pairs.csv \
  --outdir reproduced/figure2/barplot

# Figure 2B
python figures/make_concordance_scatter.py \
  source_data/figure2/per_pair_summary_13pairs.csv \
  --outdir reproduced/figure2/scatter

# Figure 3
python figures/plot_figure3.py \
  --mutation-per-seed source_data/figure3/mutation_by_structure_per_seed.csv \
  --hundred-x-zip source_data/figure3/figure3_inputs.zip \
  --outdir reproduced/figure3

# Sequencing-parameter heatmap
python figures/make_simulation_heatmaps.py \
  source_data/sampling_and_sequencing/aggregated_by_parameters.csv \
  --outdir reproduced/sampling_and_sequencing
```

## Release validation

For the release check, we ran python reproduce.py --legacy. The script rebuilt the empirical pair-level results, the nominal binomial tests, and Figure 2 from 13 Phyloscanner relationship summaries. It regenerated Figure 3 from the saved outputs of 160 simulation runs and redrew the sequencing heatmap from 32 recovered parameter combinations.

The regenerated tables are in validation/. The software versions used for the check are recorded in validation/release_validation.txt. The script also verified the checksum of the KK0981 reference genome (GenBank AP017971.1). Release checksums are listed in SHA256SUMS.txt.

## Citation

Please cite the accompanying manuscript when using this repository. Third-party software retains its own licences.

