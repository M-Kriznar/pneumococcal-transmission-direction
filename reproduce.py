#!/usr/bin/env python3
"""Reproduce the supplied numerical summaries and figures, not raw-read pipelines."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import hashlib
import pandas as pd
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", type=Path, default=ROOT / "reproduced")
    ap.add_argument("--legacy", action="store_true", help="Also regenerate the historical partial sequencing-simulation heatmap")
    args = ap.parse_args()
    out = args.outdir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, MPLBACKEND="Agg")

    def run(*cmd):
        subprocess.run([sys.executable, *map(str, cmd)], cwd=ROOT, env=env, check=True)

    f2 = ROOT / "source_data/figure2"
    f3 = ROOT / "source_data/figure3"
    run("empirical/summarise_empirical_pairwise_portable.py", f2 / "relationship_summaries", "--directions", f2 / "directions.txt", "--outdir", out / "empirical")
    observed = pd.read_csv(out / "empirical/per_pair_summary.csv").set_index("pair_id").sort_index()
    expected = pd.read_csv(f2 / "per_pair_summary_13pairs.csv").set_index("pair_id").sort_index()
    pd.testing.assert_frame_equal(observed[expected.columns], expected, check_dtype=False, rtol=1e-10, atol=1e-10)
    assert len(observed) == 13
    assert observed.any_relationship_tree_count.sum() == 18070
    assert observed.directional_tree_count.sum() == 1679
    assert observed.support_count.sum() == 1042
    assert observed.oppose_count.sum() == 637
    assert (observed.support_count > observed.oppose_count).sum() == 9
    assert not (out / "empirical/data_quality_issues.csv").read_text().strip()
    print("PASS: empirical source tables and all 13 pair-level results", flush=True)
    (out / "figure2/barplot").mkdir(parents=True, exist_ok=True)
    (out / "figure2/scatter").mkdir(parents=True, exist_ok=True)
    table = out / "empirical/per_pair_summary.csv"
    run("figures/make_figure3_barplot.py", table, "--outdir", out / "figure2/barplot")
    run("figures/make_concordance_scatter.py", table, "--outdir", out / "figure2/scatter")
    tests = observed.reset_index()
    tests["nominal_binomial_p"] = [binomtest(int(s), int(s+o), .5).pvalue for s,o in zip(tests.support_count,tests.oppose_count)]
    tests["nominally_significant"] = tests.nominal_binomial_p < .05
    assert tests.nominally_significant.sum() == 9
    tests.to_csv(out / "figure2/binomial_tests.csv", index=False)
    print("PASS: Figure 2 and nine nominal binomial tests", flush=True)
    run("figures/plot_figure3.py", "--mutation-per-seed", f3 / "mutation_by_structure_per_seed.csv", "--hundred-x-zip", f3 / "figure3_inputs.zip", "--outdir", out / "figure3")
    for name in ("Figure3_source_data_per_seed.csv", "Figure3_source_data_pooled.csv"):
        pd.testing.assert_frame_equal(pd.read_csv(out / "figure3" / name), pd.read_csv(f3 / name), check_dtype=False, rtol=1e-10, atol=1e-10)
    print("PASS: Figure 3 pooled and per-seed source data", flush=True)
    assert hashlib.sha256((ROOT / "reference/KK0981.fasta").read_bytes()).hexdigest() == "02d3af8de87ea95a079c7ff4a0dcaf697c7cc3d252fd7629fab52670ddb0c635"
    print("PASS: reference genome SHA256", flush=True)
    if args.legacy:
        run("figures/make_simulation_heatmaps.py", ROOT / "source_data/sampling_and_sequencing/aggregated_by_parameters.csv", "--outdir", out / "sampling_and_sequencing")
        print("PASS: historical partial simulation heatmap", flush=True)
    print("All requested downstream reproduction checks passed.", flush=True)

if __name__ == "__main__":
    main()
