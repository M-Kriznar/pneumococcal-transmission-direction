#!/usr/bin/env python3
"""
Reproduce manuscript Figure 3 from the original Phyloscanner simulation outputs.

Inputs
------
1. mutation_by_structure_per_seed.csv
   120 rows: 1x, 10x, 1000x × four population structures × ten seeds.
2. figure3_inputs.zip
   Top-level *_hostRelationshipSummary.csv files from the independent
   four-condition, ten-seed 100x experiment.

Outputs
-------
Figure3_simulation_framework.{pdf,png,svg}
Figure3_source_data_per_seed.csv
Figure3_source_data_pooled.csv
Figure3_caption.txt

Example
-------
python plot_figure3.py \
  --mutation-per-seed mutation_by_structure_per_seed.csv \
  --hundred-x-zip figure3_inputs.zip \
  --outdir figure3_output
"""

import argparse
import io
import os
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch


CONDITION_ORDER = ["BN1", "BN5", "T99", "CA_32v32_DAY0"]
CONDITION_LABELS = {
    "BN1": "Narrow\nbottleneck",
    "BN5": "Wider\nbottleneck",
    "T99": "99% source\nturnover",
    "CA_32v32_DAY0": "Shared\nancestry",
}
MU_ORDER = [1, 10, 100, 1000]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--mutation-per-seed", required=True, type=Path)
    p.add_argument("--hundred-x-zip", required=True, type=Path)
    p.add_argument("--outdir", default=Path("."), type=Path)
    return p.parse_args()


def read_100x(zip_path):
    rows = []
    with zipfile.ZipFile(zip_path) as z:
        for name in z.namelist():
            if not name.endswith("_hostRelationshipSummary.csv"):
                continue
            fn = os.path.basename(name)
            m = re.match(r"(.+)_seed_(\d+)_hostRelationshipSummary\.csv$", fn)
            if not m:
                continue
            condition, seed = m.group(1), int(m.group(2))
            if condition not in CONDITION_ORDER:
                continue

            df = pd.read_csv(io.BytesIO(z.read(name)))
            trees = int(df["both.exist"].iloc[0])

            correct = int(df[
                (df["host.1"] == "source") &
                (df["host.2"] == "sink") &
                (df["ancestry"].isin(["trans", "multiTrans"]))
            ]["ancestry.tree.count"].sum())

            reverse = int(df[
                (df["host.1"] == "sink") &
                (df["host.2"] == "source") &
                (df["ancestry"].isin(["trans", "multiTrans"]))
            ]["ancestry.tree.count"].sum())

            complex_n = int(
                df[df["ancestry"] == "complex"]["ancestry.tree.count"].sum()
            )
            no_ancestry = trees - correct - reverse - complex_n
            directional = correct + reverse

            rows.append({
                "mu": 100,
                "condition": condition,
                "seed": seed,
                "trees": trees,
                "correct": correct,
                "reverse": reverse,
                "complex": complex_n,
                "noAncestry": no_ancestry,
                "directional": directional,
                "pct_correct_directional":
                    100 * correct / directional if directional else np.nan,
            })
    out = pd.DataFrame(rows)
    expected = len(CONDITION_ORDER) * 10
    if len(out) != expected:
        raise ValueError(
            f"Expected {expected} 100x condition/seed summaries; found {len(out)}."
        )
    return out


def assemble_source_data(mutation_csv, hundred_x_zip):
    per = pd.read_csv(mutation_csv)
    needed = [
        "mu", "condition", "seed", "trees", "correct", "reverse",
        "complex", "noAncestry", "directional", "pct_correct_directional",
    ]
    missing = [c for c in needed if c not in per.columns]
    if missing:
        raise ValueError(f"Missing columns in mutation table: {missing}")

    per_core = per[needed].copy()
    per_core["mu"] = per_core["mu"].astype(int)

    # The mutation sweep contains 1x, 10x and 1000x. The independent
    # four-condition replication supplies the 100x condition.
    observed = sorted(per_core["mu"].unique().tolist())
    if observed != [1, 10, 1000]:
        raise ValueError(
            f"Expected mutation sweep rates [1, 10, 1000]; found {observed}."
        )

    per100 = read_100x(hundred_x_zip)
    all_per = pd.concat([per_core, per100], ignore_index=True)

    pool_rows = []
    for (mu, cond), g in all_per.groupby(["mu", "condition"], sort=False):
        counts = g[
            ["trees", "correct", "reverse", "complex", "noAncestry", "directional"]
        ].sum()
        pool_rows.append({
            "mu": int(mu),
            "condition": cond,
            **{k: int(counts[k]) for k in counts.index},
            "pct_correct_directional":
                100 * counts["correct"] / counts["directional"]
                if counts["directional"] else np.nan,
        })
    all_pool = pd.DataFrame(pool_rows)

    # Validation against the manuscript-defining 100x pooled results.
    expected_100 = {
        "BN1": 91.321762,
        "BN5": 68.146965,
        "T99": 60.444874,
        "CA_32v32_DAY0": 59.897502,
    }
    for cond, expected in expected_100.items():
        got = all_pool.loc[
            (all_pool["mu"] == 100) & (all_pool["condition"] == cond),
            "pct_correct_directional",
        ].iloc[0]
        if not np.isclose(got, expected, atol=1e-5):
            raise ValueError(
                f"100x validation failed for {cond}: got {got}, expected {expected}"
            )

    return all_per, all_pool


def draw_panel_a(ax):
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")

    def node(x, y, marker="o", size=28):
        ax.scatter([x], [y], s=size, marker=marker, zorder=3)

    def edge(x1, y1, x2, y2, ls="-", lw=0.9):
        ax.plot([x1, x2], [y1, y2], linestyle=ls, linewidth=lw, zorder=1)

    def arrow(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch(
            (x1, y1), (x2, y2), arrowstyle="->",
            mutation_scale=8, linewidth=0.9
        ))

    centres = [(2.4, 7.5), (7.4, 7.5), (2.4, 2.8), (7.4, 2.8)]
    titles = ["Narrow bottleneck", "Wider bottleneck",
              "Source turnover", "Shared ancestry"]
    for (cx, cy), title in zip(centres, titles):
        ax.text(cx, cy + 1.7, title, ha="center", va="bottom", fontsize=8)

    cx, cy = centres[0]
    for yy in [cy + .7, cy, cy - .7]:
        node(cx - 1.35, yy)
    edge(cx - 1.35, cy + .7, cx - 1.35, cy)
    edge(cx - 1.35, cy, cx - 1.35, cy - .7)
    arrow(cx - .95, cy, cx + .35, cy)
    node(cx + .55, cy)
    for yy in [cy + .55, cy - .55]:
        edge(cx + .55, cy, cx + 1.25, yy)
        node(cx + 1.25, yy)
    ax.text(cx - 1.35, cy - 1.15, "source", ha="center", fontsize=6.5)
    ax.text(cx + 1.0, cy - 1.15, "sink", ha="center", fontsize=6.5)

    cx, cy = centres[1]
    for yy in [cy + .75, cy + .25, cy - .25, cy - .75]:
        node(cx - 1.35, yy)
    for yy in [cy + .55, cy, cy - .55]:
        arrow(cx - .95, yy, cx + .35, yy)
        node(cx + .55, yy)
    ax.text(cx - 1.35, cy - 1.15, "source", ha="center", fontsize=6.5)
    ax.text(cx + .55, cy - 1.15, "sink", ha="center", fontsize=6.5)

    cx, cy = centres[2]
    node(cx - 1.35, cy)
    arrow(cx - .95, cy, cx + .35, cy)
    node(cx + .55, cy)
    for yy in [cy + .55, cy - .55]:
        edge(cx + .55, cy, cx + 1.25, yy)
        node(cx + 1.25, yy)
    for yy in [cy + .9, cy + .45, cy - .45, cy - .9]:
        node(cx - 1.35, yy, marker="s", size=22)
    ax.text(cx - 1.35, cy - 1.25, "source", ha="center", fontsize=6.5)
    ax.text(cx + 1.0, cy - 1.25, "sink", ha="center", fontsize=6.5)

    cx, cy = centres[3]
    node(cx, cy + .95, marker="D", size=24)
    for dx in [-1.15, -.55, .55, 1.15]:
        edge(cx, cy + .95, cx + dx, cy - .15)
        node(cx + dx, cy - .15)
        edge(cx + dx, cy - .15, cx + dx, cy - .85)
        node(cx + dx, cy - .85)
    ax.text(cx - .85, cy - 1.25, "source", ha="center", fontsize=6.5)
    ax.text(cx + .85, cy - 1.25, "sink", ha="center", fontsize=6.5)

    ax.text(-.06, 1.04, "A", transform=ax.transAxes,
            fontsize=12, fontweight="bold")
    ax.set_title("Transmission genealogies tested in simulation",
                 loc="left", pad=8)


def make_figure(all_per, all_pool, outdir):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(7.5, 8.8))
    gs = fig.add_gridspec(
        2, 2, height_ratios=[0.92, 1.18], hspace=0.48, wspace=0.38
    )
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 0])
    axD = fig.add_subplot(gs[1, 1])

    draw_panel_a(axA)

    # B: 100x replicate-level performance.
    g100 = all_per[all_per["mu"] == 100]
    for i, cond in enumerate(CONDITION_ORDER):
        vals = g100.loc[
            g100["condition"] == cond, "pct_correct_directional"
        ].to_numpy()
        offsets = np.linspace(-0.12, 0.12, len(vals))
        axB.scatter(np.full(len(vals), i) + offsets, vals, s=18, alpha=.72)
        pooled = all_pool.loc[
            (all_pool["mu"] == 100) & (all_pool["condition"] == cond),
            "pct_correct_directional"
        ].iloc[0]
        axB.scatter(i, pooled, s=58, marker="D", zorder=4)
    axB.axhline(50, linestyle="--", linewidth=.8)
    axB.set_ylim(45, 102)
    axB.set_ylabel("Correct among directional trees (%)")
    axB.set_xticks(range(4))
    axB.set_xticklabels([CONDITION_LABELS[c] for c in CONDITION_ORDER])
    axB.set_title("Genealogy alters directional\nperformance at 100×", loc="left", pad=8)
    axB.text(-.13, 1.04, "B", transform=axB.transAxes,
             fontsize=12, fontweight="bold")
    axB.text(.98, .03, "points: replicates\n◆ pooled",
             transform=axB.transAxes, ha="right", va="bottom", fontsize=6.5)

    # C: pooled ancestry-state composition.
    # Compact two-level x axis: mutation rates above short condition labels.
    states = ["correct", "reverse", "complex", "noAncestry"]
    state_labels = ["source→sink", "sink→source", "complex", "no ancestry"]
    hatches = ["", "///", "xx", ".."]
    short_group_labels = ["BN1", "BN5", "T99", "Shared"]

    bar_x, group_centres = [], []
    pos = 0.0
    group_gap = 2.25
    for cond in CONDITION_ORDER:
        xs = []
        for _mu in MU_ORDER:
            bar_x.append(pos)
            xs.append(pos)
            pos += 1.0
        group_centres.append(np.mean(xs))
        pos += group_gap

    bottom = np.zeros(len(bar_x))
    for state, label, hatch in zip(states, state_labels, hatches):
        vals = []
        for cond in CONDITION_ORDER:
            for mu in MU_ORDER:
                r = all_pool[
                    (all_pool["condition"] == cond) & (all_pool["mu"] == mu)
                ].iloc[0]
                vals.append(100 * r[state] / r["trees"])
        axC.bar(bar_x, vals, bottom=bottom, width=.74,
                label=label, hatch=hatch, linewidth=.4)
        bottom += np.asarray(vals)

    axC.set_ylim(0, 101)
    axC.set_ylabel("Trees (%)")
    axC.set_xticks(bar_x)
    axC.set_xticklabels(
        [f"{m}×" for _ in CONDITION_ORDER for m in MU_ORDER],
        rotation=90, ha="center", va="top", fontsize=6.0
    )
    axC.tick_params(axis="x", pad=2)

    # Condition names sit on a separate line below the vertical rate labels.
    trans = axC.get_xaxis_transform()
    for gc, label in zip(group_centres, short_group_labels):
        axC.text(gc, -0.175, label, transform=trans,
                 ha="center", va="top", fontsize=7.0, clip_on=False)

    axC.set_title("Mutation rate changes the\nancestry states recovered",
                  loc="left", pad=8)
    axC.text(-.13, 1.04, "C", transform=axC.transAxes,
             fontsize=12, fontweight="bold")
    axC.legend(frameon=False, ncol=2, loc="upper center",
               bbox_to_anchor=(.5, -.34))

    # D: replicate points plus pooled conditional accuracy.
    markers = ["o", "s", "^", "D"]
    for cond, marker in zip(CONDITION_ORDER, markers):
        for j, mu in enumerate(MU_ORDER):
            vals = all_per[
                (all_per["condition"] == cond) & (all_per["mu"] == mu)
            ]["pct_correct_directional"].dropna().to_numpy()
            offsets = np.linspace(-.035, .035, len(vals))
            axD.scatter(np.full(len(vals), j) + offsets, vals,
                        s=11, marker=marker, alpha=.28)
        pooled_vals = [
            all_pool[
                (all_pool["condition"] == cond) & (all_pool["mu"] == mu)
            ]["pct_correct_directional"].iloc[0]
            for mu in MU_ORDER
        ]
        axD.plot(range(4), pooled_vals, marker=marker, linewidth=1.2,
                 markersize=5, label=CONDITION_LABELS[cond].replace("\n", " "))

    axD.axhline(50, linestyle="--", linewidth=.8)
    axD.set_ylim(45, 102)
    axD.set_ylabel("Correct among directional trees (%)")
    axD.set_xlabel("Mutation rate relative to baseline")
    axD.set_xticks(range(4))
    axD.set_xticklabels([f"{m}×" for m in MU_ORDER])
    axD.set_title(
        "More phylogenetic signal does not\nuniformly improve direction", loc="left", pad=8
    )
    axD.text(-.13, 1.04, "D", transform=axD.transAxes,
             fontsize=12, fontweight="bold")
    axD.legend(frameon=False, loc="lower left")

    fig.subplots_adjust(bottom=.235, top=.94, left=.09, right=.98)
    fig.savefig(outdir / "Figure3_simulation_framework.png",
                dpi=600, bbox_inches="tight")
    fig.savefig(outdir / "Figure3_simulation_framework.pdf",
                bbox_inches="tight")
    fig.savefig(outdir / "Figure3_simulation_framework.svg",
                bbox_inches="tight")
    plt.close(fig)


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    all_per, all_pool = assemble_source_data(
        args.mutation_per_seed, args.hundred_x_zip
    )

    all_per.sort_values(["mu", "condition", "seed"]).to_csv(
        args.outdir / "Figure3_source_data_per_seed.csv", index=False
    )
    all_pool.sort_values(["mu", "condition"]).to_csv(
        args.outdir / "Figure3_source_data_pooled.csv", index=False
    )

    make_figure(all_per, all_pool, args.outdir)

    caption = (
        "Figure 3. Population genealogy determines whether phylogenetic "
        "resolution is informative about transmission direction. "
        "(A) Schematic representation of the principal simulated population "
        "structures: a narrow transmission bottleneck (BN1), a wider bottleneck "
        "(BN5), strong source-population turnover (T99; 99% turnover), and "
        "shared ancestry between subsequently sampled source and sink populations. "
        "(B) Directional performance for the four principal structures at 100× "
        "the baseline mutation rate. Points show individual simulation replicates "
        "(n = 10 per condition); diamonds show pooled estimates. The dashed line "
        "indicates 50% agreement with the known source-to-sink direction among "
        "directional trees. (C) Composition of Phyloscanner ancestry "
        "classifications across mutation rates of 1×, 10×, 100× and 1000× the "
        "baseline rate. Source→sink and sink→source comprise directional calls; "
        "complex and no ancestry are shown separately. (D) Proportion of "
        "directional trees supporting the known source-to-sink direction across "
        "the same mutation-rate series. Points show individual replicates and "
        "lines connect pooled estimates."
    )
    (args.outdir / "Figure3_caption.txt").write_text(caption, encoding="utf-8")

    print("Figure 3 reproduced successfully.")
    print(all_pool.sort_values(["condition", "mu"]).to_string(index=False))


if __name__ == "__main__":
    main()
