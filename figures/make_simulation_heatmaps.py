#!/usr/bin/env python3

from pathlib import Path
import argparse

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


def draw_heatmap(ax, data, x_levels, y_levels, value_col, title, cmap, vmin=None, vmax=None):
    pivot = data.pivot(index="T", columns="COV", values=value_col)

    # Ensure full ordering
    pivot = pivot.reindex(index=y_levels, columns=x_levels)

    arr = pivot.values

    im = ax.imshow(
        arr,
        aspect="auto",
        origin="lower",
        cmap=cmap,
        vmin=vmin,
        vmax=vmax
    )

    ax.set_xticks(range(len(x_levels)))
    ax.set_xticklabels(x_levels)
    ax.set_yticks(range(len(y_levels)))
    ax.set_yticklabels(y_levels)

    ax.set_xlabel("Coverage")
    ax.set_ylabel("Sampling time (T)")
    ax.set_title(title, fontsize=11)

    # Cell labels
    for i in range(arr.shape[0]):
        for j in range(arr.shape[1]):
            val = arr[i, j]
            if pd.notna(val):
                label = f"{val:.2f}" if abs(val) < 100 else f"{val:.0f}"
                ax.text(j, i, label, ha="center", va="center", fontsize=8, color="black")

    return im


def main():
    parser = argparse.ArgumentParser(
        description="Generate simulation parameter-effect heatmaps from aggregated_by_parameters.csv"
    )
    parser.add_argument(
        "input_csv",
        help="Path to aggregated_by_parameters.csv"
    )
    parser.add_argument(
        "--outdir",
        default="figures",
        help="Output directory"
    )
    args = parser.parse_args()

    input_csv = Path(args.input_csv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_csv)

    required = {
        "T",
        "RL",
        "COV",
        "mean_ambiguous_fraction_of_relationship_trees",
        "mean_support_fraction_directional_only",
        "mean_directional_tree_count",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    t_levels = sorted(df["T"].dropna().unique())
    cov_levels = sorted(df["COV"].dropna().unique())
    rl_levels = sorted(df["RL"].dropna().unique())

    n_rows = len(rl_levels)
    n_cols = 3

    fig, axes = plt.subplots(
        n_rows,
        n_cols,
        figsize=(4.8 * n_cols, 3.6 * n_rows),
        squeeze=False
    )

    # Global scales for comparability
    amb_vmin, amb_vmax = 0, 1
    conc_vmin, conc_vmax = 0, 1
    tree_vmin = df["mean_directional_tree_count"].min()
    tree_vmax = df["mean_directional_tree_count"].max()

    amb_ims = []
    conc_ims = []
    tree_ims = []

    for r, rl in enumerate(rl_levels):
        sub = df[df["RL"] == rl].copy()

        im1 = draw_heatmap(
            axes[r, 0],
            sub,
            cov_levels,
            t_levels,
            "mean_ambiguous_fraction_of_relationship_trees",
            title=f"RL = {rl}: Ambiguous fraction",
            cmap="viridis",
            vmin=amb_vmin,
            vmax=amb_vmax
        )
        amb_ims.append(im1)

        im2 = draw_heatmap(
            axes[r, 1],
            sub,
            cov_levels,
            t_levels,
            "mean_support_fraction_directional_only",
            title=f"RL = {rl}: Directional concordance",
            cmap="coolwarm",
            vmin=conc_vmin,
            vmax=conc_vmax
        )
        conc_ims.append(im2)

        im3 = draw_heatmap(
            axes[r, 2],
            sub,
            cov_levels,
            t_levels,
            "mean_directional_tree_count",
            title=f"RL = {rl}: Directional tree count",
            cmap="magma",
            vmin=tree_vmin,
            vmax=tree_vmax
        )
        tree_ims.append(im3)

    # Column colorbars
    cbar1 = fig.colorbar(amb_ims[0], ax=axes[:, 0], fraction=0.025, pad=0.02)
    cbar1.set_label("Ambiguous fraction")

    cbar2 = fig.colorbar(conc_ims[0], ax=axes[:, 1], fraction=0.025, pad=0.02)
    cbar2.set_label("Proportion supporting putative direction\namong directional trees")

    cbar3 = fig.colorbar(tree_ims[0], ax=axes[:, 2], fraction=0.025, pad=0.02)
    cbar3.set_label("Mean directional tree count")

    fig.suptitle("Simulation parameter effects on directional inference", fontsize=15, y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.98])

    png_path = outdir / "Figure_simulation_parameter_effects_heatmaps.png"
    pdf_path = outdir / "Figure_simulation_parameter_effects_heatmaps.pdf"

    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved:\n  {png_path}\n  {pdf_path}")


if __name__ == "__main__":
    main()
