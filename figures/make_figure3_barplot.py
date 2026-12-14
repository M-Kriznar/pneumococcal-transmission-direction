#!/usr/bin/env python3

from pathlib import Path
import argparse
import pandas as pd
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(
        description="Generate ranked Figure 3 bar plot of directional concordance."
    )

    parser.add_argument(
        "input_csv",
        help="Path to per_pair_summary.csv"
    )

    parser.add_argument(
        "--outdir",
        default="figures",
        help="Directory for output figures"
    )

    args = parser.parse_args()

    input_csv = Path(args.input_csv)
    outdir = Path(args.outdir)
    outdir.mkdir(exist_ok=True)

    df = pd.read_csv(input_csv)

    # Sort pairs by directional support
    df = df.sort_values(
        by="support_fraction_directional_only",
        ascending=False
    ).reset_index(drop=True)

    df["rank"] = df.index + 1

    colors = []
    for val in df["support_fraction_directional_only"]:
        if val > 0.5:
            colors.append("#4C78A8")  # concordant
        else:
            colors.append("#E45756")  # discordant

    # Display epidemiologically inferred transmission direction consistently
    # across figure panels.
    labels = [
        f"{int(row.true_source):02d} → {int(row.true_sink):02d}"
        for _, row in df.iterrows()
    ]

    fig, ax = plt.subplots(figsize=(12, 6.5))

    bars = ax.bar(
        range(len(df)),
        df["support_fraction_directional_only"],
        color=colors,
        edgecolor="black",
        linewidth=0.8
    )

    # Reference line (random expectation)
    ax.axhline(
        0.5,
        linestyle="--",
        color="black",
        linewidth=1.2
    )

    # Add directional tree counts
    for bar, n in zip(bars, df["directional_tree_count"]):
        height = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            height + 0.02,
            f"n={int(n)}",
            ha="center",
            fontsize=9
        )

    ax.set_xticks(range(len(df)))
    ax.set_xticklabels(labels, rotation=45, ha="right")

    ax.set_ylim(0, 1.05)

    ax.set_ylabel(
        "Proportion of directional trees supporting\nputative transmission direction"
    )

    ax.set_xlabel("Transmission pair (ranked by directional support)")

    ax.set_title(
        "Directional concordance among phylogenetic trees"
    )

    # Colour legend, consistent with the scatter panel
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(
            facecolor="#4C78A8",
            edgecolor="black",
            label="Concordant"
        ),
        Patch(
            facecolor="#E45756",
            edgecolor="black",
            label="Discordant"
        )
    ]
    ax.legend(
        handles=legend_handles,
        frameon=False,
        loc="upper right"
    )

    # Cleaner visual style
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.yaxis.grid(True, linestyle=":", alpha=0.6)
    ax.set_axisbelow(True)

    plt.tight_layout()

    png = outdir / "Figure3_directional_concordance_ranked.png"
    pdf = outdir / "Figure3_directional_concordance_ranked.pdf"

    plt.savefig(png, dpi=300)
    plt.savefig(pdf)

    print("Saved:")
    print(png)
    print(pdf)


if __name__ == "__main__":
    main()
