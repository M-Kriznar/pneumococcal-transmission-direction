#!/usr/bin/env python3

from pathlib import Path
import argparse

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import binomtest


def binomial_ci(k, n, confidence_level=0.95):
    """Exact Clopper-Pearson confidence interval."""
    result = binomtest(int(k), int(n))
    ci = result.proportion_ci(
        confidence_level=confidence_level,
        method="exact"
    )
    return ci.low, ci.high


def rejection_boundaries(n_values, alpha):
    """Exact two-sided binomial rejection boundaries under H0: p=0.5."""
    lower = []
    upper = []

    for n in n_values:
        n = int(n)

        significant_k = [
            k for k in range(n + 1)
            if binomtest(
                k, n, p=0.5, alternative="two-sided"
            ).pvalue < alpha
        ]

        lower_k = [k for k in significant_k if k < n / 2]
        upper_k = [k for k in significant_k if k > n / 2]

        lower.append(max(lower_k) / n if lower_k else 0.0)
        upper.append(min(upper_k) / n if upper_k else 1.0)

    return np.array(lower), np.array(upper)


def main():
    parser = argparse.ArgumentParser(
        description="Generate scatter plot of directional concordance vs directional tree count."
    )
    parser.add_argument("input_csv", help="Path to per_pair_summary.csv")
    parser.add_argument(
        "--outdir",
        default="figures",
        help="Output directory for figures"
    )
    parser.add_argument(
        "--title",
        default="Directional concordance versus number of directional trees",
        help="Figure title"
    )
    args = parser.parse_args()

    input_csv = Path(args.input_csv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_csv)

    required = {
        "pair_id",
        "support_count",
        "support_fraction_directional_only",
        "directional_tree_count",
        "true_source",
        "true_sink",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    concordant = df["support_fraction_directional_only"] > 0.5
    discordant = df["support_fraction_directional_only"] < 0.5
    tie = df["support_fraction_directional_only"] == 0.5

    # Exact 95% binomial confidence intervals
    ci = [
        binomial_ci(k, n)
        for k, n in zip(
            df["support_count"],
            df["directional_tree_count"]
        )
    ]

    df["ci95_low"] = [x[0] for x in ci]
    df["ci95_high"] = [x[1] for x in ci]

    fig, ax = plt.subplots(figsize=(9, 6.5))

    # --------------------------------------------------------------
    # Approximate binomial significance boundaries under H0: p = 0.5
    #
    # Smooth normal-approximation reference curves are used for
    # visualisation. Point confidence intervals remain exact
    # Clopper-Pearson intervals.
    # --------------------------------------------------------------
    max_n = int(df["directional_tree_count"].max())
    n_grid = np.linspace(10, max_n + 5, 1000)

    se_null = np.sqrt(0.25 / n_grid)

    lower_05 = 0.5 - 1.96 * se_null
    upper_05 = 0.5 + 1.96 * se_null

    lower_01 = 0.5 - 2.576 * se_null
    upper_01 = 0.5 + 2.576 * se_null

    lower_05 = np.clip(lower_05, 0, 1)
    upper_05 = np.clip(upper_05, 0, 1)
    lower_01 = np.clip(lower_01, 0, 1)
    upper_01 = np.clip(upper_01, 0, 1)

    # Lightly shade significance regions behind the data.
    # The p < 0.01 region is slightly darker than the p < 0.05 region.
    ax.fill_between(
        n_grid, 0, lower_05,
        color="#BDBDBD", alpha=0.10,
        linewidth=0, zorder=0
    )
    ax.fill_between(
        n_grid, upper_05, 1,
        color="#BDBDBD", alpha=0.10,
        linewidth=0, zorder=0
    )

    ax.fill_between(
        n_grid, 0, lower_01,
        color="#808080", alpha=0.10,
        linewidth=0, zorder=0
    )
    ax.fill_between(
        n_grid, upper_01, 1,
        color="#808080", alpha=0.10,
        linewidth=0, zorder=0
    )

    # Approximate 95% significance threshold
    ax.plot(
        n_grid, lower_05,
        color="#999999",
        linewidth=1.2,
        label="p < 0.05",
        zorder=1
    )
    ax.plot(
        n_grid, upper_05,
        color="#999999",
        linewidth=1.2,
        zorder=1
    )

    # Approximate 99% significance threshold
    ax.plot(
        n_grid, lower_01,
        color="#555555",
        linewidth=1.2,
        linestyle="--",
        label="p < 0.01",
        zorder=1
    )
    ax.plot(
        n_grid, upper_01,
        color="#555555",
        linewidth=1.2,
        linestyle="--",
        zorder=1
    )

    # --------------------------------------------------------------
    # 95% binomial confidence intervals
    # --------------------------------------------------------------
    y = df["support_fraction_directional_only"].to_numpy()

    yerr = np.vstack([
        y - df["ci95_low"].to_numpy(),
        df["ci95_high"].to_numpy() - y
    ])

    ax.errorbar(
        df["directional_tree_count"],
        y,
        yerr=yerr,
        fmt="none",
        ecolor="black",
        elinewidth=1.0,
        capsize=3,
        capthick=1.0,
        zorder=3
    )

    # --------------------------------------------------------------
    # Observed pairs
    # --------------------------------------------------------------
    ax.scatter(
        df.loc[concordant, "directional_tree_count"],
        df.loc[concordant, "support_fraction_directional_only"],
        s=90,
        edgecolor="black",
        linewidth=0.8,
        color="#4C78A8",
        label="Concordant",
        zorder=4
    )

    ax.scatter(
        df.loc[discordant, "directional_tree_count"],
        df.loc[discordant, "support_fraction_directional_only"],
        s=90,
        edgecolor="black",
        linewidth=0.8,
        color="#E45756",
        label="Discordant",
        zorder=4
    )

    if tie.any():
        ax.scatter(
            df.loc[tie, "directional_tree_count"],
            df.loc[tie, "support_fraction_directional_only"],
            s=90,
            edgecolor="black",
            linewidth=0.8,
            color="#999999",
            label="Tie",
            zorder=4
        )

    # 50% reference
    ax.axhline(
        0.5,
        color="black",
        linestyle="--",
        linewidth=1.2,
        zorder=2
    )

    # Pair-specific label offsets to avoid CI/point collisions
    label_offsets = {
        "01_07": (5, 5),
        "02_08": (5, 8),
        "03_18": (5, 5),
        "04_21": (5, 5),
        "05_06": (5, 5),
        "09_23": (5, 5),
        "10_11": (5, 5),
        "12_13": (5, 5),
        "19_20": (5, -12),
        "22_24": (5, 5),
        "25_26": (5, -12),
    }

    for _, row in df.iterrows():
        offset = label_offsets.get(row["pair_id"], (5, 5))

        ax.annotate(
            f"{int(row['true_source']):02d} → {int(row['true_sink']):02d}",
            (
                row["directional_tree_count"],
                row["support_fraction_directional_only"]
            ),
            xytext=offset,
            textcoords="offset points",
            fontsize=9,
            zorder=5
        )

    ax.set_xlabel("Number of directional trees", fontsize=11)
    ax.set_ylabel(
        "Proportion of directional trees supporting\nputative transmission direction",
        fontsize=11
    )
    ax.set_title(args.title, fontsize=13, pad=12)

    ax.set_ylim(0, 1.02)
    ax.set_xlim(left=0)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.yaxis.grid(
        True,
        linestyle=":",
        linewidth=0.7,
        alpha=0.7
    )
    ax.set_axisbelow(True)

    ax.legend(frameon=False, loc="best")

    plt.tight_layout()

    png_path = outdir / "Figure_directional_concordance_vs_treecount.png"
    pdf_path = outdir / "Figure_directional_concordance_vs_treecount.pdf"

    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved:\n  {png_path}\n  {pdf_path}")

    print("\nExact binomial results:")
    for _, row in df.iterrows():
        pval = binomtest(
            int(row["support_count"]),
            int(row["directional_tree_count"]),
            p=0.5
        ).pvalue

        print(
            f"  {row['pair_id']}: "
            f"{int(row['support_count'])}/"
            f"{int(row['directional_tree_count'])} "
            f"= {row['support_fraction_directional_only']:.3f}; "
            f"95% CI {row['ci95_low']:.3f}-"
            f"{row['ci95_high']:.3f}; "
            f"p={pval:.4g}"
        )


if __name__ == "__main__":
    main()
