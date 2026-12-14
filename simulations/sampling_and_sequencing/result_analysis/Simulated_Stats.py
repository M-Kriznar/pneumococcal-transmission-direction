#!/usr/bin/env python3
import os
import re
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# --- PATHS ---
BASE_DIR = os.environ["BASE_DIR"]
OUTPUT_DIR = os.path.join(BASE_DIR, "Result_Stats")
PLOT_DIR = os.path.join(OUTPUT_DIR, "plots")
os.makedirs(PLOT_DIR, exist_ok=True)

OUTPUT_CSV = os.path.join(OUTPUT_DIR, "summary_relationships.csv")

# --- REGEX for extracting simulation parameters ---
pattern = re.compile(r"T(\d+)_RL(\d+)_COV(\d+)", re.IGNORECASE)

records = []

print(f"\n🔍 Scanning for result files under: {BASE_DIR}\n")

for root, dirs, files in os.walk(BASE_DIR):
    for file in files:
        if file == "myoutput_hostRelationshipSummary.csv":
            match = pattern.search(root)
            if not match:
                print(f"⚠️ Skipping {root} (no T/RL/COV pattern)")
                continue

            T, RL, COV = map(int, match.groups())
            path = os.path.join(root, file)
            print(f"📄 Processing: {path}")

            try:
                df = pd.read_csv(path)
            except Exception as e:
                print(f"❌ Error reading {path}: {e}")
                continue

            total = df["any.relationship.tree.count"].iloc[0]

            def get_fraction(host1, host2, ancestry):
                val = df.loc[
                    (df["host.1"] == host1) &
                    (df["host.2"] == host2) &
                    (df["ancestry"] == ancestry),
                    "ancestry.tree.count"
                ].sum()
                return val / total if total else 0

            # True direction is Source → Sink, which corresponds to:
            # row: host.1 = sink, host.2 = source, ancestry = trans
            frac_correct = get_fraction("sink", "source", "trans")
            frac_incorrect = get_fraction("source", "sink", "trans")
            frac_complex = df.loc[df["ancestry"] == "complex", "ancestry.tree.count"].sum() / total
            frac_noAncestry = df.loc[df["ancestry"] == "noAncestry", "ancestry.tree.count"].sum() / total

            records.append({
                "T": T,
                "RL": RL,
                "COV": COV,
                "fraction_correct": frac_correct,
                "fraction_incorrect": frac_incorrect,
                "fraction_complex": frac_complex,
                "fraction_noAncestry": frac_noAncestry,
                "total_trees": total,
                "folder": root
            })

# --- SAVE SUMMARY ---
summary = pd.DataFrame(records)
summary.to_csv(OUTPUT_CSV, index=False)
print(f"\n✅ Summary written to: {OUTPUT_CSV}\n")

print(summary.head())

# --- PLOTTING ---
sns.set(style="whitegrid", context="talk")

# Plot 1: Correct fraction vs Coverage
plt.figure(figsize=(10,6))
sns.scatterplot(data=summary, x="COV", y="fraction_correct", hue="RL", style="T", s=120)
plt.title("Fraction of Correct Source→Sink Inferences vs Coverage")
plt.tight_layout()
plt.savefig(f"{PLOT_DIR}/fraction_correct_vs_coverage.png", dpi=300)
plt.close()

# Plot 2: Correct fraction vs Read Length
plt.figure(figsize=(10,6))
sns.lineplot(data=summary, x="RL", y="fraction_correct", hue="T", marker="o")
plt.title("Fraction of Correct Source→Sink Inferences vs Read Length")
plt.tight_layout()
plt.savefig(f"{PLOT_DIR}/fraction_correct_vs_readlength.png", dpi=300)
plt.close()

# Plot 3: Correct fraction vs Timestep
plt.figure(figsize=(10,6))
sns.lineplot(data=summary, x="T", y="fraction_correct", hue="COV", marker="o")
plt.title("Fraction of Correct Source→Sink Inferences vs Timestep")
plt.tight_layout()
plt.savefig(f"{PLOT_DIR}/fraction_correct_vs_timestep.png", dpi=300)
plt.close()

# Correlation matrix
corr = summary[["T", "RL", "COV", "fraction_correct"]].corr(method="spearman")
print("\n📈 Spearman correlations:")
print(corr, "\n")

print(f"📊 Plots saved in: {PLOT_DIR}")