#!/usr/bin/env python3

import argparse
import re
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


FILE_RE = re.compile(r"^(?P<a>\d{2})_(?P<b>\d{2})_hostRelationshipSummary\.csv$")
SAMPLE_RE = re.compile(r"(\d{2})(?:_aligned_filtered)?$")


def safe_div(num, den):
    return np.nan if den in (0, None) or pd.isna(den) else num / den


def load_directions(directions_path: Path) -> Dict[frozenset, Tuple[str, str]]:
    """
    Reads directions.txt lines like:
        24-22
        07-01
    Meaning source -> sink

    Returns:
        {frozenset({"24","22"}): ("24","22"), ...}
    """
    directions = {}

    with open(directions_path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue

            if "-" not in line:
                raise ValueError(f"Malformed line in directions file: {line}")

            source, sink = [x.strip() for x in line.split("-", 1)]

            if not re.fullmatch(r"\d{2}", source) or not re.fullmatch(r"\d{2}", sink):
                raise ValueError(f"Directions must use two-digit IDs: {line}")

            key = frozenset({source, sink})
            if key in directions:
                raise ValueError(f"Duplicate direction entry for pair: {line}")

            directions[key] = (source, sink)

    return directions


def parse_filename(path: Path) -> Dict:
    m = FILE_RE.match(path.name)
    if not m:
        raise ValueError(f"Filename does not match expected pattern: {path.name}")

    a = m.group("a")
    b = m.group("b")

    return {
        "file": path.name,
        "path": str(path),
        "pair_a": a,
        "pair_b": b,
        "pair_id": f"{a}_{b}",
        "pair_key": frozenset({a, b}),
    }


def extract_sample_code(sample_name: str) -> str:
    """
    Extract two-digit sample code from names like:
      SAMPLE_01_aligned_filtered -> 01
      SAMPLE_07_aligned_filtered -> 07
    """
    m = SAMPLE_RE.search(str(sample_name).strip())
    if not m:
        raise ValueError(f"Could not extract two-digit code from sample name: {sample_name}")
    return m.group(1)


def classify_row(host1: str, host2: str, ancestry: str, true_source: str, true_sink: str) -> str:
    """
    Correct empirical interpretation:
      - host.1,host.2,trans means host.1 -> host.2
      - host.1,host.2,multiTrans means host.1 -> host.2
      - complex and noAncestry are ambiguous / non-directional

    A row supports the putative direction iff:
      host1 code == true_source and host2 code == true_sink
    """
    ancestry = str(ancestry).strip()
    host1_code = extract_sample_code(host1)
    host2_code = extract_sample_code(host2)

    if ancestry in {"complex", "noAncestry"}:
        return "ambiguous"

    if ancestry in {"trans", "multiTrans"}:
        if host1_code == true_source and host2_code == true_sink:
            return "supports_putative_direction"
        elif host1_code == true_sink and host2_code == true_source:
            return "opposes_putative_direction"
        else:
            return "other"

    return "other"


def summarize_single_file(path: Path, directions: Dict[frozenset, Tuple[str, str]]) -> Tuple[Dict, List[Dict]]:
    meta = parse_filename(path)

    if meta["pair_key"] not in directions:
        raise ValueError(f"No direction entry found for pair in file: {path.name}")

    true_source, true_sink = directions[meta["pair_key"]]

    df = pd.read_csv(path)

    required_cols = {
        "host.1",
        "host.2",
        "ancestry",
        "ancestry.tree.count",
        "both.exist",
        "fraction",
        "any.relationship.tree.count",
    }
    missing = required_cols - set(df.columns)
    if missing:
        raise ValueError(f"{path.name}: missing columns: {sorted(missing)}")

    df["ancestry.tree.count"] = pd.to_numeric(df["ancestry.tree.count"], errors="coerce")
    df["both.exist"] = pd.to_numeric(df["both.exist"], errors="coerce")
    df["any.relationship.tree.count"] = pd.to_numeric(df["any.relationship.tree.count"], errors="coerce")

    df["direction_class"] = df.apply(
        lambda r: classify_row(
            r["host.1"],
            r["host.2"],
            r["ancestry"],
            true_source=true_source,
            true_sink=true_sink,
        ),
        axis=1,
    )

    issues = []

    unique_both_exist = df["both.exist"].dropna().unique()
    if len(unique_both_exist) > 1:
        issues.append(
            {
                **meta,
                "true_source": true_source,
                "true_sink": true_sink,
                "issue_type": "inconsistent_both_exist",
                "detail": f"Multiple both.exist values found: {unique_both_exist.tolist()}",
            }
        )

    unique_any_rel = df["any.relationship.tree.count"].dropna().unique()
    if len(unique_any_rel) > 1:
        issues.append(
            {
                **meta,
                "true_source": true_source,
                "true_sink": true_sink,
                "issue_type": "inconsistent_any_relationship_tree_count",
                "detail": f"Multiple any.relationship.tree.count values found: {unique_any_rel.tolist()}",
            }
        )

    total_both_exist = unique_both_exist[0] if len(unique_both_exist) == 1 else np.nan
    total_any_rel = unique_any_rel[0] if len(unique_any_rel) == 1 else np.nan

    support_count = df.loc[
        df["direction_class"] == "supports_putative_direction", "ancestry.tree.count"
    ].sum()

    oppose_count = df.loc[
        df["direction_class"] == "opposes_putative_direction", "ancestry.tree.count"
    ].sum()

    ambiguous_count = df.loc[
        df["direction_class"] == "ambiguous", "ancestry.tree.count"
    ].sum()

    other_count = df.loc[
        df["direction_class"] == "other", "ancestry.tree.count"
    ].sum()

    observed_sum = df["ancestry.tree.count"].sum()

    if pd.notna(total_any_rel) and observed_sum != total_any_rel:
        issues.append(
            {
                **meta,
                "true_source": true_source,
                "true_sink": true_sink,
                "issue_type": "count_sum_mismatch",
                "detail": f"Sum(ancestry.tree.count)={observed_sum} but any.relationship.tree.count={total_any_rel}",
            }
        )

    if other_count > 0:
        issues.append(
            {
                **meta,
                "true_source": true_source,
                "true_sink": true_sink,
                "issue_type": "unclassified_rows_present",
                "detail": f"{other_count} trees fell into 'other' classification",
            }
        )

    support_fraction_of_rel = safe_div(support_count, total_any_rel)
    oppose_fraction_of_rel = safe_div(oppose_count, total_any_rel)
    ambiguous_fraction_of_rel = safe_div(ambiguous_count, total_any_rel)

    directional_total = support_count + oppose_count
    support_fraction_directional_only = safe_div(support_count, directional_total)
    oppose_fraction_directional_only = safe_div(oppose_count, directional_total)
    net_direction_score = safe_div((support_count - oppose_count), directional_total)

    summary = {
        **meta,
        "true_source": true_source,
        "true_sink": true_sink,
        "n_rows": len(df),
        "both_exist": total_both_exist,
        "any_relationship_tree_count": total_any_rel,
        "support_count": support_count,
        "oppose_count": oppose_count,
        "ambiguous_count": ambiguous_count,
        "other_count": other_count,
        "sum_ancestry_tree_count": observed_sum,
        "support_fraction_of_relationship_trees": support_fraction_of_rel,
        "oppose_fraction_of_relationship_trees": oppose_fraction_of_rel,
        "ambiguous_fraction_of_relationship_trees": ambiguous_fraction_of_rel,
        "support_fraction_directional_only": support_fraction_directional_only,
        "oppose_fraction_directional_only": oppose_fraction_directional_only,
        "directional_tree_count": directional_total,
        "net_direction_score": net_direction_score,
        "predicted_direction": (
            f"{true_source}_to_{true_sink}"
            if support_count > oppose_count
            else f"{true_sink}_to_{true_source}"
            if oppose_count > support_count
            else "tie"
        ),
        "prediction_strength_abs": abs(net_direction_score) if pd.notna(net_direction_score) else np.nan,
    }

    return summary, issues


def make_pair_report(per_pair: pd.DataFrame, issues_df: pd.DataFrame) -> str:
    lines = []
    lines.append("EMPIRICAL PAIRWISE RESULTS SUMMARY")
    lines.append("=" * 80)
    lines.append(f"Files processed: {len(per_pair)}")
    lines.append("")

    lines.append("OVERALL PERFORMANCE ACROSS PAIRS")
    lines.append("-" * 80)
    lines.append(f"Mean support_fraction_of_relationship_trees: {per_pair['support_fraction_of_relationship_trees'].mean():.4f}")
    lines.append(f"Mean oppose_fraction_of_relationship_trees: {per_pair['oppose_fraction_of_relationship_trees'].mean():.4f}")
    lines.append(f"Mean ambiguous_fraction_of_relationship_trees: {per_pair['ambiguous_fraction_of_relationship_trees'].mean():.4f}")
    lines.append(f"Mean support_fraction_directional_only: {per_pair['support_fraction_directional_only'].mean():.4f}")
    lines.append(f"Mean net_direction_score: {per_pair['net_direction_score'].mean():.4f}")
    lines.append(f"Mean prediction_strength_abs: {per_pair['prediction_strength_abs'].mean():.4f}")
    lines.append("")

    lines.append("PAIR-LEVEL MAJORITY CALLS")
    lines.append("-" * 80)
    n_support = (per_pair["support_count"] > per_pair["oppose_count"]).sum()
    n_oppose = (per_pair["oppose_count"] > per_pair["support_count"]).sum()
    n_tie = (per_pair["support_count"] == per_pair["oppose_count"]).sum()
    lines.append(f"Pairs favoring putative direction: {n_support}")
    lines.append(f"Pairs favoring reverse direction: {n_oppose}")
    lines.append(f"Ties: {n_tie}")
    lines.append("")

    lines.append("STRONGEST SUPPORT FOR PUTATIVE DIRECTION")
    lines.append("-" * 80)
    best = per_pair.sort_values(
        ["support_fraction_directional_only", "prediction_strength_abs", "directional_tree_count"],
        ascending=[False, False, False],
    ).head(10)

    for _, row in best.iterrows():
        lines.append(
            f"{row['pair_id']} (source={row['true_source']}, sink={row['true_sink']}): "
            f"support_fraction_directional_only={row['support_fraction_directional_only']:.4f}, "
            f"net_direction_score={row['net_direction_score']:.4f}, "
            f"directional_tree_count={int(row['directional_tree_count'])}, "
            f"ambiguous_fraction={row['ambiguous_fraction_of_relationship_trees']:.4f}"
        )

    lines.append("")
    lines.append("STRONGEST SUPPORT FOR REVERSE DIRECTION")
    lines.append("-" * 80)
    worst = per_pair.sort_values(
        ["support_fraction_directional_only", "prediction_strength_abs", "directional_tree_count"],
        ascending=[True, False, False],
    ).head(10)

    for _, row in worst.iterrows():
        lines.append(
            f"{row['pair_id']} (source={row['true_source']}, sink={row['true_sink']}): "
            f"support_fraction_directional_only={row['support_fraction_directional_only']:.4f}, "
            f"net_direction_score={row['net_direction_score']:.4f}, "
            f"directional_tree_count={int(row['directional_tree_count'])}, "
            f"ambiguous_fraction={row['ambiguous_fraction_of_relationship_trees']:.4f}"
        )

    lines.append("")
    lines.append("MOST AMBIGUOUS PAIRS")
    lines.append("-" * 80)
    amb = per_pair.sort_values(
        ["ambiguous_fraction_of_relationship_trees", "prediction_strength_abs"],
        ascending=[False, True],
    ).head(10)

    for _, row in amb.iterrows():
        lines.append(
            f"{row['pair_id']} (source={row['true_source']}, sink={row['true_sink']}): "
            f"ambiguous_fraction={row['ambiguous_fraction_of_relationship_trees']:.4f}, "
            f"directional_tree_count={int(row['directional_tree_count'])}, "
            f"support_fraction_directional_only={row['support_fraction_directional_only']:.4f}"
        )

    lines.append("")
    lines.append("LEAST AMBIGUOUS PAIRS")
    lines.append("-" * 80)
    least_amb = per_pair.sort_values(
        ["ambiguous_fraction_of_relationship_trees", "directional_tree_count"],
        ascending=[True, False],
    ).head(10)

    for _, row in least_amb.iterrows():
        lines.append(
            f"{row['pair_id']} (source={row['true_source']}, sink={row['true_sink']}): "
            f"ambiguous_fraction={row['ambiguous_fraction_of_relationship_trees']:.4f}, "
            f"directional_tree_count={int(row['directional_tree_count'])}, "
            f"support_fraction_directional_only={row['support_fraction_directional_only']:.4f}"
        )

    lines.append("")
    lines.append("DATA QUALITY / INCONSISTENCY CHECKS")
    lines.append("-" * 80)
    if issues_df.empty:
        lines.append("No obvious consistency problems detected.")
    else:
        for _, row in issues_df.iterrows():
            lines.append(f"{row['file']}: {row['issue_type']} -> {row['detail']}")

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description="Summarise empirical PacBio hostRelationshipSummary pairwise output files."
    )
    parser.add_argument(
        "input_dir",
        nargs="?",
        default=".",
        help="Directory containing *_hostRelationshipSummary.csv files and directions.txt",
    )
    parser.add_argument(
        "--directions",
        default=None,
        help="Path to directions.txt (defaults to <input_dir>/directions.txt)",
    )
    parser.add_argument(
        "--outdir",
        default="empirical_summary_output",
        help="Output directory for summary files",
    )
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    directions_path = Path(args.directions) if args.directions else input_dir / "directions.txt"
    if not directions_path.exists():
        raise SystemExit(f"Directions file not found: {directions_path}")

    directions = load_directions(directions_path)

    files = sorted(input_dir.glob("*_hostRelationshipSummary.csv"))
    if not files:
        raise SystemExit(f"No matching CSV files found in: {input_dir.resolve()}")

    summaries = []
    all_issues = []

    for f in files:
        try:
            summary, issues = summarize_single_file(f, directions)
            summaries.append(summary)
            all_issues.extend(issues)
        except Exception as e:
            meta = {
                "file": f.name,
                "path": str(f),
                "pair_a": np.nan,
                "pair_b": np.nan,
                "pair_id": np.nan,
                "pair_key": np.nan,
                "true_source": np.nan,
                "true_sink": np.nan,
            }
            all_issues.append(
                {
                    **meta,
                    "issue_type": "file_parse_or_read_error",
                    "detail": str(e),
                }
            )

    per_pair = pd.DataFrame(summaries).sort_values(["pair_id"])
    issues_df = pd.DataFrame(all_issues)

    if per_pair.empty:
        raise SystemExit("No files could be successfully parsed.")

    # Helpful summary tables
    pair_table = per_pair[
        [
            "pair_id",
            "true_source",
            "true_sink",
            "both_exist",
            "any_relationship_tree_count",
            "support_count",
            "oppose_count",
            "ambiguous_count",
            "directional_tree_count",
            "support_fraction_of_relationship_trees",
            "oppose_fraction_of_relationship_trees",
            "ambiguous_fraction_of_relationship_trees",
            "support_fraction_directional_only",
            "net_direction_score",
            "predicted_direction",
            "prediction_strength_abs",
        ]
    ].copy()

    overall = pd.DataFrame(
        [
            {
                "n_pairs": len(per_pair),
                "mean_support_fraction_of_relationship_trees": per_pair["support_fraction_of_relationship_trees"].mean(),
                "mean_oppose_fraction_of_relationship_trees": per_pair["oppose_fraction_of_relationship_trees"].mean(),
                "mean_ambiguous_fraction_of_relationship_trees": per_pair["ambiguous_fraction_of_relationship_trees"].mean(),
                "mean_support_fraction_directional_only": per_pair["support_fraction_directional_only"].mean(),
                "mean_oppose_fraction_directional_only": per_pair["oppose_fraction_directional_only"].mean(),
                "mean_net_direction_score": per_pair["net_direction_score"].mean(),
                "mean_prediction_strength_abs": per_pair["prediction_strength_abs"].mean(),
                "pairs_favoring_putative_direction": int((per_pair["support_count"] > per_pair["oppose_count"]).sum()),
                "pairs_favoring_reverse_direction": int((per_pair["oppose_count"] > per_pair["support_count"]).sum()),
                "pairs_tied": int((per_pair["support_count"] == per_pair["oppose_count"]).sum()),
            }
        ]
    )

    pair_table.to_csv(outdir / "per_pair_summary.csv", index=False)
    overall.to_csv(outdir / "overall_summary.csv", index=False)
    issues_df.to_csv(outdir / "data_quality_issues.csv", index=False)

    # Weighted overall summary across all trees pooled across all pairs
    pooled_support = per_pair["support_count"].sum()
    pooled_oppose = per_pair["oppose_count"].sum()
    pooled_ambiguous = per_pair["ambiguous_count"].sum()
    pooled_total = per_pair["any_relationship_tree_count"].sum()
    pooled_directional = pooled_support + pooled_oppose

    pooled = pd.DataFrame(
        [
            {
                "pooled_support_count": pooled_support,
                "pooled_oppose_count": pooled_oppose,
                "pooled_ambiguous_count": pooled_ambiguous,
                "pooled_total_relationship_tree_count": pooled_total,
                "pooled_directional_tree_count": pooled_directional,
                "pooled_support_fraction_of_relationship_trees": safe_div(pooled_support, pooled_total),
                "pooled_oppose_fraction_of_relationship_trees": safe_div(pooled_oppose, pooled_total),
                "pooled_ambiguous_fraction_of_relationship_trees": safe_div(pooled_ambiguous, pooled_total),
                "pooled_support_fraction_directional_only": safe_div(pooled_support, pooled_directional),
                "pooled_net_direction_score": safe_div((pooled_support - pooled_oppose), pooled_directional),
            }
        ]
    )
    pooled.to_csv(outdir / "pooled_tree_level_summary.csv", index=False)

    report = make_pair_report(per_pair, issues_df)
    (outdir / "pattern_report.txt").write_text(report)

    print(f"Processed {len(per_pair)} files successfully.")
    print(f"Outputs written to: {outdir.resolve()}")
    print()
    print(report)


if __name__ == "__main__":
    main()
