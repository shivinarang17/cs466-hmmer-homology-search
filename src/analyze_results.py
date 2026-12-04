"""
This script generates reproducible analysis plots and meta-analysis for benchmark results.
We directly reference these generated plots in the presentation and the final report.

HOW TO RUN:
    python src/analyze_results.py --input results/final/results.csv \
        --out results/final/analysis
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


METHODS = ("HMMER", "BLASTP")
COLORS = {"HMMER": "#2f6f9f", "BLASTP": "#d97732"}


def load_results(path):
    df = pd.read_csv(path)
    required = {
        "family", "k", "rep", "method", "roc_auc", "pr_auc",
        "build_s", "search_s", "n_pos", "n_neg",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")
    df["total_s"] = df["build_s"] + df["search_s"]
    df["method"] = pd.Categorical(df["method"], categories=METHODS, ordered=True)
    return df


def grouped_summary(df):
    grouped = df.groupby(["family", "method", "k"], observed=True)
    out = grouped[["roc_auc", "pr_auc", "build_s", "search_s", "total_s"]].agg(
        ["mean", "std", "min", "max", "count"]
    ).reset_index()
    for metric in ("roc_auc", "pr_auc", "build_s", "search_s", "total_s"):
        out[(metric, "ci95")] = 1.96 * out[(metric, "std")] / np.sqrt(out[(metric, "count")])
    out.columns = ["_".join(c).strip("_") if isinstance(c, tuple) else c for c in out.columns]
    return out


def plot_metric_trends(df, out):
    families = sorted(df["family"].unique())
    fig, axes = plt.subplots(2, len(families), figsize=(6 * len(families), 8), squeeze=False)
    for col, family in enumerate(families):
        subset = df[df["family"] == family]
        for row, metric, title in ((0, "roc_auc", "ROC-AUC"), (1, "pr_auc", "PR-AUC")):
            ax = axes[row, col]
            for method in METHODS:
                g = subset[subset["method"] == method].groupby("k")[metric].agg(["mean", "std", "count"])
                ci = 1.96 * g["std"].fillna(0) / np.sqrt(g["count"])
                ax.errorbar(g.index, g["mean"], yerr=ci, marker="o", capsize=3,
                            color=COLORS[method], label=method)
            ax.axhline(0.5, color="#888888", linestyle="--", linewidth=0.8, label="random" if row == 0 else None)
            ax.set_xscale("log")
            ax.set_ylim(0.45, 1.02)
            ax.set_xlabel("Training sequences (k)")
            ax.set_ylabel(metric)
            ax.set_title(f"{family}: {title}")
            ax.grid(alpha=0.2)
            if row == 0 and col == 0:
                ax.legend(frameon=False)
    fig.suptitle("Detection performance versus training-set size", y=1.02, fontsize=14)
    fig.tight_layout()
    fig.savefig(out / "accuracy_vs_training_size.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_runtime(df, out):
    families = sorted(df["family"].unique())
    fig, axes = plt.subplots(1, len(families), figsize=(6 * len(families), 4.5), squeeze=False)
    for col, family in enumerate(families):
        ax = axes[0, col]
        subset = df[df["family"] == family]
        for method in METHODS:
            g = subset[subset["method"] == method].groupby("k")["total_s"].agg(["mean", "std", "count"])
            ci = 1.96 * g["std"].fillna(0) / np.sqrt(g["count"])
            ax.errorbar(g.index, g["mean"], yerr=ci, marker="o", capsize=3,
                        color=COLORS[method], label=method)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Training sequences (k)")
        ax.set_ylabel("Build + search time (seconds)")
        ax.set_title(f"{family}: runtime")
        ax.grid(alpha=0.2, which="both")
        if col == 0:
            ax.legend(frameon=False)
    fig.suptitle("Runtime scaling", y=1.02, fontsize=14)
    fig.tight_layout()
    fig.savefig(out / "runtime_vs_training_size.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_method_gaps(df, out):
    families = sorted(df["family"].unique())
    fig, axes = plt.subplots(1, len(families), figsize=(6 * len(families), 4.5), squeeze=False)
    for col, family in enumerate(families):
        ax = axes[0, col]
        subset = df[df["family"] == family]
        means = subset.groupby(["k", "method"], observed=True)[["roc_auc", "pr_auc"]].mean().unstack("method")
        for metric, marker in (("roc_auc", "o"), ("pr_auc", "s")):
            gap = means[metric]["HMMER"] - means[metric]["BLASTP"]
            ax.plot(gap.index, gap, marker=marker, label=f"{metric.upper()}: HMMER - BLASTP")
        ax.axhline(0, color="#666666", linewidth=0.9)
        ax.set_xscale("log")
        ax.set_xlabel("Training sequences (k)")
        ax.set_ylabel("Metric difference")
        ax.set_title(f"{family}: method gap")
        ax.grid(alpha=0.2)
        if col == 0:
            ax.legend(frameon=False)
    fig.suptitle("Which method has the advantage?", y=1.02, fontsize=14)
    fig.tight_layout()
    fig.savefig(out / "method_gap_vs_training_size.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_replicate_distributions(df, out):
    families = sorted(df["family"].unique())
    ks = sorted(df["k"].unique())
    selected = [k for k in (1, 2, 5, 10, 20, 50) if k in ks]
    fig, axes = plt.subplots(1, len(families), figsize=(7 * len(families), 5), squeeze=False)
    for col, family in enumerate(families):
        ax = axes[0, col]
        subset = df[df["family"] == family]
        positions, values, labels, colors = [], [], [], []
        pos = 1
        for k in selected:
            for method in METHODS:
                vals = subset[(subset["k"] == k) & (subset["method"] == method)]["roc_auc"].dropna().tolist()
                values.append(vals)
                positions.append(pos)
                labels.append(f"{k}\n{method}")
                colors.append(COLORS[method])
                pos += 1
            pos += 1
        bp = ax.boxplot(values, positions=positions, widths=0.65, patch_artist=True, showmeans=True,
                        meanprops={"marker": "D", "markerfacecolor": "black", "markersize": 4})
        for patch, color in zip(bp["boxes"], colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.55)
        ax.set_xticks(positions, labels, rotation=0)
        ax.set_ylim(0.45, 1.02)
        ax.set_ylabel("ROC-AUC")
        ax.set_title(f"{family}: replicate distributions")
        ax.grid(axis="y", alpha=0.2)
    fig.suptitle("Variation across random training subsets", y=1.02, fontsize=14)
    fig.tight_layout()
    fig.savefig(out / "replicate_distributions.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_speedup(df, out):
    mean = df.groupby(["family", "method", "k"], observed=True)["total_s"].mean().unstack("method")
    speedup = mean["BLASTP"] / mean["HMMER"]
    families = sorted(df["family"].unique())
    matrix = np.array([[speedup[family].get(k, np.nan) for k in sorted(df[df["family"] == family]["k"].unique())]
                       for family in families])
    ks = sorted(df["k"].unique())
    fig, ax = plt.subplots(figsize=(8, 2.8 + 0.5 * len(families)))
    # Use a light-to-teal ombre so the speedup values remain readable in
    # presentation screenshots and printed copies.  A white annotation box
    # keeps the labels legible even in the darkest cells.
    speedup_cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "speedup_ombre",
        ["#f1f7f6", "#c7e7df", "#91cfc3", "#5aa99e", "#2f746f"],
    )
    image = ax.imshow(matrix, aspect="auto", cmap=speedup_cmap)
    ax.set_xticks(range(len(ks)), ks)
    ax.set_yticks(range(len(families)), families)
    ax.set_xlabel("Training sequences (k)")
    ax.set_ylabel("Family")
    ax.set_title("BLASTP runtime divided by HMMER runtime")
    for i in range(len(families)):
        for j in range(len(ks)):
            value = matrix[i, j]
            if np.isfinite(value):
                ax.text(
                    j, i, f"{value:.1f}x", ha="center", va="center", fontsize=9,
                    color="#173b3a", fontweight="semibold",
                    bbox={"boxstyle": "round,pad=0.18", "facecolor": "white",
                          "edgecolor": "none", "alpha": 0.72},
                )
    fig.colorbar(image, ax=ax, label="BLASTP / HMMER runtime")
    fig.tight_layout()
    fig.savefig(out / "runtime_speedup_heatmap.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def write_meta_analysis(df, summary, out):
    lines = ["# Benchmark meta-analysis", "", "Generated from the detailed benchmark CSV.", ""]
    lines.append("## Dataset and design checks")
    for family, g in df.groupby("family"):
        n_pos = [int(x) for x in sorted(g["n_pos"].unique())]
        n_neg = [int(x) for x in sorted(g["n_neg"].unique())]
        lines.append(f"- **{family}**: positives={n_pos}, negatives={n_neg}, rows={len(g)}")
    lines.append("")
    lines.append("## Main findings")
    for family in sorted(df["family"].unique()):
        sub = df[df["family"] == family]
        max_k = sub["k"].max()
        best = sub[sub["k"] == max_k].groupby("method", observed=True)[["roc_auc", "pr_auc", "total_s"]].mean()
        lines.append(f"- **{family} at k={max_k}**: " + "; ".join(
            f"{method} ROC-AUC={row.roc_auc:.3f}, PR-AUC={row.pr_auc:.3f}, runtime={row.total_s:.3f}s"
            for method, row in best.iterrows()
        ))
        for metric in ("roc_auc", "pr_auc"):
            pivot = sub.groupby(["k", "method"], observed=True)[metric].mean().unstack("method")
            if {"HMMER", "BLASTP"}.issubset(pivot.columns):
                gap = pivot["HMMER"] - pivot["BLASTP"]
                nonnegative = gap[gap >= 0]
                first = nonnegative.index.min() if len(nonnegative) else None
                lines.append(f"  - First k where HMMER mean {metric.upper()} >= BLASTP: {first if first is not None else 'not observed'}")
        speed = best.loc["BLASTP", "total_s"] / best.loc["HMMER", "total_s"]
        lines.append(f"  - BLASTP/HMMER runtime ratio at k={max_k}: {speed:.1f}x")
    lines.extend(["", "## Interpretation cautions"])
    lines.append("- Negatives come from unrelated Pfam families, so the task may be easier than remote-homology detection.")
    if "n_train_clusters" in df.columns:
        lines.append("- Training and positive test sequences are separated by whole MMseqs2 clusters; one-time clustering is not included in method runtime.")
    else:
        lines.append("- This analysis summarizes repeated random subsets; it does not replace cluster-based train/test splitting.")
        lines.append("- Runtime includes profile/database construction and search, but not the one-time leakage-filter preprocessing.")
    if "n_seed" in df.columns:
        lines.append("- This is a seed-only sensitivity analysis; it does not use the Pfam full-family alignment.")
        lines.append("- Seed-only test sets are small (15 PF00042 positives and 3 PF00046 positives), so these AUC estimates are less stable than the full-family v3 estimates.")
    lines.append("- Near-perfect AUC values should be interpreted with the negative-set design and split strategy in mind.")
    (out / "meta_analysis.md").write_text("\n".join(lines) + "\n")


def write_metric_tables(summary, out):
    """Write compact tables suitable for reports and presentation slides."""
    columns = [
        "family", "k", "method", "roc_auc_mean", "roc_auc_std",
        "pr_auc_mean", "pr_auc_std", "total_s_mean", "total_s_std",
    ]
    summary[columns].to_csv(out / "quantitative_metrics.csv", index=False)

    rows = []
    for _, row in summary.sort_values(["family", "k", "method"]).iterrows():
        rows.append({
            "Family": row["family"],
            "Training sequences": int(row["k"]),
            "Method": row["method"],
            "ROC-AUC (mean ± SD)": f"{row['roc_auc_mean']:.3f} ± {row['roc_auc_std']:.3f}",
            "PR-AUC (mean ± SD)": f"{row['pr_auc_mean']:.3f} ± {row['pr_auc_std']:.3f}",
            "Runtime (s, mean ± SD)": f"{row['total_s_mean']:.3f} ± {row['total_s_std']:.3f}",
        })
    table = pd.DataFrame(rows)
    table.to_csv(out / "quantitative_metrics_slide.csv", index=False)
    (out / "quantitative_metrics.md").write_text(
        "# Quantitative v3 metrics\n\n"
        "Values are means ± standard deviations across the 20 random replicates.\n\n"
        + table.to_markdown(index=False) + "\n"
    )


def plot_quantitative_table(summary, out):
    """Render compact quantitative summary tables as slide-ready PNG figures."""
    ordered = summary.sort_values(["family", "k", "method"])
    auc_rows, runtime_rows = [], []
    for (family, k), group in ordered.groupby(["family", "k"], sort=True):
        values = {row["method"]: row for _, row in group.iterrows()}
        auc_rows.append([
            family, str(int(k)),
            f"{values['HMMER']['roc_auc_mean']:.3f} ± {values['HMMER']['roc_auc_std']:.3f}",
            f"{values['BLASTP']['roc_auc_mean']:.3f} ± {values['BLASTP']['roc_auc_std']:.3f}",
            f"{values['HMMER']['pr_auc_mean']:.3f} ± {values['HMMER']['pr_auc_std']:.3f}",
            f"{values['BLASTP']['pr_auc_mean']:.3f} ± {values['BLASTP']['pr_auc_std']:.3f}",
        ])
        runtime_rows.append([
            family, str(int(k)),
            f"{values['HMMER']['total_s_mean']:.3f} ± {values['HMMER']['total_s_std']:.3f}",
            f"{values['BLASTP']['total_s_mean']:.3f} ± {values['BLASTP']['total_s_std']:.3f}",
        ])

    def render(rows, headers, title, filename, widths):
        fig, ax = plt.subplots(figsize=(12, 0.55 * len(rows) + 1.8))
        ax.axis("off")
        table = ax.table(cellText=rows, colLabels=headers, cellLoc="center",
                         colLoc="center", colWidths=widths, loc="center")
        table.auto_set_font_size(False)
        table.set_fontsize(11)
        table.scale(1, 1.65)
        for (row, col), cell in table.get_celld().items():
            cell.set_edgecolor("#d4e5e2")
            if row == 0:
                cell.set_facecolor("#2f746f")
                cell.set_text_props(color="white", weight="bold")
            else:
                cell.set_facecolor("#f1f7f6" if row % 2 else "#dcefeb")
        ax.set_title(title, fontsize=16, weight="bold", pad=16, color="#173b3a")
        fig.tight_layout()
        fig.savefig(out / filename, dpi=220, bbox_inches="tight", facecolor="white")
        plt.close(fig)

    render(
        auc_rows,
        ["Family", "Training\nsequences", "HMMER\nROC-AUC", "BLASTP\nROC-AUC",
         "HMMER\nPR-AUC", "BLASTP\nPR-AUC"],
        "v3 quantitative accuracy results (mean ± SD; 20 replicates)",
        "quantitative_auc_table.png", [0.16, 0.15, 0.18, 0.18, 0.18, 0.18],
    )
    render(
        runtime_rows,
        ["Family", "Training\nsequences", "HMMER runtime\n(seconds)", "BLASTP runtime\n(seconds)"],
        "v3 runtime results (mean ± SD; 20 replicates)",
        "quantitative_runtime_table.png", [0.20, 0.18, 0.30, 0.30],
    )


def plot_runtime_ci_table(summary, out):
    """Render runtime means and 95% CIs in a speedup-table-like figure."""
    families = sorted(summary["family"].unique())
    ks = sorted(summary["k"].unique())
    cells = []
    for family in families:
        row = []
        for k in ks:
            subset = summary[(summary["family"] == family) & (summary["k"] == k)]
            values = {r["method"]: r for _, r in subset.iterrows()}
            hmmer = values["HMMER"]
            blastp = values["BLASTP"]
            row.append(
                f"HMMER {hmmer['total_s_mean']:.3f}s ± {hmmer['total_s_ci95']:.3f}\n"
                f"BLASTP {blastp['total_s_mean']:.3f}s ± {blastp['total_s_ci95']:.3f}"
            )
        cells.append(row)

    fig, ax = plt.subplots(figsize=(3.0 * len(ks) + 1.8, 1.8 * len(families) + 2.0))
    ax.axis("off")
    table = ax.table(
        cellText=cells,
        rowLabels=families,
        colLabels=[f"k={k}" for k in ks],
        cellLoc="center",
        rowLoc="center",
        colLoc="center",
        loc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1, 2.1)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("#d4e5e2")
        if row == 0 or col == -1:
            cell.set_facecolor("#2f746f")
            cell.set_text_props(color="white", weight="bold")
        else:
            cell.set_facecolor("#f1f7f6" if row % 2 else "#dcefeb")
    ax.set_title(
        "v4 runtime by training size (mean ± 95% CI; 20 replicates)",
        fontsize=15, weight="bold", pad=18, color="#173b3a",
    )
    fig.tight_layout()
    fig.savefig(out / "runtime_ci_table.png", dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="results/final/results.csv")
    parser.add_argument("--out", default="results/final/analysis")
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    df = load_results(args.input)
    summary = grouped_summary(df)
    summary.to_csv(out / "summary_with_ci.csv", index=False)
    plot_metric_trends(df, out)
    plot_runtime(df, out)
    plot_method_gaps(df, out)
    plot_replicate_distributions(df, out)
    plot_speedup(df, out)
    write_metric_tables(summary, out)
    plot_quantitative_table(summary, out)
    plot_runtime_ci_table(summary, out)
    write_meta_analysis(df, summary, out)
    print(f"Analyzed {len(df)} rows across {df['family'].nunique()} families.")
    print(f"Wrote plots and meta-analysis to {out}")


if __name__ == "__main__":
    main()
