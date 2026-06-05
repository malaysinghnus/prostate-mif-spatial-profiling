import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


KIT_KEYS = ["PDL1", "PD1", "Tact"]
KIT_LABELS = {
    "PDL1": "PD-L1",
    "PD1": "PD-1",
    "Tact": "T-act"
}
KIT_COLORS = {
    "PDL1": "#4C78A8",   # blue
    "PD1": "#72B7B2",    # teal
    "Tact": "#F58518"    # orange
}


def build_success_summary(df):
    rows = []
    for kit in KIT_KEYS:
        diff = df[f"diff_MI_{kit}"]
        n_total = diff.notna().sum()
        n_success = (diff > 0).sum()
        n_fail = (diff <= 0).sum()
        pct_success = 100.0 * n_success / n_total if n_total > 0 else np.nan

        rows.append({
            "KitKey": kit,
            "Kit": KIT_LABELS[kit],
            "Total": n_total,
            "MI increased": n_success,
            "MI not increased": n_fail,
            "Success rate (%)": pct_success
        })
    return pd.DataFrame(rows)


def plot_paired_mi(df, out_path):
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.8), sharey=True)
    rng = np.random.default_rng(42)

    for ax, kit in zip(axes, KIT_KEYS):
        before = df[f"initial_MI_{kit}"].to_numpy()
        after = df[f"final_MI_{kit}"].to_numpy()

        valid = ~(np.isnan(before) | np.isnan(after))
        before = before[valid]
        after = after[valid]

        color = KIT_COLORS[kit]

        # paired lines
        for b, a in zip(before, after):
            ax.plot([0, 1], [b, a], color=color, alpha=0.12, linewidth=0.7)

        # jittered points
        x_before = rng.normal(0, 0.02, size=len(before))
        x_after = rng.normal(1, 0.02, size=len(after))

        ax.scatter(x_before, before, s=14, alpha=0.5, color=color, edgecolor="none")
        ax.scatter(x_after, after, s=14, alpha=0.5, color=color, edgecolor="none")

        # medians
        ax.scatter(0, np.median(before), marker="_", s=900, linewidths=2.2, color="black")
        ax.scatter(1, np.median(after), marker="_", s=900, linewidths=2.2, color="black")

        n_total = len(before)
        n_improved = np.sum((after - before) > 0)

        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Before", "After"])
        ax.set_title(KIT_LABELS[kit])
        ax.set_ylabel("Mutual information")
        ax.yaxis.grid(True, linestyle="--", alpha=0.35)
        ax.set_axisbelow(True)

        success_pct = 100.0 * n_improved / n_total if n_total > 0 else np.nan

        ax.text(
            0.5,
            0.95,
            f" MI Improved: {success_pct:.1f}%",
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=9,
            fontweight="bold"
        )

        # ax.text(
        #     0.5,
        #     0.95,
        #     f" MI Improved: {n_improved}/{n_total}",
        #     transform=ax.transAxes,
        #     ha="center",
        #     va="top",
        #     fontsize=9,
        #     fontweight="bold"
        # )

    fig.suptitle("Mutual Information (MI) before and after registration", y=1.02)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_sorted_mi_lines(df, out_path):
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.8), sharey=True)

    for ax, kit in zip(axes, KIT_KEYS):
        initial = df[f"initial_MI_{kit}"].to_numpy()
        final = df[f"final_MI_{kit}"].to_numpy()

        valid = ~(np.isnan(initial) | np.isnan(final))
        initial = initial[valid]
        final = final[valid]

        order = np.argsort(final)
        initial_sorted = initial[order]
        final_sorted = final[order]

        x = np.arange(1, len(final_sorted) + 1)
        color = KIT_COLORS[kit]

        ax.plot(
            x,
            initial_sorted,
            linestyle="--",
            linewidth=1.5,
            alpha=0.8,
            color=color,
            label="Initial MI"
        )
        ax.plot(
            x,
            final_sorted,
            linestyle="-",
            linewidth=2.2,
            color=color,
            label="Final MI"
        )

        ax.set_title(KIT_LABELS[kit])
        ax.set_xlabel("Image pairs sorted by final MI")
        ax.set_ylabel("Mutual information")
        ax.yaxis.grid(True, linestyle="--", alpha=0.35)
        ax.set_axisbelow(True)

        n_total = len(final_sorted)
        n_improved = np.sum((final_sorted - initial_sorted) > 0)

        success_pct = 100.0 * n_improved / n_total if n_total > 0 else np.nan

        ax.text(
            0.5,
            0.95,
            f" MI Improved: {success_pct:.1f}%",
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=9,
            fontweight="bold"
        )

        # ax.text(
        #     0.5,
        #     0.95,
        #     f" MI Improved: {n_improved}/{n_total}",
        #     transform=ax.transAxes,
        #     ha="center",
        #     va="top",
        #     fontsize=9,
        #     fontweight="bold"
        # )

        ax.legend(frameon=False, fontsize=8, loc="lower right")

    fig.suptitle("Mutual Information (MI) before and after registration", y=1.02)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_success_rate(success_df, out_path):
    fig, ax = plt.subplots(figsize=(7, 5.8))

    x = np.arange(len(success_df))
    colors = [KIT_COLORS[k] for k in success_df["KitKey"]]

    ax.bar(
        x,
        success_df["Success rate (%)"],
        width=0.58,
        color=colors,
        edgecolor="black",
        linewidth=1.2
    )

    ax.set_xticks(x)
    ax.set_xticklabels(success_df["Kit"])
    ax.set_ylabel("Image pairs with increased MI (%)")
    ax.set_ylim(0, 104)
    ax.set_title("Mutual Information (MI) before and after registration")

    ax.yaxis.grid(True, linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)

    for i, row in success_df.iterrows():
        ax.text(
            i,
            min(row["Success rate (%)"] + 1.5, 102.5),
            f'{row["Success rate (%)"]:.1f}%',
            ha="center",
            va="bottom",
            fontsize=10,
            fontweight="bold"
        )

    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_delta_mi_boxplot(df, out_path):
    groups = []
    labels = []
    colors = []

    for kit in KIT_KEYS:
        groups.append(df[f"diff_MI_{kit}"].dropna().to_numpy())
        labels.append(KIT_LABELS[kit])
        colors.append(KIT_COLORS[kit])

    fig, ax = plt.subplots(figsize=(7, 5))

    bp = ax.boxplot(
        groups,
        positions=[1, 2, 3],
        widths=0.5,
        patch_artist=True,
        showfliers=False
    )

    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.45)
        patch.set_edgecolor("black")

    for median in bp["medians"]:
        median.set_color("black")
        median.set_linewidth(1.5)

    rng = np.random.default_rng(42)
    for i, (values, color) in enumerate(zip(groups, colors), start=1):
        x_jitter = rng.normal(i, 0.05, size=len(values))
        ax.scatter(x_jitter, values, alpha=0.45, s=16, color=color, edgecolor="none")

    ax.axhline(0, linestyle="--", linewidth=1, color="black")
    ax.set_xticks([1, 2, 3])
    ax.set_xticklabels(labels)
    ax.set_ylabel("Change in Mutual Information after registration")
    ax.set_title("Distribution of ΔMI by kit")

    ax.yaxis.grid(True, linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)

    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Plot registration metrics for manuscript figures.")
    parser.add_argument(
        "--csv",
        type=str,
        required=True,
        help="Path to Registration_metrics_4_all_batches_share.csv"
    )
    parser.add_argument(
        "--outdir",
        type=str,
        default="registration_metric_plots",
        help="Directory to save output figures"
    )
    args = parser.parse_args()

    csv_path = Path(args.csv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(csv_path)

    success_df = build_success_summary(df)

    print("\nRegistration success summary:")
    print(success_df[["Kit", "MI increased", "Total", "Success rate (%)"]].to_string(index=False))

    plot_paired_mi(df, outdir / "Figure_5c_paired_MI_plot.png")
    plot_sorted_mi_lines(df, outdir / "Supplementary_sorted_MI_lines.png")
    plot_success_rate(success_df, outdir / "Figure_5d_registration_success_rate.png")
    plot_delta_mi_boxplot(df, outdir / "Supplementary_delta_MI_boxplot.png")

    print(f"\nSaved figures to: {outdir.resolve()}")


if __name__ == "__main__":
    main()