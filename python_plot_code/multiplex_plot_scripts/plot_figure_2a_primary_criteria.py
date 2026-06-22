import argparse
from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def normalize_method_name(name: str) -> str:
    if pd.isna(name):
        return np.nan

    s = str(name).strip()
    s = re.sub(r"\s+", " ", s)
    s_lower = s.lower()

    if s_lower == "manual":
        return "Manual"
    elif "moments tri" in s_lower and "non zero" in s_lower:
        return "Moments TriLevel\nFirst Non Zero"
    elif s_lower == "moments":
        return "Moments"
    elif "rosin" in s_lower and "non zero" in s_lower:
        return "Rosin Non Zero"
    elif "faint" in s_lower:
        return "μ+3σ Faint"
    elif "moderate" in s_lower:
        return "μ+3σ Moderate"
    elif "strong" in s_lower:
        return "μ+3σ Strong"
    else:
        return s


def main():
    parser = argparse.ArgumentParser(
        description="Plot Figure 2a: primary robustness criteria for phenotype detection method selection."
    )
    parser.add_argument("--csv", required=True, help="Path to phenotype detection ranking CSV")
    parser.add_argument("--out", required=True, help="Path to output image")
    args = parser.parse_args()

    csv_path = Path(args.csv)
    out_path = Path(args.out)

    df = pd.read_csv(csv_path)

    df["Method_Label"] = df["Method_Name"].apply(normalize_method_name)
    df["Average_R"] = pd.to_numeric(df["Average_R"], errors="coerce")
    df["Rank_tile_artefact"] = pd.to_numeric(df["Rank_tile_artefact"], errors="coerce")

    df = df[df["Method_Label"].notna()].copy()
    df = df.sort_values("Rank_tile_artefact", ascending=True).reset_index(drop=True)

    default_color = "#9FB3C8"
    manual_color = "#72B7B2"
    rosin_color = "#F58518"

    colors = []
    for m in df["Method_Label"]:
        if m == "Manual":
            colors.append(manual_color)
        elif m == "Rosin Non Zero":
            colors.append(rosin_color)
        else:
            colors.append(default_color)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6.0), sharey=True)
    y = np.arange(len(df))

    manual_idx = df.index[df["Method_Label"] == "Manual"][0]
    rosin_idx = df.index[df["Method_Label"] == "Rosin Non Zero"][0]

    # Panel a
    ax = axes[0]
    ax.barh(y, df["Rank_tile_artefact"], color=colors, edgecolor="black", linewidth=1.0)

    ax.set_yticks(y)
    ax.set_yticklabels(df["Method_Label"])
    ax.set_xlabel("Tile artefact rank (lower is better)")
    ax.set_title("Tile artefact burden")
    ax.xaxis.grid(True, linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)

    xmax_left = max(df["Rank_tile_artefact"]) + 1.8
    ax.set_xlim(0, xmax_left)
    ax.invert_yaxis()

    for i, val in enumerate(df["Rank_tile_artefact"]):
        ax.text(val + 0.08, i, f"{int(val)}", va="center", ha="left", fontsize=9)

    rosin_rank = df.loc[rosin_idx, "Rank_tile_artefact"]
    ax.text(
        rosin_rank + 0.60,
        rosin_idx,
        "Selected",
        va="center",
        ha="left",
        fontsize=10,
        fontweight="bold",
        color="black",
    )

    # Panel b
    ax = axes[1]
    ax.barh(y, df["Average_R"], color=colors, edgecolor="black", linewidth=1.0)

    ax.set_yticks(y)
    ax.tick_params(axis="y", labelleft=False)  # hides labels only on panel b
    ax.set_xlabel("Average Pearson coefficient R")
    ax.set_title("Cross-panel consistency")
    ax.xaxis.grid(True, linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)

    xmax_right = max(df["Average_R"]) + 0.24
    ax.set_xlim(0, xmax_right)

    for i, val in enumerate(df["Average_R"]):
        ax.text(val + 0.006, i, f"{val:.3f}", va="center", ha="left", fontsize=9)

    manual_val = df.loc[manual_idx, "Average_R"]
    ax.text(
        manual_val + 0.07,
        manual_idx - 0.1,
        "Highest R",
        va="top",
        ha="left",
        fontsize=10,
        fontweight="bold",
        color="black",
    )

    # Panel letters
    axes[0].text(-0.17, 1.03, "a", transform=axes[0].transAxes, fontsize=14, fontweight="bold")
    axes[1].text(-0.17, 1.03, "b", transform=axes[1].transAxes, fontsize=14, fontweight="bold")

    fig.suptitle(
        "Primary robustness criteria for phenotype detection method selection",
        y=1.01,
        fontsize=14,
    )

    plt.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    # plt.show()


if __name__ == "__main__":
    main()