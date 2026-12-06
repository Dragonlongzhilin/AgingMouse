"""Rebuild Figure 4d from 1 kb ANANSE influence and edgeR statistics.

Run from the project root with Matplotlib, NumPy, and pandas.
Inputs are the ANANSE summary and frozen TF selection. Outputs are the
figure pair, the plotted point table, and the selection validation table.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize


# ---- Inputs and settings ----

SOURCE_ROOT = Path(
    "/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1"
)
TABLES = (
    SOURCE_ROOT
    / "result/GRN/ANANSE_H3K27ac_20260830/cell_types/TOP30_summary/tables"
)
FULL_SUMMARY = TABLES / (
    "30celltypes_1kb_top500kInfluenceEdges_TF_FDRlt005_"
    "sigTargetsGE100_combined_delta_prob_20261008_plot_data.csv"
)
FROZEN_SELECTION = TABLES / "top30_1kb_edgesGE1000_influenceGT090_TF_plot_data.csv"
OUTPUT_STEM = Path("results/figures/figure4/fig4d")
PLOT_TABLE = Path("results/tables/tf_target_expression/tf_target_points.tsv")
VALIDATION = Path("results/validation/tf_target_expression.tsv")

TF_LOG_FC = "TF_edgeR_logFC_Old_vs_Young"
TARGET_LOG_FC = "mean_target_logFC_FDR05_direct"
TARGET_COUNT = "n_FDR05_direct_targets"
INFLUENCE = "influence_score"
KEY = ["context_id", "direction_short", "factor"]
DIRECTION_COUNTS = {"Old-down": 144, "Old-up": 127}
X_LIMITS = (-3.6, 3.6)
Y_LIMITS = (-1.05, 1.05)
POINT_AREA_SCALE = 0.48
INFLUENCE_LIMITS = (0.90, 1)
FIGURE_SIZE = (5.35, 5.74)
FIGURE_DPI = 300

LABELS = [
    ("kidney:Fibroblasts", "Old-up", "Egr2", "Kidney: Fibroblast", (3.35, 0.58)),
    ("kidney:Fibroblasts", "Old-up", "Pparg", "Kidney: Fibroblast", (2.66, 0.41)),
    ("spleen:B_cells", "Old-up", "Tbx21", "Spleen: B cells", (3.12, 0.22)),
    ("muscle:Fibro_adipogenic_progenitors", "Old-up", "Nr3c2", "Muscle: FAPs", (1.88, 0.20)),
    ("liver:Hepatocytes", "Old-down", "Mafb", "Liver: Hepatocytes", (-0.73, -0.81)),
    ("muscle:Myonuclei", "Old-down", "Nr4a1", "Muscle: Myonuclei", (-1.56, -0.52)),
    ("BAT:Brown_adipocytes", "Old-down", "Foxo1", "BAT: Brown adipocytes", (-3.00, -0.25)),
    ("BAT:Brown_adipocytes", "Old-down", "Tead1", "BAT: Brown adipocytes", (-3.22, -0.12)),
]


# ---- Select points and check against the frozen table ----

def point_area(target_count):
    """Keep the historical target-count to area transformation."""
    return 5.0 + 240.0 * (np.asarray(target_count) / 2000.0) ** 0.85


def read_points():
    summary = pd.read_csv(FULL_SUMMARY)
    frozen = pd.read_csv(FROZEN_SELECTION).set_index(KEY).sort_index()

    assert len(summary) == 508
    assert summary.context_id.nunique() == 29
    assert not summary.duplicated(KEY).any()
    assert summary.width.eq("1kb").all()
    assert summary.TF_edgeR_FDR.lt(0.05).all()
    assert summary[TARGET_COUNT].ge(100).all()

    points = summary.loc[
        summary.selection_rank.le(30)
        & summary.n_top500k_influence_edges.ge(1000)
        & summary[INFLUENCE].round(12).gt(0.90)
    ].set_index(KEY).sort_index()
    assert len(points) == 271
    assert points.index.get_level_values("context_id").nunique() == 29
    assert (
        points.index.get_level_values("direction_short").value_counts().to_dict()
        == DIRECTION_COUNTS
    )
    pd.testing.assert_index_equal(points.index, frozen.index)

    frozen_columns = {
        "selection_rank": "celltype_selection_rank",
        TF_LOG_FC: "TF_log2FC_Old_vs_Young",
        TARGET_LOG_FC: "mean_target_log2FC_FDR05_direct",
        "TF_edgeR_FDR": "TF_edgeR_FDR",
        INFLUENCE: INFLUENCE,
        TARGET_COUNT: TARGET_COUNT,
        "n_top500k_influence_edges": "n_top500k_influence_edges",
    }
    np.testing.assert_allclose(
        points[list(frozen_columns)],
        frozen[list(frozen_columns.values())],
        atol=1e-12,
        rtol=1e-12,
    )
    points["point_area"] = point_area(points[TARGET_COUNT])
    return points.sort_values("point_area")


# ---- Draw the data, numbers, and legends ----

def draw_figure(points):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
    color_maps = {
        "Old-up": LinearSegmentedColormap.from_list("old", ["#F3C2C6", "#B2182B"], N=1025),
        "Old-down": LinearSegmentedColormap.from_list("young", ["#BFD8EC", "#2166AC"], N=1025),
    }
    scale = Normalize(vmin=INFLUENCE_LIMITS[0], vmax=INFLUENCE_LIMITS[1], clip=True)
    point_colors = np.asarray([
        color_maps[direction](scale(score))
        for direction, score in zip(points.index.get_level_values("direction_short"), points[INFLUENCE])
    ])
    labeled = points.index.isin([label[:3] for label in LABELS])
    assert labeled.sum() == len(LABELS)

    figure_height = FIGURE_SIZE[1]
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    fig.subplots_adjust(left=0.17, right=0.95,
                        bottom=0.61 / figure_height, top=1 - 0.95 / figure_height)
    ax.set_box_aspect(1)
    for mask, zorder in ((~labeled, 3), (labeled, 6)):
        layer = points.loc[mask]
        ax.scatter(
            layer[TF_LOG_FC], layer[TARGET_LOG_FC], s=layer.point_area * POINT_AREA_SCALE,
            c=point_colors[mask], edgecolors="#333333", linewidths=0.32, zorder=zorder,
        )
    ax.axhline(0, color="0.45", linewidth=0.6, linestyle="--", zorder=1)
    ax.axvline(0, color="0.45", linewidth=0.6, linestyle="--", zorder=1)
    ax.set(
        xlim=X_LIMITS, ylim=Y_LIMITS, xticks=range(-3, 4),
        yticks=[-1, -0.5, 0, 0.5, 1],
        xlabel="TF RNA log2(Old/Young)",
        ylabel="Mean target genes log2(Old/Young)",
    )
    assert points[TF_LOG_FC].between(*ax.get_xlim()).all()
    assert points[TARGET_LOG_FC].between(*ax.get_ylim()).all()

    for number, (context, direction, factor, label, text_pos) in enumerate(LABELS, 1):
        point = points.loc[(context, direction, factor)]
        color = "#B2182B" if direction == "Old-up" else "#2166AC"
        marker_radius = np.sqrt(point["point_area"] * POINT_AREA_SCALE) / 2
        ax.annotate(
            str(number), xy=(point[TF_LOG_FC], point[TARGET_LOG_FC]), xytext=text_pos,
            ha="center", va="center", color=color, weight="bold",
            arrowprops={"arrowstyle": "-", "color": "black", "lw": 0.65,
                        "shrinkB": marker_radius + 0.6},
            zorder=5,
        )
        column = 0 if number <= 4 else 1
        row = (number - 1) % 4
        label_y = 1 - (0.18 + 0.18 * row) / figure_height
        fig.text(0.16 + 0.40 * column, label_y,
                 f"{number}. {factor} ({label})", size=7.0)

    ax.text(0.10, 0.96, "Influence score", transform=ax.transAxes, weight="bold", size=7)
    for index, (direction, label) in enumerate((("Old-up", "Old > Young"),
                                                 ("Old-down", "Young > Old"))):
        bar_axes = ax.inset_axes([0.10 + 0.17 * index, 0.818, 0.125, 0.030])
        bar = fig.colorbar(plt.cm.ScalarMappable(norm=scale, cmap=color_maps[direction]),
                           cax=bar_axes, orientation="horizontal", ticks=[0.9, 1])
        bar_axes.set_title(label, fontsize=6, pad=5)
        bar_axes.xaxis.set_ticks_position("top")
        bar.ax.tick_params(axis="x", pad=0, length=1.5, labelsize=5.5)

    legend_sizes = [100, 1000, 2000]
    handles = [
        ax.scatter([], [], s=point_area(count) * POINT_AREA_SCALE, color="lightgray",
                   edgecolors="black", linewidths=0.32, label=str(count))
        for count in legend_sizes
    ]
    ax.legend(handles=handles, loc="lower right", frameon=False, ncol=3,
              columnspacing=0.55, handletextpad=0.18, fontsize=6.5)

    fig.canvas.draw()
    box = ax.get_window_extent()
    assert abs(box.width - box.height) < 0.01, "The scatter panel must be square"
    print(f"Scatter panel: {box.width / fig.dpi:.3f} × {box.height / fig.dpi:.3f} inches")

    return fig


# ---- Save the figure and checked plotting data ----

if __name__ == "__main__":
    points = read_points()
    figure = draw_figure(points)
    figure.savefig(OUTPUT_STEM.with_suffix(".pdf"), facecolor="white")
    figure.savefig(OUTPUT_STEM.with_suffix(".png"), dpi=FIGURE_DPI, facecolor="white")
    plt.close(figure)
    points.reset_index().to_csv(PLOT_TABLE, sep="\t", index=False)
    pd.DataFrame([{
        "panel": "Fig4d",
        "points": len(points),
        "celltypes": points.index.get_level_values("context_id").nunique(),
        "old_up": DIRECTION_COUNTS["Old-up"],
        "old_down": DIRECTION_COUNTS["Old-down"],
        "numbered_labels": len(LABELS),
        "result": "Point keys and values match the frozen selection",
    }]).to_csv(VALIDATION, sep="\t", index=False)
    print("Figure 4d: 271 points across 29 cell types match the frozen selection.")
