import numpy as np
import pandas as pd
from scipy.stats import entropy
import matplotlib.pyplot as plt
from pathlib import Path


def plot_entropy(
    condition_label,
    replicate_number,
    input_dir_path,
    output_dir_path,
    time_range = (0, 120),
):
    """
    Plot shannon entropy and pielou evenness across timepoints.
    """
    plt.rcParams.update(
        {
            "font.family": "Helvetica Neue",
            "font.size": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.labelsize": 10,
            "figure.titlesize": 12,
            "figure.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.75,
        }
    )

    input_dir_path = Path(input_dir_path)
    output_dir_path = Path(output_dir_path)
    output_dir_path.mkdir(parents=True, exist_ok=True)

    input_csv_path = (
            input_dir_path
            / f"lineage_trajectory_{condition_label}_{replicate_number}.csv"
        )
    output_pdf_path = (
        output_dir_path
        / f"fig_entropy_{condition_label}_{replicate_number}.pdf"
    )

    df = pd.read_csv(input_csv_path)
    time_columns = list(df.columns[1:])
    timepoints = np.array(
        [int(column.removeprefix("t")) for column in time_columns]
    )

    read_counts = (
        df[time_columns]
        .apply(pd.to_numeric, errors="coerce")
        .fillna(0)
        .to_numpy(dtype=float)
    )
    read_depths = read_counts.sum(axis=0)

    read_frequencies = np.divide(
        read_counts,
        read_depths,
        out=np.zeros_like(read_counts),
        where=read_depths != 0,
    )
    
    shannon_entropy = entropy(read_frequencies, axis=0, base=2)
    shannon_entropy = np.nan_to_num(shannon_entropy, nan=0.0)

    positive_lineage_num = (read_frequencies > 0).sum(axis=0)
    pielou_evenness = np.divide(
        shannon_entropy,
        np.log2(positive_lineage_num),
        out=np.zeros_like(shannon_entropy),
        where=positive_lineage_num > 1,
    )

    fig = plt.figure(figsize=(6, 6), facecolor="white")
    ax_entropy = fig.add_axes(
        [0.15, 0.55, 0.75, 0.325]
    ) # [left, bottom, width, height]
    ax_evenness = fig.add_axes(
        [0.15, 0.125, 0.75, 0.325],
        sharex=ax_entropy,
    )

    for ax in (ax_entropy, ax_evenness):
        for timepoint in timepoints:
            ax.axvline(
                timepoint,
                color="#d9dee3",
                linewidth=0.75,
                linestyle="--",
                zorder=0,
            )

    ax_entropy.plot(
        timepoints,
        shannon_entropy,
        linestyle="-",
        linewidth=1,
        color="#567A9F",
        marker="o",
        markersize=5,
        markerfacecolor="#567A9F",
        markeredgewidth=0,
        alpha=0.75,
        zorder=1,
    )
    ax_entropy.set_ylabel("Shannon entropy (bits)", labelpad=8)
    ax_entropy.tick_params(labelbottom=False) # hides the x-axis tick label
    ax_entropy.set_yticks(range(0, 20 + 1, 4))
    ax_entropy.set_ylim(0 - 1, 20) # Keep the limits after setting ticks. <=np.log2(lineage_num)

    ax_evenness.plot(
        timepoints,
        pielou_evenness,
        linestyle="-",
        linewidth=1.5,
        color="#567A9F",
        marker="o",
        markersize=4,
        markerfacecolor="#567A9F",
        markeredgewidth=0,
        alpha=0.75,
        zorder=1,
    )
    ax_evenness.set_xticks(range(0, time_range[1] + 1, 8))
    ax_evenness.set_yticks(np.arange(0, 1 + 0.1, 0.2))
    ax_evenness.set_xlim(
        time_range[0] - 4,
        time_range[1] + 4
    )
    ax_evenness.set_ylim(0 - 0.05, 1 + 0.05)
    ax_evenness.set_xlabel("Time (generations)", labelpad=8)
    ax_evenness.set_ylabel("Pielou evenness", labelpad=8)

    fig.suptitle(
        f"{condition_label}, {replicate_number}",
        x=0.2,
        y=0.95,
        ha="left",
    )
    #fig.text(
    #    0.225,
    #    0.84,
    #    f"n = {len(df):,}",
    #    ha="left",
    #)

    for ax in (ax_entropy, ax_evenness):
        ax.set_axisbelow(True) # draws grid lines behind the plotted data.
        ax.grid(
            axis="y",
            which="major",
            color="#e3e7eb",
            linewidth=0.5,
        )
        ax.tick_params(
            direction="out",
            length=3,
            width=0.5,
            color="#68717a",
            labelcolor="#333333",
        )
        for spine in ax.spines.values():
            spine.set_color("#aeb5bb")
            spine.set_linewidth(0.5)

    fig.savefig(output_pdf_path, facecolor="white")
    plt.close(fig)

    return str(output_pdf_path), shannon_entropy, pielou_evenness
