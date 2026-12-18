import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, LogFormatterMathtext, MaxNLocator, FuncFormatter
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

from .index_of_zero import index_of_zero


def make_group_colors(values, cmap):
    vmin = values.min()
    vmax = values.max()
    if vmin == vmax:
        vmax = vmin + 1

    norm = Normalize(vmin=vmin, vmax=vmax)
    colors = cmap(norm(values))
    mappable = ScalarMappable(norm=norm, cmap=cmap)
    mappable.set_array([])

    return colors, mappable

def plot_lineage_trajectory_without_mutation(
    condition_label,
    replicate_number,
    input_dir_path,
    output_dir_path,
    time_range = (0, 120),
):
    """
    Plot lineage frequencies and read depth across timepoints.
    """
    plt.rcParams.update(
        {
            "font.family": "Helvetica Neue",
            "mathtext.rm": "Helvetica Neue",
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

    read_csv_path = (
        input_dir_path
        / "lineage_trajectories"
        / condition_label
        / f"lineage_trajectory_{condition_label}_{replicate_number}.csv"
    )

    output_pdf_path = (
        output_dir_path
        / f"fig_lineage_trajectory_without_s_{condition_label}_{replicate_number}.pdf"
    )

    df = pd.read_csv(read_csv_path)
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

    n_lineages = read_counts.shape[0]

    # make palette
    palette = np.empty((n_lineages, 4))

    extincted_mask = read_counts[:, -1] == 0
    existed_mask = ~extincted_mask

    # - extincted: rank by increasing mean read_counts, dark to light purple.
    if extincted_mask.any():
        extincted_values = np.log10(read_counts[extincted_mask].mean(axis=1))
        palette[extincted_mask], sm_extincted = make_group_colors(
            extincted_values, plt.cm.Purples_r
        )

    # existed: rank by increasing mean read_counts, light to dark orange.
    if existed_mask.any():
        existed_values = np.log10(read_counts[existed_mask].mean(axis=1))
        palette[existed_mask], sm_existed = make_group_colors(
            existed_values, plt.cm.Oranges
        )

    # randomrize lineages
    random_idx = np.random.default_rng(seed=50).permutation(
        len(read_counts)
    )
    random_read_counts = read_counts[random_idx]
    random_read_frequencies = read_frequencies[random_idx]
    random_palette = palette[random_idx]

    positive_freq = read_frequencies[read_frequencies > 0]
    min_freq = positive_freq.min() if positive_freq.size else 1e-8
    intermediate_value = min_freq / 5
    extincted_value = min_freq / 5**2

    fig = plt.figure(figsize=(7.5, 7.5), facecolor="white")
    ax_freq = fig.add_axes(
        [0.15, 0.375, 0.65, 0.5]
    ) # [left, bottom, width, height]
    ax_depth = fig.add_axes(
        [0.15, 0.125, 0.65, 0.15],
        sharex=ax_freq,
    )

    for ax in (ax_freq, ax_depth):
        for timepoint in timepoints:
            ax.axvline(
                timepoint,
                color="#d9dee3",
                linewidth=0.75,
                linestyle="--",
                zorder=0,
            )

    for i, (freq_row, read_row) in enumerate(
        zip(random_read_frequencies, random_read_counts)
    ):
        zero_idx = index_of_zero(read_row)
        plot_row = freq_row.copy()
        plot_row[zero_idx["intermediate"]] = intermediate_value
        plot_row[zero_idx["extincted"]] = extincted_value

        ax_freq.plot(
            timepoints,
            np.where(plot_row > 0, plot_row, np.nan),
            color=random_palette[i],
            linewidth=0.5,
            alpha=0.2,
            zorder=2,
        )

    if extincted_mask.any():
        extincted_cax = fig.add_axes([0.825, 0.375, 0.03, 0.24])
        extincted_cbar = fig.colorbar(sm_extincted, cax=extincted_cax)
        extincted_cbar.ax.yaxis.set_major_locator(
            MaxNLocator(integer=True, nbins=6)
        )
        extincted_cbar.ax.yaxis.set_major_formatter(
            FuncFormatter(lambda value, _: rf"$10^{{{int(value)}}}$")
        )
        extincted_cbar.ax.tick_params(axis="y", which="major", labelsize=8)
        plt.setp(
            extincted_cbar.ax.get_yticklabels(),
            fontfamily="Helvetica Neue"
        )

        extincted_cbar.outline.set_visible(False)
        extincted_cbar.set_label(
            "Mean read count",
            labelpad=4,
            fontsize=9,
            fontfamily="Helvetica Neue",
        )

    if existed_mask.any():
        existed_cax = fig.add_axes([0.825, 0.375+(0.5-0.24), 0.03, 0.24])
        existed_cbar = fig.colorbar(sm_existed, cax=existed_cax)
        existed_cbar.ax.yaxis.set_major_locator(
            MaxNLocator(integer=True, nbins=6)
        )
        existed_cbar.ax.yaxis.set_major_formatter(
            FuncFormatter(lambda value, _: rf"$10^{{{int(value)}}}$")
        )
        existed_cbar.ax.tick_params(axis="y", which="major", labelsize=8)
        plt.setp(
            existed_cbar.ax.get_yticklabels(),
            fontfamily="Helvetica Neue"
        )

        existed_cbar.outline.set_visible(False)
        existed_cbar.set_label(
            "Mean read count",
            labelpad=4,
            fontsize=9,
            fontfamily="Helvetica Neue",
        )


    ax_freq.axhspan(
        extincted_value,
        min_freq,
        facecolor="#cfe2f3",
        alpha=0.5,
        zorder=1,
    )

    ax_freq.set_yscale("log")
    ax_freq.tick_params(labelbottom=False) # hides the x-axis tick label

    power_ticks = 10.0 ** np.arange(
        int(np.ceil(np.log10(min_freq))),
        1, # exponents up to 0 (10^0 = 1)
    )
    ticks = np.unique(
        np.r_[power_ticks, intermediate_value, extincted_value]
    )

    formatter = LogFormatterMathtext(base=10)
    labels = []
    for tick in ticks:
        #if tick == min_freq:
        #    labels.append("Min freq") # "Minimun detected freqency"
        if tick == intermediate_value:
            labels.append("Zero read") # "Intermediate zero reads"
        elif tick == extincted_value:
            labels.append("Extinction") # "Zero reads thereafter (extinction)"
        else:
            labels.append(formatter(tick))

    ax_freq.set_yticks(ticks, labels=labels)
    ax_freq.set_ylim(extincted_value, 1)  # Keep the limits after setting ticks.
    ax_freq.set_ylabel("Read frequency", labelpad=8)

    bar_width = 6
    ax_depth.bar(
        timepoints,
        read_depths,
        width=bar_width,
        color="#567A9F",
        edgecolor="none",
        zorder=1,
    )
    ax_depth.set_xticks(range(0, time_range[1] + 1, 8))
    ax_depth.yaxis.set_major_locator(MultipleLocator(1e7))
    ax_depth.set_xlim(
        time_range[0] - bar_width/2,
        time_range[1] + bar_width/2
    )
    ax_depth.set_ylim(0, read_depths.max() * 1.25)
    ax_depth.set_xlabel("Time (generations)", labelpad=8)
    ax_depth.set_ylabel("Read depth", labelpad=8)

    fig.suptitle(
        f"{condition_label}, {replicate_number}",
        x=0.2,
        y=0.95,
        ha="left",
    )
    fig.text(
        0.6,
        0.9,
        f"Total lineages = {n_lineages:,}",
        ha="left",
    )

    for ax in (ax_freq, ax_depth):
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

    return str(output_pdf_path), read_depths
