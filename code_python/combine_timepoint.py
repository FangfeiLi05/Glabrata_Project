import os
import subprocess
import time
from pathlib import Path
import pandas as pd


def combine_timepoint(
    condition_label,
    condition_sample_info,
    input_dir_path,
    output_dir_path,
    read_frequency_threshold = 1e-100,
    timepoint_number_threshold = 2,
    include_sequences = None,
    bartender_cluster_size_threshold = 4,
    bartender_dir_path = "/Users/li/bartender-1.1",
):
    """
    Combine timepoints using bartender combiner, 
    filter lineages, and save to one csv file per replicate.

    A lineage is retained if its frequency is at least
    `read_frequency_threshold` in at least `timepoint_number_threshold` timepoints.
    """
    input_dir_path = Path(input_dir_path)
    output_dir_path = Path(output_dir_path)
    bartender_dir_path = Path(bartender_dir_path)

    bartender_combiner_com = bartender_dir_path / "bartender_combiner_com"
    if not bartender_combiner_com.is_file():
        raise FileNotFoundError(
            f"Bartender executable not found: {bartender_combiner_com}"
        )

    if read_frequency_threshold < 0:
        raise ValueError("read_frequency_threshold must be nonnegative")
    if timepoint_number_threshold < 1:
        raise ValueError("timepoint_number_threshold must be at least 1")

    output_dir_path.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["PATH"] = f"{bartender_dir_path}{os.pathsep}{env.get('PATH', '')}"

    start_time = time.perf_counter()
    print("Combining time points using Bartender ...")

    lineage_csv_paths = []
    counts = {}

    for replicate_number, info in condition_sample_info.items():
        original_timepoints = list(info)

        output_prefix_path = (
            output_dir_path
            / f"bartender_output_{condition_label}_{replicate_number}"
        )
        log_txt_path = (
            output_dir_path
            / f"bartender_log_{condition_label}_{replicate_number}.txt"
        )

        inputs = []
        for illumina_label, primer_pair, _sample_label in info.values():
            input_prefix_path = (
                input_dir_path
                / illumina_label
                / f"bartender_output_{primer_pair}"
            )
            inputs.extend(
                [
                    f"{input_prefix_path}_cluster.csv",
                    f"{input_prefix_path}_quality.csv",
                ]
            )

        with open(log_txt_path, "w") as log_file:
            subprocess.run(
                [
                    str(bartender_combiner_com),
                    "-f", ",".join(inputs),
                    "-o", str(output_prefix_path),
                    "-c", str(bartender_cluster_size_threshold),
                ],
                check=True,
                env=env,
                stdout=log_file,
                stderr=subprocess.STDOUT,
                text=True,
            )

        combine_csv_path = Path(f"{output_prefix_path}_cluster.csv")
        input_df = pd.read_csv(combine_csv_path)

        if "Center" not in input_df.columns:
            raise ValueError(f"'Center' column not found in {combine_csv_path}")
            
        time_columns = [
            column
            for column in input_df.columns
            if column.startswith("time_point_")
        ]

        if len(time_columns) != len(original_timepoints):
            raise ValueError(
                f"Found {len(time_columns)} timepoint columns but "
                f"{len(original_timepoints)} timepoints for replicate "
                f"{replicate_number}"
            )

        original_lineage_df = (
            input_df[["Center", *time_columns]]
            .rename(
                columns={
                    "Center": "barcode_sequence",
                    **dict(zip(time_columns, original_timepoints)),
               }
            )
            .copy()
        )
        original_lineage_df[original_timepoints] = (
            original_lineage_df[original_timepoints]
            .apply(pd.to_numeric, errors="coerce")
            .fillna(0)
        )

        replicate_counts = {
            "lineage_number": {"original": len(original_lineage_df)},
            "read_depth": {
                "original": original_lineage_df[original_timepoints].sum(axis=0)
            },
        }

        # merge same timepoints if existed
        timepoint_groups = {}
        for timepoint in original_timepoints:
            base_timepoint = timepoint.split("-", 1)[0]
            timepoint_groups.setdefault(base_timepoint, []).append(timepoint)
        
        timepoints = list(timepoint_groups)
        mergetp_lineage_df = original_lineage_df[["barcode_sequence"]].copy()

        for mergetp_timepoint, source_timepoints in timepoint_groups.items():
            mergetp_lineage_df[mergetp_timepoint] = (
                original_lineage_df[source_timepoints].sum(axis=1)
            )

        replicate_counts["lineage_number"]["timepoint_merge"] = len(mergetp_lineage_df)
        replicate_counts["read_depth"]["timepoint_merge"] = (
            mergetp_lineage_df[timepoints].sum(axis=0)
        )

        # Keep rows whose barcode_sequence contains at least one sequence in include_sequences
        checkseq_lineage_df = mergetp_lineage_df.copy()
        if include_sequences is not None:
            keep_mask = pd.Series(False, index=checkseq_lineage_df.index)

            for sequence in include_sequences:
                keep_mask |= checkseq_lineage_df["barcode_sequence"].str.contains(
                    sequence,
                    regex=False,
                    na=False
                )

            checkseq_lineage_df = checkseq_lineage_df.loc[keep_mask]

        replicate_counts["lineage_number"]["sequence_check"] = len(checkseq_lineage_df)
        replicate_counts["read_depth"]["sequence_check"] = (
            checkseq_lineage_df[timepoints].sum(axis=0)
        )

        # Calculate read frequencies and keep lineages meeting the threshold
        read_counts = checkseq_lineage_df[timepoints]
        read_depth = read_counts.sum(axis=0)
        read_frequencies = read_counts.div(
            read_depth.replace(0, pd.NA),
            axis="columns"
        ).fillna(0)

        #keep = (
        #    read_frequencies.ge(read_frequency_threshold).sum(axis=1)
        #    >= timepoint_number_threshold
        #)
        keep = (
            read_frequencies.iloc[:, 0].ge(read_frequency_threshold)
            | (
                read_frequencies.iloc[:, 1:]
                .ge(read_frequency_threshold)
                .sum(axis=1)
                >= timepoint_number_threshold
            )
        )
        frequencyc_lineage_df = checkseq_lineage_df.loc[keep].copy()

        replicate_counts["lineage_number"]["frequency_check"] = len(frequencyc_lineage_df)
        replicate_counts["read_depth"]["frequency_check"] = (
            frequencyc_lineage_df[timepoints].sum(axis=0)
        )

        lineage_csv_path = (
            output_dir_path
            / f"lineage_trajectory_{condition_label}_{replicate_number}.csv"
        )
        frequencyc_lineage_df.to_csv(lineage_csv_path, index=False)
        lineage_csv_paths.append(lineage_csv_path)
        
        replicate_counts["timepoints"] = {
            "original": original_timepoints,
            "final": timepoints,
        }
        counts[replicate_number] = replicate_counts


    # Report lineage counts and read-depth retention.
    for replicate_number, replicate_counts in counts.items():
        print(f"Replicate number: {replicate_number}")

        original_lineage_number = replicate_counts["lineage_number"]["original"]
        mergetp_lineage_number = replicate_counts["lineage_number"]["timepoint_merge"]
        sequencec_lineage_number = replicate_counts["lineage_number"]["sequence_check"]
        frequencyc_lineage_number = replicate_counts["lineage_number"]["frequency_check"]

        print(f"Lineage number (after/before):")
        print(f"- Original: {original_lineage_number}")

        percentage = mergetp_lineage_number / original_lineage_number * 100 if original_lineage_number else 0
        print(f"- After timepoint merge: {mergetp_lineage_number}/{original_lineage_number} ({percentage:.2f}%)")

        percentage = sequencec_lineage_number / original_lineage_number * 100 if original_lineage_number else 0
        print(f"- After sequence check: {sequencec_lineage_number}/{original_lineage_number} ({percentage:.2f}%)")

        percentage = frequencyc_lineage_number / original_lineage_number * 100 if original_lineage_number else 0
        print(f"- After frequency check: {frequencyc_lineage_number}/{original_lineage_number} ({percentage:.2f}%)")


        print(f"Read depth (after/before):")
        original_read_depths = replicate_counts["read_depth"]["original"]
        mergetp_read_depths = replicate_counts["read_depth"]["timepoint_merge"]
        sequencec_read_depths = replicate_counts["read_depth"]["sequence_check"]
        frequencyc_read_depths = replicate_counts["read_depth"]["frequency_check"]

        original_timepoints = replicate_counts["timepoints"]["original"]
        timepoints = replicate_counts["timepoints"]["final"]

        print("original:")
        for timepoint, read_depth in original_read_depths.items():
            print(f"{timepoint}: {read_depth}")
        if len(original_timepoints) != len(timepoints):
            print("timepoint merge exist")

        for timepoint, read_depth in mergetp_read_depths.items():
            print(f"{timepoint}:")
            print(f"- After timepoint merge: {read_depth}")
                        
            sequencec_read_depth = sequencec_read_depths[timepoint]
            frequencyc_read_depth = frequencyc_read_depths[timepoint]

            percentage = sequencec_read_depth / read_depth * 100 if read_depth else 0
            print(f"- After sequence check: {sequencec_read_depth}/{read_depth} ({percentage:.2f}%)")
            percentage = frequencyc_read_depth / read_depth * 100 if read_depth else 0
            print(f"- After frequency check: {frequencyc_read_depth}/{read_depth} ({percentage:.2f}%)")

    elapsed_seconds = time.perf_counter() - start_time
    print(f"Elapsed time: {elapsed_seconds:.2f} seconds")

    return [str(path) for path in lineage_csv_paths], counts
