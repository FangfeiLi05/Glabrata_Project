import csv
import os
import subprocess
import time
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path


def cluster_barcode(
    r1_csv_path,
    r2_csv_path,
    primer_pair_options,
    output_dir_path,
    cluster_option = "both",
    dist_threshold = 0,
    bartender_cluster_size_threshold = 1,
    bartender_cluster_merging_threshold = -1,
    bartender_thread_number = 8,
    bartender_dir_path = "/Users/li/bartender-1.1",
):
    """
    Assign barcodes to primer pairs and cluster them with Bartender.

    To install:
    conda activate project-glabrata
    git clone https://github.com/LaoZZZZZ/bartender-1.1.git
    cd bartender-1.1
    make all
    sudo make install
    """
    r1_csv_path = Path(r1_csv_path)
    r2_csv_path = Path(r2_csv_path)
    output_dir_path = Path(output_dir_path)
    bartender_dir_path = Path(bartender_dir_path)

    for path in (r1_csv_path, r2_csv_path):
        if not path.is_file():
            raise FileNotFoundError(f"Input file not found: {path}")

    bartender_single_com = bartender_dir_path / "bartender_single_com"
    if not bartender_single_com.is_file():
        raise FileNotFoundError(f"Bartender executable not found: {bartender_single_com}")

    if not primer_pair_options:
        raise ValueError("Primer pair options must be nonempty")

    if cluster_option not in {"both", "r1", "r2"}:
        raise ValueError("cluster_option must be 'both', 'r1', or 'r2'")

    pair_options = [pair for pair in primer_pair_options]

    output_dir_path.mkdir(parents=True, exist_ok=True)
    pair_csv_paths = {
        pair: output_dir_path / f"bartender_input_{pair}.csv"
        for pair in pair_options
    }

    raw_count = 0
    assigned_counts = {pair: 0 for pair in pair_options}
    start_time = time.perf_counter()

    print("Assigning barcodes to primer pairs ...")

    with ExitStack() as stack:
        r1_file = stack.enter_context(
            open(r1_csv_path, "r", newline="")
        )
        r2_file = stack.enter_context(
            open(r2_csv_path, "r", newline="")
        )

        r1_reader = csv.DictReader(r1_file)
        r2_reader = csv.DictReader(r2_file)
        
        pair_writers = {
            pair: csv.writer(
                stack.enter_context(open(pair_csv_path, "w", newline=""))
            )
            for pair, pair_csv_path in pair_csv_paths.items()
        }

        for row_number, (r1, r2) in enumerate(
            zip_longest(r1_reader, r2_reader), start=2
        ):
            if r1 is None or r2 is None:
                raise ValueError("The r1 and r2 csv files have different numbers of rows.")

            raw_count += 1

            r1_line_number = int(r1["line_number"])
            r2_line_number = int(r2["line_number"])
            if r1_line_number != r2_line_number:
                raise ValueError(
                    f" Mismatch line_number at row {row_number} of r1/r2 csv files"
                    f"{r1_line_number} != {r2_line_number}"
                )

            r1_distance = int(r1["levenshtein_distance"])
            r2_distance = int(r2["levenshtein_distance"])
            if max(r1_distance, r2_distance) > dist_threshold:
                continue

            r1_barcode_sequence = r1["barcode_sequence"]
            r2_barcode_sequence = r2["barcode_sequence"]
            if cluster_option == "both":
                barcode_sequence = (
                    r1_barcode_sequence + r2_barcode_sequence
                )
            elif cluster_option == "r1":
                barcode_sequence = r1_barcode_sequence
            else:
                barcode_sequence = r2_barcode_sequence

            r1_primer = r1["primer_match"]
            r2_primer = r2["primer_match"]
            pair = f"{r1_primer}-{r2_primer}"
            if pair not in pair_options:
                continue

            pair_writers[pair].writerow(
                [
                    barcode_sequence,
                    r1_line_number
                ]
            )

            assigned_counts[pair] += 1

    assigned_count = sum(assigned_counts.values())
    percentage = assigned_count / raw_count * 100 if raw_count else 0

    print(f"Barcodes to be assigned: {raw_count}")
    print(f"Barcodes successfully assigned: {assigned_count} ({percentage:.2f}%)")

    for pair, count in assigned_counts.items():
        percentage = count / assigned_count * 100 if assigned_count else 0
        print(f"- {pair}: {count} ({percentage:.2f}%)")

        if count == 0:
            pair_csv_paths[pair].unlink(missing_ok=True)

    print("Clustering barcode using Bartender ...")
    env = os.environ.copy()
    env["PATH"] = (f"{bartender_dir_path}{os.pathsep}{env.get('PATH', '')}")

    for pair, pair_csv_path in pair_csv_paths.items():
        if assigned_counts[pair] == 0:
            continue

        output_prefix_path = output_dir_path / f"bartender_output_{pair}"
        log_txt_path = output_dir_path / f"bartender_log_{pair}.txt"

        with open(log_txt_path, "w") as log_file:
            subprocess.run(
                [
                    str(bartender_single_com),
                    "-f", str(pair_csv_path),
                    "-o", str(output_prefix_path),
                    "-c", str(bartender_cluster_size_threshold),
                    "-z", str(bartender_cluster_merging_threshold),
                    "-t", str(bartender_thread_number),
                ],
                check=True,
                env=env,
                stdout=log_file,
                stderr=subprocess.STDOUT,
                text=True,
            )

    elapsed_seconds = time.perf_counter() - start_time
    print(f"Elapsed time: {elapsed_seconds:.2f} seconds")

    return (
        {
            pair: str(pair_csv_path)
            for pair, pair_csv_path in pair_csv_paths.items()
        },
        assigned_counts,
        raw_count,
    )
