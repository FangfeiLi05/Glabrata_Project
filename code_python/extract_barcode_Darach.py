import csv
import random
import re
import time
import pysam
from pathlib import Path
from Levenshtein import distance as levenshtein_distance

from .reference_to_query_position import reference_to_query_position


def find_reference_barcode_position(
    reference_sequence,
    r1_reference_barcode = "NNNNNAANNNNNTTNNNNNTTNNNNN",
    r2_reference_barcode = "NNNNNAANNNNNTTNNNNNTTNNNNN",
):
    """
    Return r1 and r2 barcode positions as 0-based inclusive tuples.
    """
    reference_sequence = reference_sequence.upper()
    r1_reference_barcode = r1_reference_barcode.upper()
    r2_reference_barcode = r2_reference_barcode.upper()

    r1_start = reference_sequence.find(r1_reference_barcode)
    if r1_start == -1:
        raise ValueError("r1 barcode pattern not found in reference")

    r1_end = r1_start + len(r1_reference_barcode) - 1
    
    r2_start = reference_sequence.find(r2_reference_barcode, r1_end + 1)
    if r2_start == -1:
        raise ValueError("r2 barcode pattern not found in reference")

    r2_end = r2_start + len(r2_reference_barcode) - 1

    return (r1_start, r1_end), (r2_start, r2_end)
    

def find_reference_multitag_position(reference_sequence):
    """
    Return the end of the leading N run and start of the trailing N run.
    Returned positions are 0-based and inclusive.
    """
    reference_sequence = reference_sequence.upper()

    if not reference_sequence or reference_sequence[0] != "N":
        raise ValueError("Reference sequence must start with Ns")
    if reference_sequence[-1] != "N":
        raise ValueError("Reference sequence must end with Ns")

    r1_end = 0
    while r1_end + 1 < len(reference_sequence) and reference_sequence[r1_end + 1] == "N":
        r1_end += 1

    r2_start = len(reference_sequence) - 1
    while r2_start > 0 and reference_sequence[r2_start - 1] == "N":
        r2_start -= 1

    if r1_end >= r2_start:
        raise ValueError("Reference must contain sequence between the leading and trailing N runs")

    return r1_end, r2_start

def make_barcode_pattern(reference_barcode):
        if (
            len(reference_barcode) != 26
            or reference_barcode[5:7] not in ["AA", "TT"]
            or reference_barcode[12:14] not in ["AA", "TT"]
            or reference_barcode[19:21] not in ["AA", "TT"]
        ):
            raise ValueError(
                "Barcode pattern must match NNNNN**NNNNN**NNNNN**NNNNN"
            )

        return re.compile(
            r"[ACGT]{4,5}"
            + re.escape(reference_barcode[5:7])
            + r"[ACGT]{4,5}"
            + re.escape(reference_barcode[12:14])
            + r"[ACGT]{4,5}"
            + re.escape(reference_barcode[19:21])
            + r"[ACGT]{4,5}"
        )

def get_distance(sequence, candidate_options, distance_cache):
    if sequence not in distance_cache:
        distance_cache[sequence] = {
            name: levenshtein_distance(sequence, candidate_sequence)
            for name, candidate_sequence in candidate_options.items()
        }
    return distance_cache[sequence]
    
def get_mean_quality_score(quality_string):
    if not quality_string:
        return None
    return sum(ord(char) - 33 for char in quality_string) / len(quality_string)

def get_min_quality_score(quality_string):
    if not quality_string:
        return None
    return min(ord(char) - 33 for char in quality_string)


def extract_barcode_Darach(
    paired_bam_path,
    reference_fasta_path,
    forward_primer_options,
    reverse_primer_options,
    output_dir_path,
    mapq_threshold = 20, # minimum mapping quality (aligner-specific)
    barcode_qual_threshold = 30, # minimum mean barcode base quality (Q20)
    multitag_qual_threshold = 20, # minimum quality of any multitag base (Q20)
    dist_threshold = 1, # maximum Levenshtein distance allowed for each primer
    r1_reference_barcode = "NNNNNAANNNNNTTNNNNNTTNNNNN",
    r2_reference_barcode = "NNNNNAANNNNNTTNNNNNTTNNNNN",
    thread_number = 8,
    random_seed = 50,
):
    """
    Extract barcodes and assign each multitag to its closest primer option.
    
    The two primary SAM records for each pair must be adjacent.
    Output line_number values are the original 1-based SAM line numbers.
    """
    paired_bam_path = Path(paired_bam_path)
    reference_fasta_path = Path(reference_fasta_path)
    output_dir_path = Path(output_dir_path)

    for path in (paired_bam_path, reference_fasta_path):
        if not path.is_file():
            raise FileNotFoundError(f"Input file not found: {path}")

    if not forward_primer_options or not reverse_primer_options:
        raise ValueError("Both forward and reverse primer options must be nonempty")

    forward_primer_options = {
        name: sequence.upper()
        for name, sequence in forward_primer_options.items()
    }
    reverse_primer_options = {
        name: sequence.upper()
        for name, sequence in reverse_primer_options.items()
    }

    r1_reference_barcode = r1_reference_barcode.upper()
    r2_reference_barcode = r2_reference_barcode.upper()

    with open(reference_fasta_path, "r") as reference_file:
        next(reference_file)  # skip the FASTA header
        reference_sequence = "".join(
            line.strip() for line in reference_file
        ).upper()

    r1_reference_barcode_pos, r2_reference_barcode_pos = (
        find_reference_barcode_position(
            reference_sequence,
            r1_reference_barcode,
            r2_reference_barcode,
        )
    )
    r1_reference_multitag_end, r2_reference_multitag_start = (
        find_reference_multitag_position(reference_sequence)
    )

    r1_barcode_pattern = make_barcode_pattern(r1_reference_barcode)
    r2_barcode_pattern = make_barcode_pattern(r2_reference_barcode)

    r1_csv_path = output_dir_path / "extracted_r1.csv"
    r2_csv_path = output_dir_path / "extracted_r2.csv"

    filter_info = {
        "Filter 1": "read pair is mapped",
        "Filter 2": "sequence and quality fields are valid",
        "Filter 3": "MAPQ scores are available and meet the threshold",
        "Filter 4": "query positions are valid",
        "Filter 5": "barcode quality scores are available and meet the threshold",
        "Filter 6": "multitag quality scores are available and meet the threshold",
        "Filter 7": "both barcodes patterns match",
        "Filter 8": "multitag distances meet the threshold",
    }

    passed_counts = {
        "Filter 1": 0,
        "Filter 2": 0,
        "Filter 3": 0,
        "Filter 4": 0,
        "Filter 5": 0,
        "Filter 6": 0,
        "Filter 7": 0,
        "Filter 8": 0,
    }
    
    r1_distance_cache = {}
    r2_distance_cache = {}

    rng = random.Random(random_seed)

    header = [
        "line_number",
        "barcode_sequence",
        "multitag_sequence",
        "levenshtein_distance",
        "primer_match",
    ]

    output_dir_path.mkdir(parents=True, exist_ok=True)
    start_time = time.perf_counter()

    print("Extracting barcode from bam ...")
    with (
        pysam.AlignmentFile(paired_bam_path, "rb", threads=thread_number) as paired_file,
        open(r1_csv_path, "w", newline="") as r1_file,
        open(r2_csv_path, "w", newline="") as r2_file,
    ):
        r1_writer = csv.writer(r1_file)
        r2_writer = csv.writer(r2_file)
        r1_writer.writerow(header)
        r2_writer.writerow(header)

        records = iter(paired_file.fetch(until_eof=True))
        pair_number = 0

        while True:
            record_a = next(records, None)
            if record_a is None:
                break

            record_b = next(records, None)
            if record_b is None:
                raise ValueError("BAM file ends with an unpaired alignment record")

            if record_a.query_name != record_b.query_name:
                raise ValueError(
                    f"Adjacent BAM records have different read names: "
                    f"{record_a.query_name!r} and {record_b.query_name!r}"
                )
            
            if record_a.is_read1 and record_b.is_read2:
                r1_record, r2_record = record_a, record_b
            elif record_a.is_read2 and record_b.is_read1:
                r1_record, r2_record = record_b, record_a
            else:
                raise ValueError("Adjacent BAM records are not a valid r1/r2 pair")

            pair_number += 1

            # Filter 1: mapped read pair
            if r1_record.is_unmapped or r2_record.is_unmapped:
                continue
            passed_counts["Filter 1"] += 1

            r1_seq = r1_record.query_sequence
            r2_seq = r2_record.query_sequence
            r1_qual_str = r1_record.qual
            r2_qual_str = r2_record.qual

            # Filter 2: valid sequence and quality fields
            if (
                r1_seq is None
                or r2_seq is None
                or r1_qual_str is None
                or r2_qual_str is None
                or len(r1_seq) != len(r1_qual_str)
                or len(r2_seq) != len(r2_qual_str)
            ):
                continue
            passed_counts["Filter 2"] += 1

            r1_seq = r1_seq.upper()
            r2_seq = r2_seq.upper()

            r1_align_start = r1_record.reference_start + 1
            r2_align_start = r2_record.reference_start + 1
            r1_mapq = r1_record.mapping_quality
            r2_mapq = r2_record.mapping_quality
            r1_cigar = r1_record.cigarstring
            r2_cigar = r2_record.cigarstring

            # Filter 3: MAPQ available and meets threshold
            if (
                r1_mapq == 255
                or r2_mapq == 255
                or min(r1_mapq, r2_mapq) < mapq_threshold
            ):
                continue
            passed_counts["Filter 3"] += 1

            r1_query_barcode_start = reference_to_query_position(
                r1_reference_barcode_pos[0] + 1,
                r1_cigar,
                r1_align_start,
            ) - 1
            r1_query_barcode_end = reference_to_query_position(
                r1_reference_barcode_pos[1] + 1,
                r1_cigar,
                r1_align_start,
            ) - 1
            r2_query_barcode_start = reference_to_query_position(
                r2_reference_barcode_pos[0] + 1,
                r2_cigar,
                r2_align_start,
            ) - 1
            r2_query_barcode_end = reference_to_query_position(
                r2_reference_barcode_pos[1] + 1,
                r2_cigar,
                r2_align_start,
            ) - 1

            r1_query_multitag_end = reference_to_query_position(
                r1_reference_multitag_end + 1,
                r1_cigar,
                r1_align_start,
            ) - 1
            r2_query_multitag_start = reference_to_query_position(
                r2_reference_multitag_start + 1,
                r2_cigar,
                r2_align_start,
            ) - 1

            r1_query_multitag_start = reference_to_query_position(
                8 + 1,
                r1_cigar,
                r1_align_start,
            ) - 1
            r2_query_multitag_end = reference_to_query_position(
                len(reference_sequence) - 9 + 1,
                r2_cigar,
                r2_align_start,
            ) - 1


            query_pos = (
                r1_query_barcode_start,
                r1_query_barcode_end,
                r2_query_barcode_start,
                r2_query_barcode_end,
                r1_query_multitag_end,
                r2_query_multitag_start,
                r1_query_multitag_start,
                r2_query_multitag_end,
            )

            # Filter 4: valid query positions
            if any(position < 0 for position in query_pos):
                continue
            passed_counts["Filter 4"] += 1

            barcode_quality_strings = [
                r1_qual_str[r1_query_barcode_start:r1_query_barcode_end + 1],
                r2_qual_str[r2_query_barcode_start:r2_query_barcode_end + 1],
            ]
            barcode_quality_scores = [
                get_mean_quality_score(quality_string)
                for quality_string in barcode_quality_strings
            ]
            
            # Filter 5: barcode quality scores available and meet threshold
            if any(
                score is None or score < barcode_qual_threshold
                for score in barcode_quality_scores
            ):
                continue
            passed_counts["Filter 5"] += 1

            multitag_quality_strings = [
                #r1_qual_str[:r1_query_multitag_end + 1],
                #r2_qual_str[r2_query_multitag_start:],
                r1_qual_str[r1_query_multitag_start:r1_query_multitag_end + 1],
                r2_qual_str[r2_query_multitag_start:r2_query_multitag_end + 1],
            ]
            multitag_quality_scores = [
                get_min_quality_score(quality_string)
                for quality_string in multitag_quality_strings
            ]
    
            # Filter 6: multitag quality scores available and meet threshold
            if any(
                score is None or score < multitag_qual_threshold
                for score in multitag_quality_scores
            ):
                continue
            passed_counts["Filter 6"] += 1


            r1_barcode_sequence = r1_seq[r1_query_barcode_start: r1_query_barcode_end+1]
            r2_barcode_sequence = r2_seq[r2_query_barcode_start: r2_query_barcode_end+1]
            
            # Filter 7: both barcode patterns match
            if (
                not r1_barcode_pattern.fullmatch(r1_barcode_sequence)
                or not r2_barcode_pattern.fullmatch(r2_barcode_sequence)
            ):
                continue
            passed_counts["Filter 7"] += 1

            #r1_multitag_sequence = r1_seq[:r1_query_multitag_end+1]
            #r2_multitag_sequence = r2_seq[r2_query_multitag_start:]
            r1_multitag_sequence = r1_seq[r1_query_multitag_start:r1_query_multitag_end+1]
            r2_multitag_sequence = r2_seq[r2_query_multitag_start:r2_query_multitag_end+1]

            r1_distances = get_distance(
                r1_multitag_sequence, forward_primer_options, r1_distance_cache
            )
            
            r2_distances = get_distance(
                r2_multitag_sequence, reverse_primer_options, r2_distance_cache
            )

            r1_min_distance = min(r1_distances.values())
            r2_min_distance = min(r2_distances.values())

            # Filter 8: multitag distance meets threshold
            if max(r1_min_distance, r2_min_distance) > dist_threshold:
                continue
            passed_counts["Filter 8"] += 1
                
            r1_primers = [
                name for name, distance in r1_distances.items()
                if distance == r1_min_distance
            ]
            r2_primers = [
                name for name, distance in r2_distances.items()
                if distance == r2_min_distance
            ]

            r1_primer = rng.choice(r1_primers)
            r2_primer = rng.choice(r2_primers)

            r1_writer.writerow(
                [
                    pair_number,
                    r1_barcode_sequence,
                    r1_multitag_sequence,
                    r1_min_distance,
                    r1_primer,
                ]
            )
            r2_writer.writerow(
                [
                    pair_number,
                    r2_barcode_sequence,
                    r2_multitag_sequence,
                    r2_min_distance,
                    r2_primer,
                ]
            )

    print(f"Read pairs: {pair_number}")
    for filter_name, count in passed_counts.items():
        description = filter_info.get(filter_name, "")
        percentage = count / pair_number * 100 if pair_number else 0
        print(
            f"- {filter_name} ({description}): {count} ({percentage:.2f}%)"
        )

    print(f"r1 results written to: {str(r1_csv_path)}")
    print(f"r2 results written to: {str(r2_csv_path)}")

    elapsed_seconds = time.perf_counter() - start_time
    print(f"Elapsed time: {elapsed_seconds:.2f} seconds")

    return str(r1_csv_path), str(r2_csv_path), passed_counts, pair_number
