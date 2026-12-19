import os
import shutil
import subprocess
import time
from pathlib import Path
import shutil


def align_paired_reads(
    r1_fastq_path,
    r2_fastq_path,
    reference_fasta_path,
    output_dir_path,
    bowtie2_thread_number = 8,
):
    """
    Build a Bowtie2 index and align paired-end FASTQ reads.
    
    The index and SAM output are written to output_dir. The output directory
    should be unique to this run if multiple alignments may run concurrently.
    
    Returns:
        Path to the output SAM file.


    Alignment options used:
        -p 8: Use 8 search threads (default: 1).
        --reorder: Keep SAM records in input-read order when using multiple threads.
        --np 0: Apply no penalty for ambiguous bases (N) in an alignment (default: 1).
        --n-ceil L,0,0.5: Allow up to 0.5 * read length ambiguous bases in a read 
            before filtering it out.
        -L 12: Use a multiseed alignment seed length of 12 (default: 22).

    Other Bowtie2 settings left at their defaults:
        -D: (default: 15)
        -R: (default: 2)
        -N: mismatches allowed in a seed (default: 0; valid values: 0 or 1).
        -i: S,1,1.15 (default seed interval function).
        --nofw: Disable alignment to the forward reference strand.
        --norc: Disable alignment to the reverse-complement reference strand.
        --no-hd: Suppress SAM header lines.
    """
    r1_fastq_path = Path(r1_fastq_path)
    r2_fastq_path = Path(r2_fastq_path)
    reference_fasta_path = Path(reference_fasta_path)
    output_dir_path = Path(output_dir_path)
    
    # Bowtie2: build reference index
    bowtie2_build = shutil.which("bowtie2-build")

    # Bowtie2: perform sequence alignment
    bowtie2 = shutil.which("bowtie2")

    # Samtools: convert SAM files to BAM files
    samtools = shutil.which("samtools")

    # Check executable availability
    executables = {
        "bowtie2-build": bowtie2_build,
        "bowtie2": bowtie2,
        "samtools": samtools,
    }

    for name, executable in executables.items():
        if executable is None:
            raise FileNotFoundError(
                f"{name} executable not found in PATH. "
                "Please install it or activate the appropriate Conda environment."
            )

    for path in (
        r1_fastq_path,
        r2_fastq_path,
        reference_fasta_path,
    ):
        if not path.is_file():
            raise FileNotFoundError(f"Input file not found: {path}")

    output_dir_path.mkdir(parents=True, exist_ok=True)
    index_prefix_path = output_dir_path / "ref_bowtie"
    paired_sam_path = output_dir_path / "aligned_pairs.sam"
    paired_bam_path = output_dir_path / "aligned_pairs.bam"

    output_dir_path.mkdir(parents=True, exist_ok=True)
    start_time = time.perf_counter()

    print("Building Bowtie2 index ...")
    subprocess.run(
        [
            bowtie2_build,
            "-q",
            "-f",
            str(reference_fasta_path),
            str(index_prefix_path),
        ],
        check=True,
    )

    print("Aligning paired FASTQ files ...")
    log_txt_path = output_dir_path / f"Bowtie2_log.txt"
    with open(log_txt_path, "w") as log_file:
        subprocess.run(
            [
                bowtie2,
                "-x", str(index_prefix_path),
                "-1", str(r1_fastq_path),
                "-2", str(r2_fastq_path),
                "-S", str(paired_sam_path),
                "-p", str(bowtie2_thread_number),
                "--reorder",
                "--np", "0",
                "--n-ceil", "L,0,0.5",
                "-L", "12",
            ],
        check=True,
        stdout=log_file,
        stderr=subprocess.STDOUT,
        text=True,
    )

    print("Converting paired sam file to bam file ...")
    subprocess.run(
        [
            samtools,
            "view",
            "-b",
            "-o", str(paired_bam_path),
            str(paired_sam_path),
        ],
        check=True,
    )

    paired_sam_path.unlink()

    elapsed_seconds = time.perf_counter() - start_time
    print(f"Alignment written to: {paired_bam_path}")
    print(f"Elapsed time: {elapsed_seconds:.2f} seconds")

    return str(paired_sam_path), str(paired_bam_path)
