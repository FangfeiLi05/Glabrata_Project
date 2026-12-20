# Glabrata Project

## 1. Project Structure

The project is organized into the following directories and files:

```bash
project_root/
├── config_project/                # Experimental configuration files (Google Drive)
│
├── config_python/                 # configurations required for Python analysis
│   ├── reference_sequence.fasta
│   ├── reference_sequence_Darach.fasta
│   ├── config.yaml
│   └── config_Darach.yaml
│
├── code_python/                   # Python scripts
│   ├── fitmut/                    # Mutation estimation pipeline
│   │   ├── fitmut2_methods.py
│   │   └── fitmut2_run.py
│   ├── __init__.py
│   ├── align_paired_reads.py
│   ├── extract_barcode.py
│   ├── extract_barcode_Darach.py
│   ├── cluster_barcode.py
│   ├── combine_timepoint.py
│   ├── plot_entropy.py
│   ├── plot_lineage_trajectory_without_mutation.py
│   ├── plot_lineage_trajectory_with_mutation.py
│   ├── index_of_zero.py
│   └── file_hash.py
│
├── code_jupyter-notebook/         # Jupyter Notebooks
│   ├── step0_preparation.ipynb
│   ├── step1_align_paired_reads.ipynb
│   ├── step2_extract_barcode_from_bam.ipynb
│   ├── step3_cluster_barcode_into_count.ipynb
│   ├── step3s_run_data_Darach.ipynb
│   ├── step4_combine_timepoint_to_lineage.ipynb
│   ├── step5_estimate_mutation.ipynb
│   └── step6_plot_figure.ipynb
│
├── data_raw/                      # Raw sequencing data (Google Drive; required input)
├── data_processed/                # Intermediate processed data (Google Drive; generated during analysis)
├── result_data/                   # Analysis output data (Google Drive; generated during analysis)
├── result_figures/                # Generated figures and plots (Google Drive; generated during analysis)
│
└── environment.yaml               # Conda environment specification
```

**Note**:  All directories marked as `Google Drive` are stored in Google Drive rather than locally in the project root directory. Before running the analysis, download the `data_raw/` directory from Google Drive and place it in its corresponding location within the local project root directory. The `data_processed/`, `result_data/`, and `result_figures/` directories will be generated automatically during the analysis.

## 2. Installation and Environment Setup

The following steps are required only once when setting up the project on a new computer.

### Step 1: Install Miniconda

Download and install Miniconda from the [official website](https://www.anaconda.com/docs/getting-started/concepts/anaconda-or-miniconda).

### Step 2. Install JupyterLab and nb_conda_kernels

Open a Terminal and run:

```bash
# Activate the base Conda environment
conda activate base

# Install JupyterLab and nb_conda_kernels
conda install -c conda-forge jupyterlab nb_conda_kernels
```

**Note**:

- This installation is required only once in the base Conda environment.

- `jupyterlab` provides the interface for running Jupyter Notebooks.

- `nb_conda_kernels` allows JupyterLab to detect and use other Conda environments as notebook kernels.

This setup allows you to select the project-specific Python environment directly within JupyterLab without manually activating it in the Terminal.

### Step 3. Create the Project Conda Environment

In the Terminal, navigate to the project root directory and run:

```bash
# Navigate to your project root directory
cd <project_root>

# Create the Conda environment
conda env create -f environment.yaml
```

The environment will be named `project-glabrata`, as specified in `environment.yaml`.

**Verify the installation**:

```bash
conda env list
```

The project-glabrata environment should appear in the list.

**Important**: Replace <project_root> with the actual path to your project root directory.

**Useful Conda commands**:

```bash
# Update the existing project environment
conda env update -n project-glabrata -f environment.yaml

# Activate the project environment
conda activate project-glabrata

# Return to the base environment
conda activate base

# Remove the project environment
conda env remove -n project-glabrata
```

### Step 4: Install Bartender

Bartender is required for barcode clustering and combining barcode counts across timepoints.

Open a Terminal and navigate to your home directory before running the following commands:

```
# Activate the project environment
conda activate project-glabrata

# Download Bartender
git clone https://github.com/LaoZZZZZ/bartender-1.1.git

# Navigate to the Bartender directory
cd bartender-1.1

# Compile and install Bartender
make all
sudo make install
```

Refer to the [Bartender 1.1 GitHub repository](https://github.com/LaoZZZZZ/bartender-1.1) for installation details and usage instructions.

**Verify the installation**:

```bash
which bartender_single_com
which bartender_combiner_com
```

Both commands should return the paths to their respective executables.

## 3. Analysis Workflow

The analysis is performed using Jupyter Notebooks, which should generally be executed sequentially. Ensure that each step completes successfully before proceeding to the next.

### Step 1. Prepare the Project Directory

Clone the Git repository to your local machine:

```bash
git clone https://github.com/FangfeiLi05/Glabrata_Project.git
```

This creates a local directory named `Glabrata_Project`. Use this directory as your project root directory (`<project_root>`).

### Step 2. Launch Jupyter Notebook

Open a Terminal and navigate to the notebook directory:

```bash
# Navigate to the Jupyter Notebook directory
cd <project_root>/code_jupyter-notebook

# Launch Jupyter Notebook
jupyter notebook
```

Once Jupyter Notebook opens in your browser, select `project-glabrata` as the notebook kernel.

### Step 3. Run the Jupyter Notebooks

Before beginning the analysis, ensure that all instances of `<root_dir_path>` in the notebooks are replaced with the actual path to the local project root directory.

Run the notebooks in the following order.

- `step0_preparation.ipynb`: Calculate and verify the file hashes of raw FASTQ files to check data integrity.

- `step1_align_paired_reads.ipynb`: Align paired-end FASTQ reads to the reference sequence using Bowtie2.

- `step2_extract_barcode_from_bam.ipynb`: Extract two barcodes and two multitags from paired-end reads. Each read corresponds to one barcode and one multitag.

- `step3_cluster_barcode_into_count.ipynb`: Cluster barcodes within each primer-pair option using Bartender and generate barcode count data.

- `step3s_run_data_Darach.ipynb`: a dataset-specific workflow for processing Darach's data. It performs the alignment, barcode extraction, and barcode clustering steps (Steps 1–3) using Darach's reference sequence and experimental configuration.

- `step4_combine_timepoint_to_lineage.ipynb`: Combine barcode counts across timepoints to generate lineage trajectories, then filter out low-quality lineages.

- `step5_estimate_mutation.ipynb`: Identify mutations and estimate their corresponding coefficients (i.e., fitness effects and occurrence tsime).

- `step6_plot_figure.ipynb`: Generate figures for each experimental condition and replicate.
