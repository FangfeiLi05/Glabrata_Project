### Step 1: Project directory structure

The project is organized into the following directories and files:

```
project_root/
├── config_project/                # Experimental configuration files (stored in Google Drive)
├── config_python/                 # Experimental configurations required by Python analysis
│   ├── reference_sequence.fasta        # Bowtie2 reference sequence
│   ├── reference_sequence_Darach.fasta # Bowtie2 reference sequence for Darach's dataset
│   ├── config.yaml                     # Experimental configuration
│   └── config_Darach.yaml              # Experimental configuration for Darach's dataset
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
├── code_jupyter-notebook/         # Jupyter notebooks
│   ├── step0_preparation.ipynb
│   ├── step1_align_paired_reads.ipynb
│   ├── step2_extract_barcode_from_bam.ipynb
│   ├── step3_cluster_barcode_into_count.ipynb
│   ├── step3s_run_data_Darach.ipynb
│   ├── step4_combine_timepoint_to_lineage.ipynb
│   ├── step5_estimate_mutation.ipynb
│   └── step6_plot_figure.ipynb
├── data_raw/                      # Raw sequencing data (stored in Google Drive)
├── data_processed/                # Processed intermediate data (stored in Google Drive)
├── result_data/                   # Analysis output data (stored in Google Drive)
├── result_figures/                # Generated figures and plots (stored in Google Drive)
└── environment.yaml               # Conda environment specification
```

**Note**: Directories marked as (Google Drive) are stored in Google Drive rather than locally in the project root directory.


### Step 2: Install Miniconda

Download and install Miniconda from the [official website](https://www.anaconda.com/docs/getting-started/concepts/anaconda-or-miniconda).


### Step 3. Install JupyterLab and nb_conda_kernels (one-time setup)

Open a Terminal and run:

```bash
# Activate the base Conda environment
conda activate base

# Install JupyterLab and nb_conda_kernels
conda install -c conda-forge jupyterlab nb_conda_kernels
```

**Note**:

- This step only needs to be performed once in the base Conda environment.

- `jupyterlab`: Installs JupyterLab, which provides the interface for creating and running Jupyter notebooks.

- `nb_conda_kernels`: Allows JupyterLab to discover other Conda environments and make them available as notebook kernels. This lets you run notebooks using the Python environment associated with each project without manually activating that environment in the Terminal.


### Step 4. Create a Conda environment from the provided YAML file

In the Terminal, navigate to the project root directory and run:

```bash
# Navigate to your project root directory
cd <project_root>

# Create the Conda environment
conda env create -f environment.yaml
```

**Important**:

- Replace <project_root> with the actual path to your project root directory.

- The Conda environment will be named `project-glabrata`, as specified in `environment.yaml`.

**Note**: To verify that the environment was created successfully, run:

```bash
conda env list
```


### Step 5. Launch and run Jupyter Notebook

In the Terminal, navigate to the Jupyter notebook directory inside your project root directory and run

```bash
# Navigate to the Jupyter notebook directory
cd <project_root>/code_jupyter-notebook

# Launch Jupyter Notebook
jupyter notebook
```

**Important**:

- Once Jupyter Notebook opens in your browser, select `project-glabrata` as the notebook kernel.

- Before running the notebooks, replace `<root_dir_path>` in each notebook with the actual path to your project root directory.

- Before starting the analysis, ensure that all required directories and files stored in Google Drive are downloaded and placed in their corresponding locations within your local project root directory.


### Step 6. Jupyter notebook analysis workflow

Run the notebooks in the following order. Ensure that each step completes successfully before proceeding to the next.

- `step0_preparation.ipynb`: Check the file hash of each raw FASTQ file to verify data integrity.

- `step1_align_paired_reads.ipynb`: Align paired-end FASTQ reads using Bowtie2.

- `step2_extract_barcode_from_bam.ipynb`: Extract two barcodes and two multitags from paired-end reads, with each read corresponding to one barcode and one multitag.

- `step3_cluster_barcode_into_count.ipynb`: Cluster barcodes within each primer pair option using Bartender.

- `step3s_run_data_Darach.ipynb`: Run Steps 1–3 for Darach's dataset. Note that the reference sequence will be different.

- `step4_combine_timepoint_to_lineage.ipynb`: Combine timepoints using Bartender to generate lineage trajectories representing read counts over time, then filter out low-quality lineages.

- `step5_estimate_mutation.ipynb`: Identify mutations and estimate their corresponding coefficients (i.e., fitness effects and times of occurrence).

- `step6_plot_figure.ipynb`: Generate plots for each condition and replicate, including:

  - Read-frequency entropy.

  - Lineage trajectories representing read frequencies over time.
