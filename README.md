# vdjHopper

<!-- badges: start -->
[![R-CMD-check](https://github.com/ncborcherding/vdjHopper/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ncborcherding/vdjHopper/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/ncborcherding/vdjHopper/graph/badge.svg)](https://app.codecov.io/gh/ncborcherding/vdjHopper)
<!-- badges: end -->

## Introduction

<img align="right" src="https://github.com/ncborcherding/vdjHopper/blob/main/www/vdjhopper_hex.png" width="305" height="352">

The goal of vdjHopper is to provide a comprehensive suite of tools for cleaning and processing single-cell V(D)J sequencing data. The core functionality is the identification and removal of contaminating reads that arise from barcode hopping during library preparation. The package also provides an integrated workflow to run IgBLAST for V(D)J gene assignment on the decontaminated sequences. Finally, vdjHopper includes a novel Expectation-Maximization algorithm to perform TCR/BCR chain pairing, allowing for the imputation of missing chains and the identification of high-quality, dual-chain receptor pairs from the cleaned data.

## Installation

You will be able to install the development version of vdjHopper from [GitHub](https://github.com) with:

```r
# devtools::install_github("BorchLab/vdjHopper")
```

## Quick Start Example

The main function of the package is `run_decontamination_pipeline()`, which executes the entire workflow. You need to provide paths to your Cell Ranger VDJ output directory, the corresponding raw FASTQ files, and a directory where the cleaned files will be saved.

```r
library(vdjHopper)

# --- Define paths ---
# Path to the top-level directory containing Cell Ranger VDJ outputs
# This directory should have one subdirectory per sample.
vdj_output_dir <- "/path/to/your/cellranger_vdj_outputs"

# Path to the top-level directory containing the raw FASTQ files
# This should also have one subdirectory per sample.
raw_fastq_dir <- "/path/to/your/raw_fastqs"

# Path to a directory where the cleaned FASTQ files will be written
output_dir <- "/path/to/your/decontaminated_output"

# --- Run the pipeline ---
# This will run all steps and write new, cleaned FASTQ files to the output_dir
run_decontamination_pipeline(
  vdj_dir = vdj_output_dir,
  fastq_dir = raw_fastq_dir,
  output_dir = output_dir,
  contamination_threshold = 0.8,
  # Optionally, run IgBLAST and chain pairing
  # run_igblast = TRUE,
  # igblast_args = list(igdata = "igblast_db", organism = "human", output_format = "airr"),
  # run_pairing = TRUE,
  # pairing_args = list(chain_type = "TCR")
)
```

The pipeline will print progress messages as it runs and, upon completion, the `output_dir` will contain a `cleaned_fastqs` subdirectory with the decontaminated FASTQ files, organized by sample. Samples with no detected contamination will have their original FASTQ files copied over.

## Running IgBLAST after Decontamination

`vdjHopper` can also run IgBLAST on the decontaminated FASTQ files to perform V(D)J gene assignment.

### Prerequisites

To use this functionality, you must have:
1.  **NCBI IgBLAST installed** and the `igblastn` executable in your system's PATH.
2.  **An IgBLAST database** downloaded and configured. You can use the helper functions in `vdjHopper` to do this:

```r
# Download and set up the IgBLAST database
downloadIgBlastDb(outdir = "igblast_db")

# Or, for more control, download from IMGT and build the database
downloadIMGT(outdir = "imgt_germlines", species = "human")
createIgBlastDb(imgt_dir = "imgt_germlines", outdir = "igblast_db")
```

### Integrated Workflow

To run IgBLAST as part of the decontamination pipeline, set `run_igblast = TRUE` and provide the necessary arguments for IgBLAST via the `igblast_args` parameter.

```r
# Define IgBLAST arguments
igblast_args <- list(
  igdata = "igblast_db", # Path to the top-level IgBLAST data directory
  organism = "human",
  loci = "ig",
  output_format = "airr" # Recommended for easy parsing
)

# Run the integrated pipeline
run_decontamination_pipeline(
  vdj_dir = vdj_output_dir,
  fastq_dir = raw_fastq_dir,
  output_dir = output_dir,
  run_igblast = TRUE,
  igblast_args = igblast_args
)
```

This will first run the decontamination and then execute `runIgBlast` on each of the cleaned FASTQ files. The resulting IgBLAST output files (in AIRR format in this example) will be saved in the same directory as the cleaned FASTQs.

## TCR/BCR Chain Pairing

After running decontamination and IgBLAST, `vdjHopper` can take the analysis one step further by identifying paired TCR or BCR chains. This is useful for reconstructing the full receptor for each cell. The package uses an Expectation-Maximization (EM) algorithm to determine the most likely chain pairings based on their co-occurrence in cells. A key feature of this method is its ability to **impute** a likely partner for chains that are observed alone in a cell, increasing the number of identifiable full receptors.

### Prerequisites

To use the chain pairing functionality, you must have already run IgBLAST on your data within the pipeline, as the pairing algorithm requires AIRR-formatted IgBLAST output. Therefore, you must:
1.  Set `run_igblast = TRUE`.
2.  Ensure that `igblast_args` contains `output_format = "airr"`.

### Integrated Workflow

To run chain pairing as part of the pipeline, set `run_pairing = TRUE` and provide any necessary arguments to the `pair_chains` function via the `pairing_args` parameter.

```r
# Define IgBLAST arguments (must be AIRR format)
igblast_args <- list(
  igdata = "igblast_db",
  organism = "human",
  loci = "ig",
  output_format = "airr"
)

# Define pairing arguments
pairing_args <- list(
  chain_type = "TCR", # or "BCR"
  max_iter = 100
)

# Run the full pipeline including chain pairing
run_decontamination_pipeline(
  vdj_dir = vdj_output_dir,
  fastq_dir = raw_fastq_dir,
  output_dir = output_dir,
  run_igblast = TRUE,
  igblast_args = igblast_args,
  run_pairing = TRUE,
  pairing_args = pairing_args
)
```

This will run the decontamination, then IgBLAST, and finally the chain pairing. The result is a table of paired chains, which will be saved as `paired_chains.tsv` in your `output_dir`. This file will contain the cell barcode, the identified alpha/heavy and beta/light chains, and a column indicating whether a pair was imputed.

## Bug Reports/New Features

#### If you run into any issues or bugs please submit a [GitHub issue](https://github.com/BorchLab/vdjHopper/issues) with details of the issue.
If possible please include a [reproducible example](https://reprex.tidyverse.org/). 

#### Any requests for new features or enhancements can also be submitted as [GitHub issues](https://github.com/BorchLab/vdjHopper/issues).

#### [Pull Requests](https://github.com/BorchLab/vdjHopper/pulls) are welcome for bug fixes, new features, or enhancements.
