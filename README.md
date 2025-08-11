# vdjHopper

<img align="right" src="https://github.com/ncborcherding/vdjHopper/blob/main/www/vdjhopper_hex.png" width="305" height="352">

The goal of vdjHopper is to provide a tool to identify and remove contaminating reads from single-cell VDJ sequencing data that can arise from barcode hopping during 10x Genomics library preparation.

This package is an R-based implementation of the pipeline originally developed by the Wilson Lab at UCSF, available here: [SingleCellVDJdecontamination](https://github.com/UCSF-Wilson-Lab/SingleCellVDJdecontamination).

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
  contamination_threshold = 0.8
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

## Bug Reports/New Features

#### If you run into any issues or bugs please submit a [GitHub issue](https://github.com/BorchLab/vdjHopper/issues) with details of the issue.
If possible please include a [reproducible example](https://reprex.tidyverse.org/). 

#### Any requests for new features or enhancements can also be submitted as [GitHub issues](https://github.com/BorchLab/vdjHopper/issues).

#### [Pull Requests](https://github.com/BorchLab/vdjHopper/pulls) are welcome for bug fixes, new features, or enhancements.
