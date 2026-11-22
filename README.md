# vdjHopper

<!-- badges: start -->
[![R-CMD-check](https://github.com/BorchLab/vdjHopper/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/BorchLab/vdjHopper/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/BorchLab/vdjHopper/graph/badge.svg)](https://app.codecov.io/gh/BorchLab/vdjHopper)
<!-- badges: end -->

<img align="right" src="https://github.com/BorchLab/vdjHopper/blob/main/www/vdjhopper_hex.png" width="305" height="352">

## Barcode-hopping decontamination for single-cell V(D)J data

When several single-cell V(D)J libraries share a sequencing run, some reads
pick up the wrong sample index (*barcode hopping*). The hopped reads keep
their cell barcode and UMI. In the wrong sample they form **phantom cells**
that carry another sample's clonotype, and those show up as false clonal
overlap between samples.

`vdjHopper` finds cell barcode + UMI combinations (*cellUMIs*) that appear in
more than one sample. It assigns each one to its dominant sample, or removes
it everywhere when the source is ambiguous, and carries the removals through
to contigs, cells and raw FASTQs. The cleaned output is in standard 10x
format and plugs straight into
[scRepertoire](https://github.com/BorchLab/scRepertoire).

## Installation

```r
# Bioconductor (once accepted)
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("vdjHopper")

# Development version
BiocManager::install("BorchLab/vdjHopper")
```

## Quick start

```r
library(vdjHopper)
library(scRepertoire)

# Directory with one Cell Ranger VDJ output per sample:
#   vdj/<sample>/outs/all_contig.bam
#   vdj/<sample>/outs/filtered_contig_annotations.csv
res <- runDecontamination("path/to/vdj", contamination_threshold = 0.8)

summarizeContamination(res)   # per-sample QC table
plotHoppingMatrix(res)        # source -> recipient heatmap
plotSwapFraction(res)         # helps choose the threshold

# Cleaned 10x contigs -> scRepertoire
combined <- combineTCR(res$contigs, samples = names(res$contigs))

# Per-cell flags keyed like scRepertoire/Seurat barcodes
hop <- getCellHopping(res)
# seurat_obj <- Seurat::AddMetaData(seurat_obj, hop)
```

Try it on the bundled synthetic three-sample dataset:

```r
ex <- loadExampleData()
res <- runDecontamination(ex$vdj_dir)
```

## Main functions

| Function | Purpose |
|---|---|
| `runDecontamination()` | Full workflow: BAMs → cleaned contigs (and optional FASTQs) |
| `extractCellUMIs()`, `identifyContaminants()`, `resolveContaminants()`, `getReadsToRemove()` | Individual steps |
| `cleanContigs()` | Apply removals to 10x contig tables (no Cell Ranger rerun) |
| `filterFastqs()` | Write cleaned FASTQs for re-running `cellranger vdj` |
| `summarizeContamination()`, `hoppingMatrix()`, `getCellHopping()` | QC tables and per-cell metadata |
| `plotHoppingMatrix()`, `plotSwapFraction()`, `plotContaminationSummary()` | QC plots |
| `pairChains()` | EM-based chain pairing and imputation of missing partner chains |
| `createIgBlastDb()`, `runIgBlast()`, `readIgBlast()`, `exportTo10x()` | Optional IgBLAST re-annotation |

See the vignette (`vignette("vdjHopper")`) for a complete walkthrough.

## Bug reports and contributions

Please report issues at <https://github.com/BorchLab/vdjHopper/issues>.
