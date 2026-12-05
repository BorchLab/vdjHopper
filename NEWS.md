# vdjHopper 0.99.0

* Initial Bioconductor submission.
* Barcode-hopping detection and resolution from Cell Ranger VDJ BAM files:
  `extractCellUMIs()`, `identifyContaminants()`, `resolveContaminants()`,
  `getReadsToRemove()` and `runDecontamination()`.
* `cleanContigs()` applies removals directly to 10x contig annotations for
  use with scRepertoire, without rerunning Cell Ranger.
* `filterFastqs()` streams raw FASTQs to remove contaminating reads.
* Quality control: `summarizeContamination()`, `hoppingMatrix()`,
  `getCellHopping()`, `plotHoppingMatrix()`, `plotSwapFraction()` and
  `plotContaminationSummary()`.
* `pairChains()`: deterministic EM chain pairing with posterior and support
  cutoffs, for 10x and AIRR input.
* IgBLAST helpers: `createIgBlastDb()` (via immReferent), `runIgBlast()`,
  `readIgBlast()` and `exportTo10x()`.
* Synthetic three-sample example dataset with known ground truth
  (`loadExampleData()`, `inst/scripts/make-example-data.R`).
