# Import raw counts from Seurat or SingleCellExperiment

This example creates both object types from the same synthetic cells, sums their raw counts by physical unit, and writes one PairSensi request per object. Every gene and count column recovers the total in the bundled synthetic request. The two supplied donor mappings use the same physical units and conditions.

## Run the example

Use an unpacked PairSensi release and its usual runtime dependencies. The import was verified on R 4.4.1 with Matrix 1.7-4, SeuratObject 5.2.0 and SingleCellExperiment 1.28.1. SeuratObject provides the constructors and count-layer access used here. Install the example dependencies separately from the CLI dependencies using `BiocManager::install(c("SeuratObject", "SingleCellExperiment", "SummarizedExperiment", "Matrix"))` in R.

From a working directory with room for new outputs, set the paths and run the following in PowerShell. For non-ASCII Windows paths, set `$env:LC_ALL = '.UTF-8'` before running the commands.

```powershell
$p = (Resolve-Path .).Path  # start in the extracted PairSensi folder
$example = Join-Path $p 'examples/import/import.R'
Rscript --vanilla $example $p 'imported'
if ($LASTEXITCODE -ne 0) { throw 'Import failed' }

foreach ($kind in @('seurat', 'sce')) {
  $point = "$kind-point"
  $run = Rscript --vanilla "$p/pairsensi.R" run "imported/$kind" $point
  if ($LASTEXITCODE -ne 0) { throw "PairSensi run failed for $kind" }
  $run
  $pin = [regex]::Match(($run -join "`n"), 'Manifest SHA-256: ([0-9a-f]{64})').Groups[1].Value
  Rscript --vanilla "$p/pairsensi.R" read $point $pin
  if ($LASTEXITCODE -ne 0) { throw "PairSensi read failed for $kind" }
  Rscript --vanilla "$p/example/verify.R" $point $pin
  if ($LASTEXITCODE -ne 0) { throw "Fixture verification failed for $kind" }
}
```

In a POSIX shell, invoke the same import, run, read and verify scripts using the manifest hash printed for each output. Each request contains `counts.rds`, `samples.tsv`, `mappings.tsv`, `provenance.tsv` and `request.tsv`. Keep the printed manifest hash for each run and read `fit-coverage.tsv` and `candidate-summary.tsv` in its output. The synthetic run has two complete fits, 120 tested genes per mapping and 20 directed candidates per mapping.

## Adapt the import to your objects

1. Subset the object to the target cell type and the cells covered by the analysis design. Use raw RNA counts. For Seurat v5, the `RNA` assay needs a single joined layer named `counts`. For a split assay, first align the intended raw layers and join them with `JoinLayers()`. For SingleCellExperiment, the raw assay is named `counts`. The example accepts a numeric matrix or an in-memory `dgCMatrix`.
2. Add a `unit_id` column to cell metadata. Metadata row names and count column names contain the same unique cell IDs. Multiple cells can share one unit. The importer aligns by cell ID and sums by the reviewed physical unit, then makes the aggregated matrix dense. Gene IDs and the two sample keys use the stable key format in the PairSensi request schema.
3. Prepare a design directory with the four TSV files listed above. `samples.tsv` binds each physical `unit_id` to a unique `count_column` and `ctrl` or `stim` condition. Supply every declared unit. `mappings.tsv` and `provenance.tsv` describe the independently supplied donor assignments and their sources. Use your own design and provenance for real data. The four TSVs are copied verbatim, and PairSensi validates the donor mappings when it runs.

```r
source("/path/to/import.R")
pairsensi_write_request(my_object, design_dir = "reviewed-design", output_dir = "new-request")
```

The example requires a fresh output directory with an existing parent. For real data, a minimal `request.tsv` uses `type = source`, `completeness = partial` and `reference_status = unconfirmed`. Name the intended reference in `reference_id`. To declare `complete` or `independently_confirmed`, supply the corresponding attestations and evidence files required by the PairSensi request specification.

[SeuratObject layer API](https://satijalab.github.io/seurat-object/reference/Layers.html) · [SingleCellExperiment assay and metadata guide](https://www.bioconductor.org/packages/release/bioc/vignettes/SingleCellExperiment/inst/doc/intro.html)
