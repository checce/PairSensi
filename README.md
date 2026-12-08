# 🧬 PairSensi

**If two samples were paired with the wrong donors, would the same genes still make your shortlist?**

In a paired single-cell study, researchers often compare two samples from the same person, such as one taken before treatment and one taken after. PairSensi is an R tool that lets you try a different pairing and see what happens. It keeps the expression counts fixed, repeats the comparison, and shows which genes stay on your list with the same direction of change.

[Try the example](#try-the-example) · [Use your own data](#use-your-own-data) · [Read the results](#read-the-results) · [Source for v2.0.0](https://github.com/checce/PairSensi/tree/v2.0.0)

| Imagine two donors, A and B | First pair | Second pair |
| --- | --- | --- |
| Reference pairing | A before ↔ A after | B before ↔ B after |
| Swap the two “after” samples | A before ↔ B after | B before ↔ A after |

The four samples and their treatment labels stay the same. Only the arrows change. PairSensi measures how much your conclusions depend on those arrows. You supply the reference pairing and choose which alternatives make sense for your study.

## Try the example

### Install

In **R 4.4 or later**, install the dependencies and the [v2.0.0 source](https://github.com/checce/PairSensi/tree/v2.0.0). You can skip the first two lines if those packages are already installed.

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("edgeR", "limma", "statmod", "digest"), update = FALSE)
remotes::install_github("checce/PairSensi@v2.0.0", dependencies = FALSE, upgrade = "never")
```

### Run your first audit

The package includes synthetic counts for eight donors under two conditions and two proposed pairings. Run this in R from any working directory.

```r
library(PairSensi)

request <- system.file("extdata", "request", package = "PairSensi", mustWork = TRUE)
audit <- pairsensi_audit(request_dir = request, backends = c("edgeR", "limma-voom"))
summary(audit)

subset(audit$mapping_results,
       gene_id %in% c("Synthetic004", "Synthetic002"),
       select = c(backend, id, gene_id, direction, rank))
```

**What changed?** Both methods completed both pairings and tested 120 genes. Nineteen genes stayed on all four shortlists with the same direction of change. Here are two examples from that run. Each arrow reads from the reference pairing to the exchanged pairing.

| Gene | edgeR rank | limma-voom rank | What you learn |
| --- | --- | --- | --- |
| `Synthetic004` | 12 → 11 | 15 → 11 | Both methods keep it on the list as higher after stimulation. Its exact rank moves. |
| `Synthetic002` | Off list → off list | Off list → 20 | It enters the limma-voom shortlist only after the swap. |

In this output, `direction = 1` means higher in `stim` than in `ctrl`. For these complete fits, `NA` in the rank column means the gene was outside that shortlist.

## Use your own data

Start with raw counts from **one comparable cell population** and a reference donor assignment. Each donor needs one physical sample in each condition (`ctrl` and `stim`), with at least two complete donor pairs. A physical sample is the material that was counted. Its ID stays fixed even when you try a different donor assignment.

### I have a count matrix

Use a genes-by-samples matrix of raw integer counts. For single-cell data, summing counts from cells in the same physical sample gives one **pseudobulk** column. Supply one metadata row per column. Here is an example of the layout.

| unit_id | count_column | condition | donor |
| --- | --- | --- | --- |
| U01 | A_before | ctrl | A |
| U02 | A_after | stim | A |
| U03 | B_before | ctrl | B |
| U04 | B_after | stim | B |

`count_column` must match a matrix column name exactly. With your matrix saved as `counts.rds` and your metadata as a tab-separated `samples.tsv`, run:

```r
counts <- readRDS("counts.rds")
samples <- read.delim("samples.tsv")
my_audit <- pairsensi_audit(counts, samples, mode = "all-single-swaps",
                           max_swaps = 2, seed = 217,
                           backends = c("edgeR", "limma-voom"))
my_audit$fit_coverage
```

This first pass compares the reference with up to two swaps in the stimulated arm. Remove `max_swaps` to enumerate every single swap in that arm.

### I have a single-cell object

| Starting point | How to run it |
| --- | --- |
| Pseudobulk `SummarizedExperiment` or `SingleCellExperiment` | Put raw counts in the `counts` assay and `unit_id`, `condition`, and `donor` in `colData`. Call `pairsensi_audit(se)`. Count-column names default to the assay column names. |
| Cell-level `SingleCellExperiment` | Subset to one cell population. With a physical sample ID in `colData(sce)$unit_id` and a `donor` and `condition` for every cell, call `pairsensi_audit(sce, aggregate_by = "unit_id")`. PairSensi sums raw counts within each sample. |
| Seurat v5 | Follow the [worked Seurat import](examples/import/README.md) to aggregate the raw count layer and write a request directory. Use that directory in place of `request` in the first audit. |

For a worked matrix and object workflow, see the [R tutorial](vignettes/PairSensi.Rmd).

### I have a request directory or prefer the terminal

A request directory contains counts, sample metadata, donor mappings, their provenance, and a description of the reference. The [bundled request](example/request/) shows the five files. From the root of the [unpacked v2.0.0 source](https://github.com/checce/PairSensi/archive/refs/tags/v2.0.0.zip), run:

```sh
Rscript --vanilla pairsensi.R audit example/request audit-output --backends edgeR,limma-voom
```

Use a fresh output directory outside the input directory. Save the manifest SHA-256 printed by the audit separately. To verify the saved output without fitting the models again, replace `PASTE_SAVED_SHA256` with that recorded value.

```sh
Rscript --vanilla pairsensi.R read audit-output PASTE_SAVED_SHA256
```

### Generate candidate swaps

| Which alternatives do you want to compare? | R argument |
| --- | --- |
| The pairings already recorded in a request directory | `mode = "supplied"` (the directory default) |
| Each possible single exchange in one condition | `mode = "all-single-swaps"` (the matrix and object default) |
| Exchanges only between samples in the same recorded group | `mode = "within-group"` with `group_col` naming the group |
| Exchanges flagged by expression patterns or reviewed evidence | `mode = "flagged-swaps"`. Inspect `audit$screen_summary` on the resulting audit. |

The exchange arm defaults to `stim`. Use `arm = "ctrl"` to exchange control samples instead. Flags prioritize pairings to inspect. Independent sample records establish donor identity. The [screening example](vignettes/PairSensi.Rmd) shows the marker requirements and how to inspect flagged exchanges.

To save generated mappings as a new request before fitting, use the [generate-mappings walkthrough](QUICKSTART.md#generate-the-audit-request). Its `--within-group COLUMN` option restricts swaps to a group in the supplied metadata. Use `--metadata FILE` for a TSV keyed by `unit_id`, `--flags FILE` for reviewed unit pairs, or `--panel FILE` for a fixed expression panel. Set `--max-swaps N --seed S` for a reproducible subset.

## Read the results

| Start here | What to look for |
| --- | --- |
| **1.** `audit$fit_coverage` | Check the status for every method and pairing. Inspect the reason for a partial or failed fit before interpreting a missing rank. |
| **2.** `audit$candidate_summary` | For each method, see how often a gene entered the list in the same direction and whether it was on the reference list. For individual ranks, inspect `audit$mapping_results`. |
| **3.** `audit$cross_backend_agreement` | `all_backends_retained = TRUE` means every selected method kept that gene in the same direction across every tested pairing. This requires complete fits, at least two methods and at least two pairings. |

Each shortlist contains up to 20 candidates with an absolute log2 fold change of at least 0.5, ordered by raw P value and then gene ID. The comparison uses the same tested genes and normalization exposures across pairings. **edgeR** is the default method. Select **limma-voom** alongside it as in the example, or install **DESeq2** with `BiocManager::install("DESeq2")` and include `"DESeq2"` in `backends` for a paired Wald analysis.

## Further reading

- [Input and output reference](REFERENCE.md) covers the five-file schema, evidence files and mapping signature. The [interval guide](BOUNDS.md) explains how to evaluate an externally verified bundle of numerical bounds.
- [CLI quickstart](QUICKSTART.md) and [worked report](example/report.md) cover the original edgeR point-run workflow.
- [Version history](NEWS.md), [migration notes](MIGRATION.md) and [dependency versions](DEPENDENCIES.tsv) document the software environment.
- [Cite PairSensi](CITATION.cff) · [License and notices](NOTICE.md) · [Report an issue](https://github.com/checce/PairSensi/issues)
