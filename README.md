# PairSensi 2.0.0

Donor-pairing sensitivity analysis for single-cell differential expression.

## Install and run a fixed-count audit

From the parent of a tagged checkout, run `R CMD build PairSensi` and
`R CMD INSTALL PairSensi_2.0.0.tar.gz` after installing its dependencies.
Install DESeq2 from Bioconductor to select its Wald backend.

```r
library(PairSensi)
request <- system.file("extdata", "request", package = "PairSensi")
result <- pairsensi_audit(request_dir = request, backends = c("edgeR", "limma-voom"))
summary(result)
head(result$cross_backend_agreement)
vignette("PairSensi", package = "PairSensi")
```

Use `pairsensi audit <request-dir> <new-output-dir> --backends edgeR,limma-voom,DESeq2`
for the same audit from a terminal. Add `--mode all-single-swaps`,
`--mode within-group --group-col <column>`, or `--mode flagged-swaps` to
generate scenarios from the reference. The default for a request directory
uses its existing mappings. Retain the printed manifest pin independently
and verify the published results with `read`.

The original CLI request and output protocols are documented below.

Supply one dense integer pseudobulk count matrix, the fixed physical unit and condition axis, and the donor mappings you want to compare. PairSensi fits each complete pairing and reports which directed candidates change across the supplied mappings. It checks the recorded linkage and evidence files. The user or the cited upstream review determines sample identity and which alternatives belong in the analysis.

## Start here

Use the [Quickstart](QUICKSTART.md) with the five-file [synthetic request](example/request/) and its [worked report](example/report.md). The [re-runnable walkthrough](example.Rmd) includes a zero-fit replay option. The [validation script](example/verify.R) checks a sealed synthetic run.

`pairsensi.cmd` is the Windows launcher. `sh /path/to/PairSensi/pairsensi` is the POSIX launcher. Both accept arguments relative to your current directory or as absolute paths. `Rscript --vanilla /path/to/PairSensi/pairsensi.R` is an equivalent entry point. The output parent must exist and the output directory must be new and outside the input directory. Each publication uses a per-target lock and a staged rename. Preserve the printed manifest SHA-256 separately from the output. Inspect `fit-coverage.tsv` after each run for failed maps.

## Request files

TSVs use UTF-8, a header, the listed column order and tab delimiters. Stable keys are ASCII letters or digits followed by letters, digits, underscores, dots or hyphens. Use anonymous records you are authorized to store.

| File | Contents |
| --- | --- |
| `counts.rds` | Base-R dense numeric matrix with unique gene row names and physical count column names. Values are finite nonnegative integers, each column has a positive library. |
| `samples.tsv` | `unit_id,count_column,condition`. One fixed mapping between each physical unit and count column. Condition is `ctrl` or `stim`. |
| `mappings.tsv` | `id,unit_id,donor`. One row per unit per mapping with one unit per donor per arm and at least two complete pairs. Maps share the donor set. Donor renaming alone does not create a new pairing. |
| `provenance.tsv` | `id,locator`. One source locator or synthetic mapping description per map. |
| `request.tsv` | `type,completeness,reference_id,reference_status,notes`. One row. Type is `artificial` or `source`, completeness is `complete` or `partial`, and reference status is `designated` (artificial), `independently_confirmed` (source) or `unconfirmed`. |

Optional `technical.tsv` uses `unit_id,preparation,capture_pool,sequencing_run` with blank values for unknowns. Optional `constraints.tsv` uses `field,required_relation,locator` for those three recorded fields with `matched` or `unmatched`. Coverage and actual arm combinations are reported with respect to the reference. Conflicts or unknowns can lower source qualification while valid complete designs still yield point fits.

Optional `attestations.tsv` uses `role,id,mapping_sha256,source,sha256,locator`. Source paths are below `evidence/` in the request. `complete_set` uses one shared record for all attested mappings and `independent_reference` identifies the stated reference with a different source hash. The map signature hashes `unit_id,count_column,donor,condition` in that order, sorted by ASCII `unit_id`, with tab separators, LF separators and no final LF. Absent claims' evidence downgrades completeness to `partial` or identity to `unconfirmed`. Declared evidence with a mismatched file or mapping hash fails validation.

## Point results

The designated reference design freezes the `filterByExpr` family. All mappings use the same filtered physical counts and TMM exposures. Each map uses robust edgeR QLF with the donor fixed effect and `stim - ctrl`. Output includes unshrunk log2 fold changes, raw P values and BH q values over the entire tested family. Signed candidates have absolute unshrunk effect at least 0.5 and are ordered by raw P then by gene key. The result includes up to 20 directed candidates per mapping. Failed fits remain in the supplied-map denominator and carry no point estimates. Numerical bounds and certified states are undetermined in these runs.

`read` checks the independent manifest hash and every output leaf, then reconstructs derived tables from the sealed metadata, fit tables and frozen family. It requires `digest`, uses zero fits and needs no original count matrix. RDS inputs and receipts should come from a trusted source.

## Interval results

`report-bounds` accepts a separate, complete bundle of externally verified numerical intervals. Follow the [interval bundle specification](BOUNDS.md). Verified numerical bounds describe the candidate decisions within the supplied uncertainty and scenario definitions. The `robust`, `sensitive` and `undetermined` states do not estimate an error probability, a causal biological effect or real-world mispairing prevalence.

## Dependencies and provenance

See [DEPENDENCIES.tsv](DEPENDENCIES.tsv), the generated [source ledger](SOURCES.tsv), [migration notes](MIGRATION.md), [citation metadata](CITATION.cff) and [license notes](NOTICE.md). The [input reference](REFERENCE.md), [object import examples](examples/import/), and [v0.1.1 verification record](docs/verification.md) are also available in this repository.

## Generate candidate swaps

`generate-mappings <input-dir> <new-dir> --arm stim --mode all-single-swaps` builds a standard request from an existing reference mapping. A starter directory may instead contain standard samples.tsv and an optional counts.rds, with a separate `--metadata` TSV keyed by unit_id containing donor. Each donor must occur once in both arms. A complete declaration covers the enumerated artificial scenarios. The source sample identity remains a separate question.

Use `--within-group age` with that column in the metadata to limit either mode. `--max-swaps 48 --seed 20261125` orders candidate unit-pair keys by the SHA-256 of the seed directly followed by the comma-joined byte-sorted physical unit IDs. Sampling and flagged requests declare partial coverage. candidate-sources.tsv lists selected units and evidence; provenance.tsv supplies per-mapping locators. With counts absent, supply the count matrix matching samples.tsv before running the fits.

For `--mode flagged-swaps`, provide an unfiltered HGNC-symbol count matrix for the reciprocal sex-marker check, a reviewed `--flags` TSV (left, right, evidence; units in the selected arm), or both. An optional `--panel` TSV (gene, margin) applies an independently frozen soft panel and one gain threshold. Within each arm, each gene is centered and scaled with a 0.25 SD floor. An expression edge needs two reciprocal unique first matches and gains at both ends. Use a single comparable cell type and adequate coverage before applying a calibrated panel. The generator accepts zero selected candidates.

The research checkout provides a conditional NB interval builder and paired-run comparison in [BOUNDS.md](BOUNDS.md).

Keep candidate-units.tsv and generation-options.tsv with the original grouping, flags and panel inputs to replay a restricted set. generation-inputs.tsv records the hashes of explicitly supplied metadata, flags and panel. To check native and WSL runs from the research checkout, use `py -3.8 scripts/p1-tool-platforms.py <new-dir> <wsl-distro> <linux-Rscript> <linux-R-library>`. It runs both examples and verifies the mapping signatures, count axes and point tables.
