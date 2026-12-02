# 🧬 PairSensi

**PairSensi is an R tool that shows how a mix-up in sample labels can change which genes scientists choose to study next.**

Imagine taking blood samples from Alice and Bob before and after treatment. To see what changed for Alice, you compare her two samples. Now swap the names on the two *after* samples. Every measurement stays the same. Would the same genes still make your shortlist?

Give PairSensi the pairings you want to compare. It reruns the analysis of gene activity and shows which genes stay on the list, which drop out, and which take their place. You can explore a real output from synthetic data below, even without installing R.

[👀 See an example](#see-an-example) · [🧪 Run the demo](#run-the-demo) · [📦 Download v0.1.1](https://github.com/checce/PairSensi/releases/download/v0.1.1/PairSensi-v0.1.1.zip) · [🔬 Use your own data](#use-your-own-data)

```mermaid
flowchart LR
  subgraph ref["Original labels"]
    A["Alice · before"] --> AA["Alice · after"]
    B["Bob · before"] --> BB["Bob · after"]
  end
  subgraph alt["Swapped labels"]
    C["Alice · before"] --> DD["Bob · after"]
    D["Bob · before"] --> CC["Alice · after"]
  end
```

The arrows show which samples are compared. Only the pairings change.

<a id="see-an-example"></a>
## 👀 What changes at the edge of a shortlist?

Here is a synthetic experiment with eight people and two samples per person. The demo exchanges the donor labels of two treated samples (U09 and U10) and ranks genes again. A smaller rank means a gene appears nearer the top. The shortlist has 20 places.

| Gene | Original rank | Swapped rank | What happened? |
| --- | ---: | ---: | --- |
| Synthetic027 | 1 | 1 | Stays at the top |
| Synthetic016 | 20 | 21 | Leaves the shortlist |
| Synthetic025 | 21 | 19 | Enters the shortlist |

These names are invented. The ranks come from the demo below. Open **`demo-output/candidate-scenarios.tsv`** and filter `gene_id` to one of these names. Compare `rank_point` and `point_in` for the two mappings. A separate [worked example](example/report.md) uses the same counts and a different swap: all 20 members stay on the list, although 17 change rank.

<a id="run-the-demo"></a>
## 🧪 Run the demo

1. Download and extract the [release ZIP](https://github.com/checce/PairSensi/releases/tag/v0.1.1). Open a terminal in the folder containing `pairsensi.R`.
2. Install R and the analysis packages once. The verified environment uses R 4.4.1 and Bioconductor 3.20; see the [tested versions](DEPENDENCIES.tsv). In an **R console** with R 4.4:

```r
install.packages("BiocManager", repos = "https://cloud.r-project.org")
BiocManager::install(version = "3.20", ask = FALSE)
BiocManager::install(c("edgeR", "statmod", "digest"), ask = FALSE)
```

3. Choose your terminal below. No study data download is needed. Use fresh directory names if you repeat the demo. Save the manifest hash printed by `run`: `read` uses it to verify the output you are opening.

**Windows · PowerShell**

```powershell
$env:LC_ALL = ".UTF-8"
Rscript --vanilla example/make-shortlist-demo.R demo-input
.\pairsensi.cmd check
$run = .\pairsensi.cmd run demo-input demo-output
if ($LASTEXITCODE -ne 0) { throw "Fit failed" }
$run
$pin = [regex]::Match(($run -join " "), 'Manifest SHA-256: ([0-9a-f]{64})').Groups[1].Value
.\pairsensi.cmd read demo-output $pin
Rscript --vanilla example/verify.R demo-output $pin
```

**Linux · shell**

```sh
set -eu
Rscript --vanilla example/make-shortlist-demo.R demo-input
sh ./pairsensi check
run=$(sh ./pairsensi run demo-input demo-output)
printf '%s\n' "$run"
pin=$(printf '%s\n' "$run" | sed -n 's/.*Manifest SHA-256: \([0-9a-f]\{64\}\).*/\1/p')
sh ./pairsensi read demo-output "$pin"
Rscript --vanilla example/verify.R demo-output "$pin"
```

Look for **“Published 2 of 2 explicit mapping fits over 120 tested genes”** and the final **“Verified the synthetic fixture's fixed family and point-only candidate states.”** Open `fit-coverage.tsv` in the output directory first to check that both fits completed. The rank table above can be reconstructed from the same directory. `status = undetermined` refers to interval certification; the demo reports point estimates.

<a id="use-your-own-data"></a>
## 🔬 Use your own data

| Starting point | Next step |
| --- | --- |
| A gene-by-sample count matrix | Prepare a [five-file request](REFERENCE.md#request-files). Use one column per physical sample, complete donor pairs and two conditions. |
| A Seurat v5 object | Follow the [Seurat import example](examples/import/README.md) to sum raw RNA counts by physical sample. |
| A SingleCellExperiment object | Follow the [SingleCellExperiment import example](examples/import/README.md) to aggregate the raw counts assay. |

For single-cell studies, choose the cell type of interest first. Summing gene counts across its cells for each donor and condition produces the *pseudobulk* samples used by PairSensi. You supply the original pairing and the plausible alternatives using sample records. With each mapping, the point workflow fits paired edgeR quasi-likelihood models to the same counts, filtered gene family and normalization factors. It reports fold changes, P values, BH-adjusted values and a signed Top-20 shortlist. A gene is eligible at an absolute unshrunk log₂ fold change of at least 0.5; eligible genes are ranked by raw P value.

[Input and output reference](REFERENCE.md) · [Original fixture quickstart](QUICKSTART.md) · [R Markdown walkthrough](example.Rmd) · [Advanced: externally verified rank bounds](BOUNDS.md)

## 📖 Cite and reuse

Cite **Single-cell Audit Pilot, PairSensi v0.1.1** using GitHub’s “Cite this repository” or [CITATION.cff](CITATION.cff). The source and synthetic examples are distributed under the [MIT License](LICENSE). [Release notes and checksum](https://github.com/checce/PairSensi/releases/tag/v0.1.1) · [Source and dependency notices](NOTICE.md)
