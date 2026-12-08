# Reproducing the v0.1.1 example checks

1. Download the ZIP and its SHA256SUMS file from the same [release](https://github.com/checce/PairSensi/releases/tag/v0.1.1). Compare the ZIP digest with the published value using PowerShell's Get-FileHash or sha256sum on Linux.
2. Follow the [v0.1.1 README demo](https://github.com/checce/PairSensi/tree/v0.1.1#-run-the-demo). Check the two completed fits, 120 tested genes in each and 20 signed candidates per mapping. Match the three displayed ranks against candidate-scenarios.tsv.
3. Run the [original fixture](../QUICKSTART.md) in a fresh output directory and verify its printed manifest hash. The expected result is 20 shared signed genes with 17 rank changes.
4. Exercise the [two synthetic object imports](../examples/import/README.md) with the optional R packages installed. Both requests recover the original fixture's count matrix and give its candidate lists.

Platform validation for the release uses R 4.4.1 and edgeR 4.4.2 on Windows and Ubuntu 24.04 under WSL 2 for the core demos. The optional Seurat and SingleCellExperiment imports are checked on Windows. Compare biological outputs across platforms; runtime metadata and floating-point details can differ.
