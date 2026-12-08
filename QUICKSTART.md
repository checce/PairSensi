# Quickstart

Install R and the versions listed in [DEPENDENCIES.tsv](DEPENDENCIES.tsv), using Bioconductor for `edgeR`, `limma`, `DESeq2`, and the experiment container packages, and CRAN for the remaining contributed packages. The observed toolchain is R 4.4.1 with Bioconductor 3.20. If dependencies are already available, the commands below do not use the network.

From a directory of your choice, set the path to the unpacked release and run the synthetic example:

```powershell
$p = 'C:/local/PairSensi'
& "$p/pairsensi.cmd" check
& "$p/pairsensi.cmd" run "$p/example/request" '.\pairsensi-point'
$pin = (Get-FileHash -Algorithm SHA256 '.\pairsensi-point\manifest.tsv').Hash.ToLower()
& "$p/pairsensi.cmd" read '.\pairsensi-point' $pin
Rscript --vanilla "$p/example/verify.R" '.\pairsensi-point' $pin
```

Keep the SHA-256 printed by `run` independently of the output and use that value for subsequent verification. The hash command in the example captures the new manifest before it moves. On macOS or Linux invoke `sh "$p/pairsensi"` or `Rscript --vanilla "$p/pairsensi.R"` with the same subcommands and paste the printed hash.

For newly generated counts, use `Rscript --vanilla "$p/example/generate.R" fresh-request` and provide `fresh-request` to `run`. The bundled and generated examples use the same fixed seed and five-file schema. The [worked report](example/report.md) records the Windows result.

For an external verified interval bundle, run `pairsensi report-bounds <bundle-dir> <manifest-sha256> <new-output-dir>` and inspect `report.md`, `input-receipt.tsv` and the candidate tables. See the [interval format](BOUNDS.md).

### Generate the audit request

From the PairSensi repository root, use fresh output directories

```sh
Rscript --vanilla pairsensi.R generate-mappings example/request generated --arm stim --mode all-single-swaps
Rscript --vanilla pairsensi.R run generated generated-fits
```

The eight donors produce 28 stimulus swaps plus the designated reference. For group-filtered or flagged runs see [README.md](README.md). The conditional numerical interval builder in [BOUNDS.md](BOUNDS.md) uses the companion research checkout.
