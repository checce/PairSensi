# PairSensi 2.0.0

- Added the installed R package, `pairsensi_audit()`, and `pairsensi audit`.
- Added limma-voom and optional DESeq2 alongside the original edgeR QLF engine.
  The point audit shares reference filtering, counts and exposure across fits.
- Added matrix, SummarizedExperiment and SingleCellExperiment input, including
  explicit single-cell aggregation by physical unit.
- Added risk screening, directed candidate agreement across backends, and
  deterministic audit manifests with zero-fit readback.
- Retained the five-file CLI, archived point-run verification, and the external
  interval bundle protocol.
