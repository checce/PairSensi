# PairSensi synthetic sensitivity report

The comparison uses eight complete donor pairs and 122 generated genes. Reference filtering keeps 120 genes. Both supplied mappings completed and used a shared set of TMM exposures. One mapping exchanges the stimulus units U10 and U15.

Both mappings fill 20 directed slots and share all 20 directed members. Ranks change for 17 of those members. Their largest absolute point log2 fold-change difference is 0.03245. This fixture illustrates changes in rank within an unchanged candidate set.

These are single-environment points. Candidate certification remains undetermined. See [the interval specification](../BOUNDS.md) for verified bounds and [the README demo](../README.md#see-an-example) for a second swap that changes shortlist membership.

The fit and rank summaries were verified on Windows with R 4.4.1 and edgeR 4.4.2. The rerunnable walkthrough reads fit coverage, family size and candidate states from a sealed output.
