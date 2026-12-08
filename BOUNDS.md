# Portable interval bundles

Use base-R RDS objects of the shapes below. All files must be present in `manifest.tsv` with `path,sha256` columns and SHA-256 per file. Paths are case-insensitively unique and relative to the bundle. `manifest.tsv` itself is pinned by the caller. Include only the declared inputs. SHA-256 binds submitted bytes to a caller-retained manifest. The upstream evidence reviewer remains responsible for interval construction and source validity.

- `contract.rds` is a named list with `axis` (`unit_id,count_column`), `count_columns` (ordered), `count_sha256`, `donors`, `genes`, `contrast`, `ranking`, `maps`, `provenance`, `type`, `completeness`, `reference_id` and `reference_status`. `contrast` must be `stim - ctrl`. `ranking` must be `p_effect:20; abs(unshrunk)>=0.5; raw_P_then_gene_id`. `maps` is a list named by mapping ID, each with `unit_id,count_column,donor,condition`. `provenance` contains `id,locator`. The count column and condition for a physical unit are fixed across the maps.

- `fits/<id>.rds` is a named list with `id,count_sha256,axis_sha256,mapping_sha256,contrast,ranking,point,bounds`. `point` has `gene_id,unshrunk,P`. `bounds` has `gene_id,beta_lo,beta_hi,p_lo,p_hi`. Both cover the full declared gene family, with one finite row per gene and point values inside their inclusive bounds. The map signature is defined in the README. The axis signature is analogous using `unit_id,count_column,position`, where `position` is the one-based position in `count_columns`.

- `bounds-verification.tsv` uses `id,fit_sha256,source,locator`, one row per fit. Each source must be an independently supplied verification record under `evidence/`, with its hash in the bundle manifest. The locator must make the interval verification auditable. The point output of `run` lacks verified interval objects.

- For a `source` set asserted to be `complete`, add `set-evidence.tsv` with `id,mapping_sha256,set_source,locator`, one row per mapping, using one shared evidence record. For an `independently_confirmed` reference, add `reference-evidence.tsv` with `id,mapping_sha256,identity_source,locator,independent`, one row for the reference and value `TRUE`. Both paths are bundle-relative under `evidence/`, and the completeness and reference records must have distinct content hashes. Use `partial` or `unconfirmed` when the corresponding support is unavailable.

PairSensi defines `robust` when the directed member is certainly in every map, and `sensitive` when a member is certainly in at least one map and certainly out in another. These calls require a complete set and an eligible reference. Remaining cases are `undetermined`. The separate confirmed-reference-displacement column additionally requires certainty in the reference. Artificial complete sets are scoped to the enumerated scenarios. External numerical bounds are distinct from point estimates and statistical confidence intervals.

## Reproduce a complete numerical bundle in the research checkout

Run the commands below from the repository root. Use fresh output directories. The builder uses the existing R fitting stack and Python 3 with mpmath 1.3.0 (Windows launcher `py -3.8`). Supply the SHA-256 printed by the point run.

```sh
Rscript --vanilla PairSensi/pairsensi.R run PairSensi/example/request points
Rscript --vanilla scripts/audit.R p1 build-bounds PairSensi/example/request points <printed-sha256> conditional
Rscript --vanilla PairSensi/pairsensi.R report-bounds conditional/bundle <printed-bundle-sha256> checked-report
```

The last command repeats the readback that the builder performs before publishing. To compare a verified run from another environment, append its directory and manifest pin to the build command. observed-environment-envelope.tsv contains the two observed β/P points' ranges for each identical mapped gene. environments.tsv identifies the contributing runs. Only the primary environment supplies the fixed numerical problem for this bound verification record.

The independent Python calculation receives integer counts, matched donor indices, exact double-precision offsets, NB dispersion, posterior QL scale and denominator degrees of freedom for every tested gene. For each proposed condition effect it profiles out each donor intercept by solving the positive NB score root. Interval score signs verify a bracket for the condition coefficient. Concavity bounds the remaining likelihood gain within that bracket. The QL transform uses the fixed scale and the F(1,df) tail. Monotone left and right integral sums bound the tail, with outward binary64 rounding. This deliberately conservative integration may leave ranks around 20 unresolved. Endpoints include the native program's observed point; they describe that point and the conditional NB target. Filtering, dispersion estimation, QL moderation, sample identity and all possible software environments have separate uncertainties.

The helper requires unit weights, a finite interior solution, agreement with the pinned primary refit, the supported QLF transform, and denominator df greater than one. A failed check prevents publication. Every mapping must cover the whole filtered family so that a competing gene just outside rank 20 can enter. The existing rank rule includes the 0.5 effect boundary, orders by raw P then gene key, and propagates uncertain crossings to the directed candidate report. Source bundles are emitted with partial coverage and an unconfirmed reference. A statistical confidence interval would instead quantify sampling uncertainty under a model.

Each evidence JSON stores the independent verifier source hashes, the full problem array and profile intervals. Extract the problem array as JSON and execute `python scripts/p1-profile-bounds.py problem.json` from the repository. Verify the fit SHA and bundle manifest before interpreting the report.

The profile checker currently supports per-gene, per-unit counts through the R integer maximum (2,147,483,647). Each JSON includes the original verifier output string, source hashes and the R, Python and mpmath runtime records. The bundle uses the point run's effective technical qualification before applying reference and set evidence requirements.
