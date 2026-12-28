# Cross-platform replay • 27 December 2026

Study tag `v0.1.0rc3` at `afd31e69d43cf79adbc7ce79a420493e3a29cf69`. Both R05 reports refer to `bf39d486a7112cdcfd48eddd981293cf5c49ab2e`. R06 adds this record and the [52-file comparison](a88/cross_platform.csv). Linux remains the byte-reproduction target.

| Check | Linux x86-64 | macOS 26.6 arm64 |
|---|---:|---:|
| Python | 3.12.16 | 3.12.15 |
| Compiler | g++ 14.2 | Apple clang 21, SDK 26.5 |
| Verified inputs | 12/12 | 12/12 |
| Byte-identical targets | 52/52 | 43/52 |
| Byte-identical CSV files | 37/37 | 29/37 |
| Strict verdict | PASS | HOLD |

Both used NumPy 2.3.5, SciPy 1.17.0 and pandas 2.2.3. These are checkpointed replays. Linux R05 rechecked products of earlier Linux runs. Mac R05 revalidated the first six stages, repeated TCGA fitting and completed the subsequent stages in diagnostic mode. The study workflow reuses some historical intermediate tables. The comparison uses the reported Mac digests and aggregate difference counts for each file against the corresponding Linux reference. It does not independently inspect individual Mac records.

## What differed

- Three files had 20 changed prediction-digest fields in total. They cover ACTG split predictions, Rotterdam scores and nine TCGA prediction archives.
- Six CSV files had 4,034 changed numeric entries. The largest absolute difference in those **table entries** was 6.64 × 10⁻¹⁶. No sign, integer count or other text changes were detected. The entries include repeated quantities in derived tables.
- This scale does not describe the prediction errors. All 126 checked score vectors agreed on index order and pairwise order at thresholds 0 and 10⁻⁸. The transformed TCGA expression matrix also differed in bytes, with matching rounded bins at 10⁻⁵. This matrix lock is separate from the 52 files.
- In R04, the THCA RNA whole-vector grid could certify only an absolute error below 2⁻¹⁰. The post hoc R05 check on eight blocks bounded the difference below 2⁻¹⁴ (approximately 0.0000611), conditional on digest integrity. This is an upper bound. The original whole-vector failure remains recorded. In each tumour, signed score-gap order differed for the permuted control only. Neither the full score test nor the all-gap check passed.

## What agreed

| Reported checks | Changed rows | Scope |
|---|---:|---|
| TCGA study comparisons | 0/288 | Certificate and nominal direction, both clocks |
| TCGA controls | 0/216 | 72 rows each for permutation, noise and self-comparison |
| Rotterdam comparisons | 0/24 | Checked bound directions and threshold fields, both clocks |
| A82 threshold table | 0/1,728 | Entire file byte-identical |

These are dependent computational rows. The counts include multiple horizons, clocks and unsupported comparisons. They are not counts of independent tests. Other numeric fields differed in 190 TCGA study rows and 136 control rows. All eight A79 output files matched, including the summary of 172,800 masked comparisons. The A87 check matched the 12 fixed-prediction intervals and margin table. Figures were rendered from reference summaries. PDF byte equality was not required.

## How to interpret HOLD

The diagnostic path binds verified local prediction digests in a private copy. Original reference outputs remain unchanged. This post hoc comparison of consequences cannot turn a strict failure into PASS. A complete macOS diagnostic with these discrepancies exits with code 2. Inspect the review archive and distinguish a complete audit from a blocked stage. Use the [replay guide](a88/README.md) for details.
