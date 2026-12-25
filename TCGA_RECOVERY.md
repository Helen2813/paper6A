# Recovering the exact A71 expression inputs

The study uses nine original cBioPortal PanCancer Atlas 2018 expression matrices. Keep downloaded files and temporary patient-level outputs in an authorised private directory outside any Git checkout. Read RIGHTS.md for attribution and restrictions. Do not publish raw matrices, derived patient data or test predictions.

## File identity

- Pinned source mirror [inodb/datahub](https://github.com/inodb/datahub/tree/0cc9138746c08b304f8dac92c31983e0ef44af1d), commit `0cc9138746c08b304f8dac92c31983e0ef44af1d`. Each file is named `public/CODE_tcga_pan_can_atlas_2018/data_mrna_seq_v2_rsem.txt` in the mirror. The verifier uses media.githubusercontent.com for file contents.
- [TCGA_INPUTS.csv](TCGA_INPUTS.csv) gives the original study name, local lowercase filename, source URL and expected SHA-256 for every matrix. [a71/locked/inputs.sha256](a71/locked/inputs.sha256) is the authoritative study lock. Its SHA-256 is `16aa210ec4fff7edefdfa982015ded7940b0a507817a96d40bf5a374a3380ea9`.
- The original cBioPortal default-branch URLs returned HTTP 404 during the earlier audit. The earlier replay validated the mirror against the original A71 hashes. See REPLAY.md. RC3 does not re-download patient inputs as part of its offline tests.

## When the mirror works

From the release directory with the build dependencies installed, Python 3.12 and a private destination, run

    umask 077
    export TCGA_DIR="$HOME/jointc-inputs/expression"
    python3 verify_inputs.py "$TCGA_DIR" --fetch

Existing files are checked in place. Only missing files are fetched, and each remote file is checked before it is stored. The command exits with status 2 unless all nine files return MATCH.

## If the mirror disappears

1. Prefer a previously stored authorised local copy of those exact nine files. Otherwise locate each named study in the [cBioPortal dataset catalogue](https://www.cbioportal.org/datasets). If necessary request the historical versions from the data provider. A current export may have changed and is never equivalent by name alone.
2. Recover the unmodified bytes of `data_mrna_seq_v2_rsem.txt` for each study, including line endings. Git LFS pointers, HTML pages, normalized replacements and newly constructed matrices will not match. Use the first column in TCGA_INPUTS.csv for the nine local filenames. Use regular files in a fresh private directory. Keep the originals if a mismatch needs investigation.
3. Run the local-only check, without the fetch flag. All nine files must return MATCH. If an original cannot be recovered, the pinned TCGA analysis remains unavailable. Do not replace the checksums. The existing aggregate tables and technical checks are still usable.

    export TCGA_DIR="$HOME/jointc-inputs/expression"
    python3 verify_inputs.py "$TCGA_DIR"

## A fully local replay

The expression verifier checks only the nine matrices. For the TCGA replay, also place the exact Rotterdam and TCGA-CDR inputs below in DATA_DIR. The Rotterdam stage supplies rows for the mixed margin table. The ACTG archive is only needed for actg or all. No download fallback occurs when TCGA_DIR and DATA_DIR are both set. Start with the required packages already installed. This is the original study launcher, separate from the input check.

    export TCGA_DIR="$HOME/jointc-inputs/expression"
    export DATA_DIR="$HOME/jointc-inputs/other"
    python3 verify_inputs.py "$TCGA_DIR" && bash run.sh tcga

| File under DATA_DIR | SHA-256 | Record |
|---|---|---|
| cdr.xlsx | ea594c0fbb6731477c7ac511fab449ca9c38b0d42d269591ed9f5c4090e75a5a | [Liu et al. supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC6066282.1/NIHMS978596-supplement-1.xlsx), a71/locked/cdr.sha |
| rotterdam.csv | 62703670d3be5d49c5476fb7131b020bdca9f1c25bb4522fd6abe8f9dab61f1b | [Rdatasets](https://vincentarelbundock.github.io/Rdatasets/csv/survival/rotterdam.csv), a79/a81/DATA.sha |
| speff2trial_1.0.5.tar.gz | ecb3579670c360786da55346f783091f6b71bf6a49a920ab1224d254cd55e4a1 | [CRAN package](https://cran.r-project.org/package=speff2trial), a72/actg/trial.py |

The CDR workbook is named blinded.xlsx only inside the temporary working tree. The external file is cdr.xlsx. The earlier Linux replay used the local-input path. Network sources can change independently of this repository.
