# JointC84 · Paired survival concordance under incomplete follow-up

Research release candidate 0.1.0rc3. Given two fixed risk scores on the same people, how many unobserved events by a chosen day could change their ranking? A completion uses the same event dates for both scores. The answers describe the realised test set. They are neither population confidence statements nor probabilities of a ranking error.

**Study release a88-r05** · [MIT software license](LICENSE) · [Data rights and attribution](RIGHTS.md) · [Reproduction guide](a88/README.md)

The A88 replay on Linux reproduced the original RC3 reference set byte for byte, including all 37 CSV tables. See [REPLAY.md](REPLAY.md). This repository contains study code, checks, scripts for figures, aggregate results and pinned input manifests. Individual participant data are obtained separately. The RC3 study sources, inputs, scoring rules and reference outputs are unchanged. The original internal tag v0.1.0rc3 identifies the computational baseline. The a88-r01 tag adds the software license and audit tools. The a88-r02 tag added compiler checks. The a88-r03 launcher tests installed SDK versions and the corresponding linker, including libraries required by Python. The a88-r04 checks compare complete score vectors and selected decision fields across machines. The a88-r05 diagnostic distinguishes study comparisons from control comparisons when score precision is unresolved. Secondary checks cannot change the strict result. A87 Rotterdam intervals are a post hoc analysis on fixed predictions.

## Full replay with checkpoints

From a full clone with both tags, read the data terms above, then run

    python3 a88/start.py

Repeat the command to resume. The script downloads and verifies 12 inputs and uses private storage outside the checkout. Allow 5 GB. For synthetic tests only, use python3 a88/start.py --offline. The Python environment is installed on first launch. See [the guide](a88/README.md) for macOS prerequisites, diagnostics and an offline input cache.

## Quick start

Tested on Linux x86-64, Python 3.12.16, g++ 14.2, Bash, curl and GNU coreutils. Use a clean checkout with a C++17 compiler. Python 3.12 is recommended for all commands. macOS and Windows have not been verified. Nothing requires sudo.

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    python -m pip install .
    python tests/api.py
    python tests/test_score_range.py
    python tests/test_inputs.py
    bash run.sh check

For an offline build with dependencies and setuptools 84.2.1 already installed, use python -m pip install --no-deps --no-build-isolation . instead. The wheel includes the basic paired threshold solver only. Run the study scripts from the source folder. The wheel requires NumPy. Full replay also needs the packages pinned in requirements.txt. Do not use optimized Python.

## Four-record example

    from jointc84 import threshold
    r = threshold(days=[1,2,1,2], event=[1,1,0,0],
                  leader=[1,2,3,0], rival=[0,2,1,3], horizon=2)
    print(r.status, r.lower, r.upper, r.witness_delta)
    # exact 1 1 0.2

Days are nonnegative integers. Event 1 indicates an observed death, 0 the last contact. Larger scores mean higher risk. Within 1e-8 scores receive half credit. Simultaneous deaths are incomparable. The earlier event in a pair must fall on or before the horizon. Use same_day=False to require a hidden event strictly after contact. By default it may occur on the contact day. Each withdrawal permitting a death by the horizon is eligible. Zero hidden deaths places all withdrawals beyond the horizon. Specify the leader from the comparison of interest. The function does not select a leader or compute IPCW.

For margin in {0, 0.01, 0.02} the default crossing requires rival minus leader strictly above margin. With loss=True the leader's advantage must fall to margin or less. The minimum count uses an at-most budget. With exactly two hidden deaths the four-record example cannot reverse, even though one suffices.

- exact means the integer minimum is identified. impossible excludes any crossing. unsupported means permanent comparable-pair support was not established.
- bracket gives an inclusive range. open gives a lower bound without a constructed reversal. Never convert a failed search to an impossibility. The basic API can leave answers open where the study's subsequent refinements close them.
- witness_days is a hypothetical completion in input order. Keep it private. witness_delta is rival minus leader on that completion. For exact or bracket it witnesses the upper endpoint. No witness is returned for an excluded crossing.
- Limits for the API are 2–2,000 subjects, at most 500 eligible exits, horizon 0–3,999, recorded days up to 9,999,999. Use finite, reasonably scaled scores. The subset search has exponential worst-case cost. The additional fixed-subset calendar solver is a study-specific refinement.

Scores are used as binary64 numbers. Larger input magnitudes than 2^53 are rejected before conversion, including integer items in mixed Python sequences. Converting a number such as 2^53+1 to binary64 before the call can silently change the input and cannot be detected afterwards. Supply ordinary, sensibly scaled scores. An absolute 1e-8 tolerance remains in effect and can matter after rescaling.

## Reproduce the analyses

Each mode builds native code in a fresh private directory printed at launch. Keep the working directory outside this repository. The launcher compares computed tables with saved aggregates by bytes. It stops on a mismatch. The original software stack and numerical libraries can affect floating-point results. Run on a host authorised for these data. No participant files are included. Do not upload the temporary directory or local downloads. Remove temporary output after checking the run.

| Command | Scope |
|---|---|
| bash run.sh check | Offline aggregate consistency, synthetic enumeration, ties, capped searches, three-model and filtered-calendar checks |
| bash run.sh rotterdam | Download the public CSV, fit the three models on 1978–90 surgeries, score 723 patients from 1991–93, verify joint and separate decisions and KM references |
| bash run.sh actg | Download the pinned CRAN tarball, read the text dataset, repeat ten splits and verify four result tables |
| bash run.sh tcga | Includes Rotterdam for the combined margin table, followed by the TCGA branch |
| bash run.sh all | All of the above. Will stop without exact TCGA input files |

Set DATA_DIR to an absolute local directory containing rotterdam.csv, speff2trial_1.0.5.tar.gz and cdr.xlsx as needed instead of downloading those files. TCGA_DIR separately selects the expression inputs. Avoid output directories inside the source tree. P6_WORKERS controls most process pools, A71_WORKERS the initial TCGA evaluation.

## TCGA expression inputs

[TCGA_INPUTS.csv](TCGA_INPUTS.csv) lists all nine original study IDs, filenames, SHA-256 digests and pinned URLs. The authoritative lock is [a71/locked/inputs.sha256](a71/locked/inputs.sha256). Both the downloader and the default launcher use the [inodb Datahub mirror at commit 0cc9138746c08b304f8dac92c31983e0ef44af1d](https://github.com/inodb/datahub/tree/0cc9138746c08b304f8dac92c31983e0ef44af1d). Only data files are fetched. The original Datahub endpoint failed during the audit. The historical a71/src/fetch.sh is retained for provenance and is no longer invoked.

    export TCGA_DIR="$HOME/jointc-inputs/expression"
    python3 verify_inputs.py "$TCGA_DIR" --fetch && bash run.sh tcga

**If the mirror is unavailable**, recover unchanged original files from an authorised verified local copy or request the historical studies from the [cBioPortal catalogue](https://www.cbioportal.org/datasets). See [TCGA_RECOVERY.md](TCGA_RECOVERY.md) for a fully local replay, the additional inputs, and the expected hash of the source manifest. Omit --fetch for a local-only check. Verify all nine files and keep the originals outside the repository. Only nine MATCH entries allow a pinned replay. Never change a historical hash to accommodate a newer dataset.

## Evidence map

- a71 contains the organization-blocked TCGA split, feature preprocessing and training, forecast hash checks, IPCW, controls and paired comparisons. The original global expression screen and cohort construction use unlabelled measurements across the dataset. This is a fixed-cohort evaluation. Training-only mutation tests apply to the fitted models after cohort construction.
- a72 contains the single-score comparator, ACTG experiment and shared calendar kernels. The reference comparator follows Komiyama and Matsuda, arXiv:2612.19909v1. ACTG uses our split and implementation. There were 178 events before day 730 in the primary split, versus 175 in the paper. It is not a numerical reproduction of their Table 5.
- a73, a75 and a76 include numerical and verification dependencies. Historical model development experiments are outside this release.
- a79/results/totals.csv covers artificial masking. 158,400 of 172,800 rows had known strict order. Joint and separate FAST certified 30,811 and 13,135 respectively. The sensitivity threshold did not improve on absolute IPCW difference for screening errors in the main stress setting.
- a79/a81/results and a83/rot.json cover Rotterdam. FAST decides 9 vs 2. Strengthening the separate baseline gives 9 vs 3, including six signs unattainable by separate extrema. The strengthened comparator and km84.csv are post hoc. The endpoint is overall survival. For the 5-year receptor increment the reversal requires 45 of 114 exits. KM gives approximately 10 expected hidden deaths under independent censoring. Their timing and identity matter.
- a82/results/all.csv holds all 1,728 dependent threshold queries. a82/input/old.csv supplies historical bounds. a83/real.py rechecks smaller counts without those starting bounds. a83/reverse.py uses the retained BLCA domains from A82. Four three-model minima remain intervals. The 0.01 and 0.02 margins are exploratory.
- a83 contains independent pair-credit checks, subset tests, exposure to search caps and the nonmonotonicity example. a83/mode.py is a synthetic guard test. The API and launcher reject or disable optimized execution. Do not call historical internal modules as public APIs.
- Run python3 a82/src/figure.py /tmp/margins.png and python3 a79/src/plot.py /tmp/fast.png for the aggregate figures. The latter compares FAST only.

SHA256SUMS and local manifests refer to this release layout. They provide integrity checks and do not establish original protocol registration dates. The original internal archives were retained separately. No CI result is claimed until the workflow actually runs.
