# A88 reproducibility checks

Use a full Git clone with the original v0.1.0rc3 tag. The tagged study is extracted locally from Git. The standard launcher at the repository root remains available for a separate Linux replay.

    python3 a88/start.py
    python3 a88/start.py --status

Start with Python 3.9 or later, Bash, curl, Git, a C++17 compiler and at least 5 GB free disk space. The replay builds a local Python 3.12 environment. If no suitable interpreter is found, it uses uv, installing a private copy if necessary. Initial installation needs network access. No R session or system administrator access is required. On macOS install the Apple Command Line Tools. Native macOS agreement must be established on the target machine.

The checkout entry point stores all work under ~/.jointc84/a88-r01. The standalone Mac distribution uses ~/P6_NEW_BENCHMARK_RUNS/P6_A88_MAC_R01/private instead. Only one process may write to a given audit directory. Use Ctrl+C to pause. Run the same command again to revalidate retained artifacts, then resume at the first incomplete or invalid phase. A79 can also resume individual chunks. Changed dependencies can invalidate downstream work.

## macOS build repair in a88-r02

The original a88-r01 launcher could fail before the wheel was built if the compiler could not locate the standard C++ headers. The updated private adapter asks xcrun for a matched compiler and macOS SDK. It passes the sysroot to both compilation and linking. If needed it tests the standard library headers under the SDK or compiler directory explicitly. It checks C++17, loads a test bundle and a dynamic library in Python, and records the selected strategy in the report. It never changes the system developer directory. A changed toolchain invalidates the private build cache. This repair does not change RC3, its frozen digests, or its numerical criteria.

## macOS linker selection in a88-r03

The R02 check could compile C++ but the linker on the test Mac rejected the arm64e.x1 targets declared by macOS SDK 27.0. R03 inventories installed Command Line Tools and Xcode SDKs, resolves aliases, and tests the newest SDK in the host OS major series first. It pins the same sysroot and linker directory during library and wheel builds. On a TAPI incompatibility it tries a different SDK or toolchain. The review includes SDK versions and error classes. If every combination fails the replay stops before data retrieval. No system SDK is installed, edited or removed.

## Options

- Default runs all 14 phases. This includes retrieval of ACTG 175, Rotterdam, TCGA-CDR and nine TCGA expression files. Read [RIGHTS.md](../RIGHTS.md) first. For previously downloaded originals use --inputs /absolute/path with the flat filenames in [inputs.tsv](inputs.tsv). Missing files are fetched from pinned locations. SHA-256 must match.
- --offline runs software and synthetic checks only. Initial Python package setup can still require network access. An OFFLINE result does not establish complete reproducibility.
- --workers 2 limits process pools on low-memory systems. The default is up to four workers.
- --strict-only disables the optional continuation after derived-file drift. It does not relax any criterion.
- The review ZIP contains REPORT.txt and STATUS.json only. Keep the entire working directory private. This includes the log, expression matrices, predictions and individual records. No upload is performed by the replay.

## Acceptance criteria

All 12 inputs must pass their locks. The original API tests, integer guard tests and replay checker tests must pass. Each of the 14 stages must pass its recorded checks. All 52 reference artifacts in [expected.py](expected.py) must be byte-identical. These include 37 CSV tables, 14 JSON files and the Rotterdam score digest. The original expression matrix digest and prediction locks are checked separately. The A88 checks also rebuild six figure PDFs and four tables and compare both the A87 post hoc Rotterdam interval table and the margin table by SHA-256. Graphic rendering is checked for successful generation and file counts. PDF bytes may depend on font and backend versions. The strict RC3 verdict is recorded separately from the additional graphics check.

The native macOS adapter uses Apple clang++, the system SHA-256 utility, and a spawn initializer for A79. Original job definitions, seeds and code are retained. The comparison report classifies numerical and formatting discrepancies. Any deviation from an exact match keeps the run on HOLD. Unknown outcomes, failed dependencies and missing results also prevent PASS.

## Cross-platform diagnostics in a88-r04

R03 on one Apple Silicon machine reproduced all 12 source digests and all seven offline results. It checked 23 of the 52 targets before stopping at the TCGA prediction gate. The 63 TCGA score vectors agreed on pairwise order and ties. At least one rounded bin differed. This alone does not give a lower bound on the error. A value near a bin edge can move to a different bin after a very small change.

R04 is a post hoc diagnostic. It preserves that original failure. The strict byte checks and original RC3 files remain in force. When a derived lock differs, local digests may be bound in a temporary private copy of the study tree for diagnostic use only. The default permits that continuation for a transformed matrix only with identical expression bins at 1e-5 and matching labels and gene order. For TCGA and Rotterdam predictions it requires matching index order, equal pairwise comparisons at 0 and 1e-8 and a per-vector absolute bound below 2^-14 (approximately 0.0000611). A changed median split blocks the downstream masking stage. The strict-only option disables this continuation.

The Linux baseline is reproducible from a private, complete and byte-matched job with the pinned environment and single-threaded numerical libraries. Run the following from the repository root.

    python3 -B a88/vectors.py reference /absolute/private/job-directory > /tmp/jointc84-ref.json
    cmp /tmp/jointc84-ref.json a88/linux_vectors.json

The reference contains lengths and SHA-256 fingerprints of whole arrays. There are no individual records or per-patient hashes. Each score vector is compared on shifted dyadic grids. With a matching full-vector digest for shift j and precision p, corresponding entries have the same floor of x times 2^p plus j/16, assuming SHA-256 equality identifies equal bytes. Therefore each absolute difference is strictly below 2^-p. This is an upper bound, not an estimate of maximum error. Zero denotes a byte match. A missing bound means no tested grid matched. The R03 rounding check is retained. The signed gap order check can detect some changes relevant to witness searches even with unchanged model rankings.

The 126 vectors comprise 63 TCGA, three Rotterdam and 60 ACTG vectors. ACTG includes the perturbed evaluations reconstructed from the same ten splits and compared with the local trial digests. The 36 TCGA high-score partitions used for masking are checked after evaluation. The post_R03 report separates three prediction-digest files and the Rotterdam training table from the other 48 targets. The secondary flag for expected difference types permits only changes to prediction digests or small changes in the three Rotterdam training columns without sign changes and at most 1e-10 in absolute value. This flag says nothing about the outcome of untested targets. See summary04.py for the exact subset of decision fields compared in TCGA (504 rows including controls and both clocks), Rotterdam (24 rows) and A82 (1,728 tasks). Other fields remain covered by the full file comparison. Some later study scripts consume pinned intermediate tables. The graphics use reference aggregate tables and independently replay the A87 intervals with local scores.

R04 keeps a separate private job. It can copy five compatible R03 checkpoints after verifying the environment, dependency keys, file lists and hashes. Input locks are checked again. ACTG and TCGA fitting run again on migration. A subsequent launch checks the current checkpoints before reuse. Repeated checks never modify the previous job. A mismatch leaves the overall result on HOLD, even if all 14 phases and the supplemental figures complete. No local data, logs or credentials are included in the review archive.

## Figures and independent verification

After installing the Python dependencies, run the following commands with new output paths outside the checkout.

    python3 a88/graphics.py /tmp/jointc84-figures
    python3 a88/graphics.py /tmp/jointc84-figures-ci --rotterdam /absolute/path/rotterdam.csv

The first uses aggregate tables. The second regenerates the Rotterdam scores and repeats 1,999 paired resamples with fixed predictions. See [extras/PLAN87.md](extras/PLAN87.md) for the scope of the post hoc analysis. This is a sampling diagnostic for IPCW. It does not provide confidence intervals for the completion bounds.

For the standard Linux launcher, pass the private directory printed by bash run.sh all to python3 a88/verify_manifest.py after the command has succeeded.

## a88-r05 post hoc outcome audit

On one Apple Silicon replay R04 stopped after checking 23 targets. Its whole-vector grid could only certify an absolute THCA RNA difference below 2^-10, insufficient to certify the requested 2^-14 bound. This does not show that the actual error exceeds 2^-14. Patient order and score ranks including ties agreed. The order of signed differences disagreed for the permuted control in all nine cohorts. The actual search uses subsets of records, so this finding alone does not establish any changed decision.

The strict RC3 requirements and R04 score test are preserved. R05 reuses the R04 job namespace because the calculation scripts and input files are unchanged. It revalidates checkpoint artifacts, preserves the previous status separately and reruns failed fits. A different local prediction digest still leaves the strict verification on HOLD. The optional R05 branch after a failed R04 TCGA diagnostic requires exact training metadata, aligned patient and organisation indices, both pairwise score orders including ties for all 63 vectors, a finite full-vector grid bound for each and unchanged signed gap orders for all study pairs. It permits control gap differences in this isolated replay. The local prediction manifest must retain the same digest during diagnostic rebinding. Use --strict-only to disable continuation.

This audit is exploratory. It reports actual changes in certificate, nominal direction and other selected fields separately by role for 504 TCGA rows including controls and both clocks. These are computational checks on dependent rows. Per-file agreement, A82 threshold fields, A79 median partitions, and A87 remain separate checks. A complete diagnostic report never authorises a PASS on mismatched files.

A secondary THCA RNA calculation compares eight fixed consecutive blocks (25 or 26 entries each) on 64 shifted dyadic grids per precision. The reported upper bound uses the largest per-block upper bound, or null if any block could not be bounded. No patient-level scores are distributed. Regenerate the reference from the byte-matched Linux job using the pinned Python environment.

    python3 -B a88/localize05.py /absolute/private/job-directory > /tmp/thca05-replay.json
    cmp /tmp/thca05-replay.json a88/thca05.json
