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

If a derived matrix or prediction checksum differs, the default mode may continue a separate diagnostic calculation in a disposable scratch copy. This requires matching rounded expression bins (1e-5) or score bins (1e-4) and, for scores, matching all pairwise order and tie indicators at 0 and 1e-8. Only the corresponding local derived-input digest bindings in this copy are replaced. The frozen code, external data requirements and reference comparisons remain unchanged. This mode has no authority to convert a mismatch into a PASS. A diagnostic run is never a cross-platform replication.

## Figures and independent verification

After installing the Python dependencies, run the following commands with new output paths outside the checkout.

    python3 a88/graphics.py /tmp/jointc84-figures
    python3 a88/graphics.py /tmp/jointc84-figures-ci --rotterdam /absolute/path/rotterdam.csv

The first uses aggregate tables. The second regenerates the Rotterdam scores and repeats 1,999 paired resamples with fixed predictions. See [extras/PLAN87.md](extras/PLAN87.md) for the scope of the post hoc analysis. This is a sampling diagnostic for IPCW. It does not provide confidence intervals for the completion bounds.

For the standard Linux launcher, pass the private directory printed by bash run.sh all to python3 a88/verify_manifest.py after the command has succeeded.
