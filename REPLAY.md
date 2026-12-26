# A88 replay record · 26 December 2026, Vancouver

The original v0.1.0rc3 tag resolves to afd31e69d43cf79adbc7ce79a420493e3a29cf69. On Linux x86-64 with Python 3.12.16 and g++ 14.2 the original bash run.sh all completed with all 12 input files verified. Both the standard run and an independent run through the checkpointed orchestration matched 52 reference artifacts byte for byte. These runs share the RC3 numerical implementation. A resume test revalidated all 14 stages. This record makes no numerical claims about a Mac.

The current list is defined in [a88/expected.py](a88/expected.py). The earlier list below covers 36 CSV files. The complete check also includes a82/three/table.csv, 14 JSON artifacts and the Rotterdam prediction digest. A separate graphics replay reproduced the 12 post hoc Rotterdam IPCW intervals on the original fixed predictions.

# A84C replay record · 24 December 2026, Vancouver

The first audit stopped before TCGA training. The original expression links returned HTTP 404. An archive retrieval attempt on macOS failed at name resolution. Neither attempt tested the numerical pipeline.

The Linux audit recovered all nine data files from the public inodb fork of the cBioPortal Datahub. A second download using commit 0cc9138746c08b304f8dac92c31983e0ef44af1d and the RC2 verifier matched all nine A71 hashes again. The program reads matrices only. No mirror code is executed. Input availability can change. A local copy passing the same checks can be used.

The full run used RC1 with DATA_DIR and TCGA_DIR set to verified local inputs. Offline, ACTG, Rotterdam and TCGA stages exited successfully. All 36 listed CSV outputs matched byte for byte on Linux. RC2 has identical study code and reference files. Its retrieval, installation and API were checked separately. No second complete RC2 run or cross-platform numerical agreement is claimed.

- A71 regenerated the expression matrix, organisational split, fits, mutations of held-out data, forecasts and outcome comparisons. The predictions.sha.csv digest was 986df7e47bab3691c734055a8b06aaf322cfb96a4dc4a5836058f520c3360b17.
- A79 repeated 172,800 comparisons using artificial censoring. A80 and A81 repeated the included three-model and Rotterdam checks.
- A82 reuses historical starting bounds and some saved intermediate tables. Recomputed outputs were checked against these references. A83 checked smaller counts and the retained BLCA domains. This is computational reproducibility within the supplied workflow, not a new validation cohort or an independent derivation.
- ACTG reproduces this project's design only. Source licence approval is outstanding.

## Verified CSV files

- a71/outputs/by_day.csv
- a71/outputs/by_pair.csv
- a71/outputs/by_tumour.csv
- a71/outputs/cohorts.csv
- a71/outputs/comparisons.csv
- a71/outputs/nominal.csv
- a71/outputs/predictions.sha.csv
- a71/outputs/sensitivity7.csv
- a71/outputs/training.csv
- a72/out/actg_pairs.csv
- a72/out/actg_regret.csv
- a72/out/actg_scores.csv
- a72/out/actg_split.csv
- a79/results/by_truth.csv
- a79/results/leave_one_out.csv
- a79/results/panels.csv
- a79/results/per_comparison.csv
- a79/results/per_model.csv
- a79/results/per_tumour.csv
- a79/results/summary.csv
- a79/results/totals.csv
- a79/a80/results/models.csv
- a79/a80/results/pairs.csv
- a79/a80/results/panels.csv
- a79/a80/results/ucec.csv
- a79/a81/results/extra.csv
- a79/a81/results/models.csv
- a79/a81/results/pairs.csv
- a79/a81/results/panels.csv
- a79/a81/results/train.csv
- a82/results/all.csv
- a82/results/counts.csv
- a82/results/detail.csv
- a82/results/refined.csv
- a82/results/ten.csv
- km84.csv
