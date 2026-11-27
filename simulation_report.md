# Pseudo-bulk simulation report

Generated 2026-11-27 14:32 by `scripts/simulate_pseudobulk.R`. Mode: **DEV (small test run)**.

Input: 100064 cells, 49 cell types (`celltype_subset`), 26 patients.

## Settings

| Setting | Value |
|---|---|
| label_col | celltype_subset |
| merge_map | (none) |
| drop_types | (none) |
| n_folds | 5 |
| n_samples_per_fold | 5 |
| cells_per_sample | 500 |
| min_donor_cells | 5 |
| dirichlet_alpha | 100 |
| seed | 2026 |
| out_dir | ref/pseudobulk_dev |

## Patients per subtype and fold

| Subtype | Fold 1 | Fold 2 | Fold 3 | Fold 4 | Fold 5 |
|---|---|---|---|---|---|
| ER+ | 3 | 2 | 2 | 2 | 2 |
| HER2+ | 1 | 1 | 1 | 1 | 1 |
| TNBC | 2 | 2 | 2 | 2 | 2 |

## Folds

| Fold | Test patients | Subtypes | Samples | Types available | Types present |
|---|---|---|---|---|---|
| 1 | CID3586, CID4495, CID44971, CID4463, CID4471, CID4530N | ER+ 3, HER2+ 1, TNBC 2 | 5 | 47 | 44 |
| 2 | CID45171, CID4465, CID4513, CID4535, CID4040 | ER+ 2, HER2+ 1, TNBC 2 | 5 | 45 | 41 |
| 3 | CID3838, CID44041, CID44991, CID3941, CID4067 | ER+ 2, HER2+ 1, TNBC 2 | 5 | 46 | 40 |
| 4 | CID4066, CID4515, CID3963, CID4461, CID4398 | ER+ 2, HER2+ 1, TNBC 2 | 5 | 46 | 39 |
| 5 | CID3921, CID4523, CID3946, CID3948, CID4290A | ER+ 2, HER2+ 1, TNBC 2 | 5 | 42 | 40 |

*Types available*: at least one test patient has >= 5 cells of the type. *Types present*: the type appears in at least one simulated sample.

## Cell types not present in every fold, or missing from a fold's reference

*Patients that can supply*: patients with >= 5 cells of the type (all folds). `+` present in samples; `s` available but not drawn (sampling chance, shrinks with more samples); `X` no test patient in the fold has enough cells. *Reference gap*: folds whose training patients (all other folds) cannot supply the type, so the reference used to deconvolve that fold will lack it.

| Cell type | Patients that can supply | Fold 1 | Fold 2 | Fold 3 | Fold 4 | Fold 5 | Reference gap (folds) |
|---|---|---|---|---|---|---|---|
| Myeloid_c5_Macrophage_3_SIGLEC1 | 1 | X | s | X | X | X | 2 |
| T_cells_c5_CD8+_GZMK | 2 | + | X | X | X | X | 1 |
| Myeloid_c7_Monocyte_3_FCGR3A | 3 | s | X | X | X | X | 1 |
| Cycling PVL | 4 | X | + | s | s | X |  |
| B cells Naive | 5 | + | X | s | + | X |  |
| Myoepithelial | 7 | + | X | s | s | X |  |
| Myeloid_c0_DC_LAMP3 | 9 | + | + | s | + | + |  |
| Cancer Her2 SC | 11 | s | + | + | + | + |  |
| Cancer LumA SC | 11 | + | s | + | s | + |  |
| Luminal Progenitors | 11 | + | s | + | + | s |  |
| Mature Luminal | 11 | + | + | + | s | X |  |
| Myeloid_c3_cDC1_CLEC9A | 12 | + | + | + | s | s |  |
| Myeloid_c4_DCs_pDC_IRF7 | 15 | + | + | s | + | + |  |
| Cycling_Myeloid | 17 | + | + | s | + | + |  |
| Myeloid_c9_Macrophage_2_CXCL10 | 17 | + | s | + | + | + |  |
| CAFs Transitioning s3 | 18 | s | + | + | + | + |  |
| CAFs myCAF like s4 | 19 | + | + | + | s | + |  |
| CAFs MSC iCAF-like s2 | 20 | + | + | + | s | + |  |

## Output files

- `patient_folds.csv`: patient, subtype, fold
- `foldk_bulk.rds`: genes x samples summed raw counts, all genes
- `foldk_truth_cellfrac.csv` / `foldk_truth_umifrac.csv`: samples x cell types true fractions (rows sum to 1)
- `foldk_sample_log.csv`: template patient of each sample
- `sessionInfo.txt`: R and package versions
