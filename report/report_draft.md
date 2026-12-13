# Do breast cancer ecotypes survive a change of deconvolution method?

Steven Chen, Brennan Katsube. CPSC 545 final report (draft, 2026-12-11)

> Status (Dec 11): All sections are drafted from the finished runs (Dec 4), plus two Dec 11 additions:
> the in-sample check (3.2, Table 2b) and the lineage table/figure (Table 3, Fig. 3c). Brennan filled in
> the Abstract, 3.3 (MuSiC/NNLS settings), 3.4, the Discussion's main answer, and reviewed 4.2. Every
> number was re-checked against `results/`. Still to do: figures for the final layout; Steven's review.
> Dec 12 (Steven): CIBERSORTx and BayesPrism in-sample runs added to Table 2b; reproduction-arm
> CIBERSORTx/BayesPrism pseudo-bulk added to 4.2.
> Target length: 10 pages including figures. Suggested split: Steven writes Sections 3.1, 3.3, 3.5,
> 3.6 and 4.1/4.3/4.4; Brennan writes Sections 3.2, 3.4 and 4.2.

## Abstract (~200 words)

Wu et al. (2021) deconvolved 1,985 METABRIC bulk tumours with CIBERSORTx, using their single-cell
breast cancer atlas as the reference. They clustered the estimated cell-state fractions into nine
"ecotypes" with distinct survival. Deconvolution methods differ in their models and their known
biases, so we asked whether the ecotypes depend on that one choice. We kept the reference cells,
labels, genes and clustering fixed and changed only the method: CIBERSORTx, MuSiC, BayesPrism and
an NNLS baseline. On 500 pseudo-bulk mixtures from held-out patients, BayesPrism tracked the most
of the 43 testable cell states (36 with r ≥ 0.39), ahead of MuSiC (30), CIBERSORTx (29) and NNLS
(10). Held out, CIBERSORTx reached a median per-state r of 0.49, against 0.64 in the paper's
in-sample check. Rebuilding that check on the same 26 tumours showed that including the test tumour
in the reference alone raised CIBERSORTx's median r from 0.49 to 0.59, close to the paper's value,
and raised every other gene-selecting method by 0.09–0.12.
On METABRIC, the methods gave very different compositions, and their per-state
agreement with CIBERSORTx was low (median r 0.06–0.36). Pseudo-bulk accuracy did not predict this
agreement. Re-clustering the other three methods' fractions gave ecotypes with ARI 0.13–0.32
against our CIBERSORTx reproduction;
re-sampling the CIBERSORTx reference cells alone gave 0.47. Every method's ecotypes still separated
overall survival (log-rank p ≤ 4 × 10⁻⁴), but only the basal and HER2-enriched poor-prognosis
ecotypes were recovered consistently. Ecotypes predict survival under every method, but tumour
membership depends on the deconvolution method.

## 1. Introduction (~0.75 page)

- **Tumour ecosystems and prognosis.** Bulk cohorts (METABRIC, TCGA) are large and have long
  follow-up but no cellular resolution. scRNA-seq atlases have the resolution but few patients.
  Deconvolution connects the two.
- **Wu et al. 2021.** 26 primary tumours, about 100k cells, 49 published cell states (`celltype_subset`).
  - They deconvolved METABRIC with CIBERSORTx.
  - They clustered the fractions into 9 ecotypes (E1–E9) with different survival: E3 had poor outcome;
    E4 (immune-rich) had good outcome.
  - They checked robustness with DWLS on 32 well-predicted states. That is a second method but a
    restricted cell-type set.
- **Why the method could matter.** Methods differ in their noise model, in using a signature
  matrix or all genes, in handling batch effects between platforms, and in estimating fractions of
  cells or of mRNA. Benchmarks show the methods disagree most on rare and closely related states,
  which are exactly what the 46-state ecotypes rely on (Avila Cobos et al. 2020; Hu & Chikina 2024).
- **Our question and aims.** Is the ecotype structure, and its survival association, a property of
  the tumours or of the deconvolution method?
  1. Reproduce Wu's CIBERSORTx fractions and ecotypes.
  2. Compare four methods on METABRIC.
  3. Measure accuracy on pseudo-bulk with known truth.
  4. Test ecotype robustness (ARI and survival).

## 2. Data (~0.5 page)

- **scRNA-seq reference.** GEO GSE176078: UMI counts, 29,733 genes × 100,064 cells, 26 patients.
  - We used the published `celltype_subset` labels (49). We merged the four cycling states into
    "Cycling", which gives 46 states. This matches Wu's Fig. 8a; its legend says "45", but the
    figure shows 46 states, so we read the legend as a typo.
  - Wu's Methods also move every cancer cell with a proliferation score > 0 into Cycling. The GEO
    "Cancer Cycling" label already reflects that step: it agreed 93.6% with our recomputed 11-gene
    score.
- **METABRIC.** From cBioPortal `brca_metabric`, the Illumina microarray file (log2) with clinical
  tables.
  - We kept 1,980 tumours that have expression and overall survival. Wu used 1,985; the current
    cBioPortal release has no other tumours with both, and we could not identify the missing 5
    (0.25% of the cohort).
  - Gene symbols were updated with HGNChelper 0.8.16, and 408 duplicate probes were averaged in log2,
    giving 20,184 genes.
  - All methods receive linear values (2^x).
- **Shared gene set.** The intersection of METABRIC and scRNA genes after symbol updates:
  **18,094 genes** (`resources/genes_common.txt`). Every method uses it.
- **Endpoints.** Overall survival (OS_MONTHS, OS_STATUS). Disease-specific survival (VITAL_STATUS =
  "Died of Disease").

## 3. Methods (~3 pages)

### 3.1 Two analysis arms

| | Reproduction arm | Comparison arm |
|---|---|---|
| Purpose | Stay as close to Wu et al. as possible | Same inputs for all methods |
| Methods | CIBERSORTx only | CIBERSORTx, MuSiC, BayesPrism, NNLS |
| Reference cells | 15% of each type, random (seed 123), all patients (Wu's code) | up to 200 cells per patient per type, seed per fold (`select_reference_cells`) |
| Cell types | 46 | 46 in total; a type is included only if ≥ 2 patients each have ≥ 5 cells of it; 45 on METABRIC (SIGLEC1 macrophages are excluded: one patient) |

In the comparison arm, excluded types are written as 0, so every output has the same 46 columns.

### 3.2 Pseudo-bulk benchmark (Brennan)

- Patients are split into 5 folds (seed 2026). For each fold, 100 mixtures are built from the
  fold's test patients.
- Following Hu & Chikina (2024), each cell type in a mixture is sampled from a single patient. This
  keeps patient-level variation between cell types, as in a real tumour.
- The reference for fold k uses only the patients in the other folds.
- **Rule for rare types (Option B).** A type can appear in fold k's mixtures only if at least one
  fold-k test patient and at least 2 training patients each have ≥ 5 cells of it. 43 of the 46 types
  are testable; the 3 that never are: SIGLEC1 macrophages, CD8+ GZMK T cells and FCGR3A monocytes.
- Truth is recorded as both cell fractions and UMI fractions. BayesPrism is scored against UMI
  fractions, because it estimates the mRNA share; the other methods are scored against cell fractions.
- **Metrics:**
  - per-type Pearson r across the 500 mixtures (the property that matters for clustering);
  - per-sample r, RMSE and bias;
  - a type is testable if present in ≥ 20 mixtures, and reliable at r ≥ 0.388 (Wu's p < 0.05 at
    n = 26) or r ≥ 0.5.
- **In-sample check (the paper's design).** To measure the optimism directly, we rebuilt Wu's
  check: 26 whole-tumour pseudo-bulks, each the sum of all of one patient's cells, with the patient's
  real composition as truth (`simulate_tumour_pseudobulk.R`). Each method deconvolves these same 26
  samples twice:
  - *in-sample*: with the reference from all 26 patients (the METABRIC reference), as in the paper;
  - *held out*: each tumour with its fold's reference, which excludes that patient (the references
    of the main benchmark).
  - Only the reference differs, so the change in r is the effect of the test tumour's own cells
    being in the reference. Scored on the 43 testable types, r across the 26 tumours (the paper's n),
    in-sample vs held-out compared per type with a paired Wilcoxon test (`score_insample.R`).

### 3.3 Deconvolution methods

- **CIBERSORTx** (Newman 2019), run from the official Docker image through Apptainer, with Wu's
  settings:
  - signature matrix: `--single_cell TRUE --G.min 300 --G.max 500 --q.value 0.01 --replicates 5
    --sampling 0.5 --fraction 0.75`;
  - METABRIC: S-mode batch correction (`--rmbatchSmode TRUE`) and relative fractions;
  - pseudo-bulk: no batch correction (the mixtures come from the same platform as the reference).
- **BayesPrism** (Chu 2022), v2.2.3.
  - Reference: raw counts. Cell type = cell state = label.
  - Gene filtering: ribosomal, mitochondrial, MALAT1 and sex-chromosome genes are removed, and
    only protein-coding genes are kept (vignette defaults). This leaves about 14,900 genes.
  - We report the final θ after the reference update. The Gibbs sampler uses a fixed seed per fold.
  - Its output is UMI fractions.
- **MuSiC** (Wang 2019), v1.0.0, commit f21fe67.
  - `music_prop()` with package defaults, on raw counts. Input: all 18,094 shared genes; MuSiC
    weights each gene by its cross-patient variance within each type, and adjusts for cell size, so
    its output is cell fractions.
  - A type needs ≥ 2 reference patients (`music_min_patients`), since MuSiC models variation across
    patients. In the comparison arm the shared rule already guarantees this, so nothing extra is
    excluded.
  - We also kept MuSiC's unweighted all-gene NNLS estimate (`Est.prop.allgene`) as a cross-check,
    reported as "MuSiC, all genes".
- **NNLS** baseline (R `nnls`).
  - Signature: the average raw counts per cell of each type, so the fitted amounts scale with
    the number of cells (cell fractions). No further normalisation or gene scaling.
  - Genes: the top 50 markers per type, ranked by specificity (CPM in the type + 1) / (CPM in the
    next-highest type + 1), requiring ≥ 10 CPM in the type. Markers are chosen from the reference
    patients only, separately for each fold.
  - The non-negative solution is rescaled to sum to 1. All settings were fixed in `config.R`
    before any accuracy results were seen.
- Everything except CIBERSORTx runs in one Apptainer image built from the shared `environment.yml`
  (R 4.5.3), so both HPCs use identical package versions.

### 3.4 Agreement between methods on METABRIC

There is no ground truth on METABRIC, so we measure agreement between methods
(`metabric_agreement.R`).

- **Per tumour:** for every pair of methods, the Pearson correlation between the two estimated
  compositions of each tumour (46 values), summarised by the median over the 1,980 tumours.
- **Per cell type:** the Pearson (and Spearman) correlation of a type's fractions across the 1,980
  tumours, for every pair of methods.
  - A pair counts for a type only if both methods vary and give it a non-zero fraction in ≥ 20
    tumours. Otherwise the type is marked sparse or constant; its r is still reported but not used
    in medians. Without this rule, near-all-zero columns gave r = 1 or r = 0 from one or two tumours.
- **Accuracy vs agreement:** for each method and type, pseudo-bulk r (Section 3.2) against the
  METABRIC correlation with CIBERSORTx, the paper's method, summarised by Spearman's ρ.
- **Lineages:** the mean fraction of each major lineage per method (sum of its states), to show
  systematic offsets.

### 3.5 Ecotypes (Steven)

- **Recipe.** Wu's code (`analyse_results.cibersortx.R`):
  - each state is z-scored across tumours;
  - `cola::consensus_partition` with skmeans, all rows, max_k = 10, 100 repeats, seed 123;
  - k fixed at 9 for every method.
  - States that are zero in every tumour cannot be z-scored and are dropped; this affects MuSiC and
    NNLS.
  - We used cola 2.16.1; Wu used 1.2.0.
- **Labels.** Ecotypes from each method are matched to the reference ecotypes by largest tumour
  overlap (Hungarian matching on the contingency table).
- **Reference ecotypes:** our CIBERSORTx reproduction (reproduction arm). Wu's per-tumour METABRIC
  ecotype assignments are not public in a usable form, so we compare with their published ecotype
  sizes, defining states and survival instead.
- **Robustness:**
  - ARI between methods.
  - Stability within each method: the cola consensus score and resampling.
  - A control: ARI between two CIBERSORTx runs that differ only in reference cells (reproduction
    vs comparison arm). This separates the effect of the method from the effect of reference sampling.

### 3.6 Survival

- **Kaplan–Meier** curves per ecotype for each method, with log-rank tests.
- **Cox models:**
  - ecotype as a factor, with each run's best 5-year-OS ecotype as the reference;
  - unadjusted, and adjusted for age at diagnosis and ER status.
- **What we compare:** whether the hazard ratios keep their direction and significance across methods.

### 3.7 Pseudo-bulk vs METABRIC distributions (`compare_distributions.R`)

Added after reviewer feedback, to check whether the pseudo-bulk test resembles METABRIC.
- **Composition.**
  - We compared the true pseudo-bulk fractions (500 mixtures) with each method's METABRIC estimates, per lineage.
  - Coverage: the share of METABRIC tumours that fall outside the 1st–99th percentile of the pseudo-bulk truth.
  - We also compared the subtype mix of the pseudo-bulk templates with METABRIC's (from ER/PR/HER2 status).
- **Marker genes.**
  - Each cell type's marker set is the NNLS markers chosen from all 26 patients: up to 50 per type, fixed before any results.
  - *Coherence* is the median pairwise Spearman correlation between a type's markers across samples. It is computed on log2(CPM + 1) for pseudo-bulk and on log2 for METABRIC. Markers of one cell type should rise and fall together as that type's share changes.
  - We test across cell types (Spearman) whether coherence on METABRIC relates to agreement between methods, and whether it relates to pseudo-bulk accuracy.

## 4. Results (~4 pages)

Figure files (PDF) are listed in brackets. All numbers come from the committed outputs in
`results/` (runs of Dec 4, 2026).

### 4.1 Our CIBERSORTx run reproduces Wu's ecotype structure (Aim 1)

**Fractions.**
- CIBERSORTx (S-mode) fitted the 1,980 METABRIC tumours with a median per-tumour correlation of
  0.64 between observed and reconstructed expression.
- All 46 states were non-zero in at least 1,479 tumours.
- The four SCSubtype cancer states behaved as expected: each was highest in the matching PAM50
  group. The exception is LumA tumours, which received more LumB_SC than LumA_SC.
- Cycling cells made up 14.7% of each tumour on average.

**Ecotypes.**
- Following Wu's code (z-score per state, cola skmeans, 100 repeats, seed 123), cola's own
  suggested number of clusters was **k = 9**, the same as Wu's.
- The k = 9 partition was stable (1 − PAC 0.92, mean silhouette 0.82).
- Ecotype sizes were 154–264 tumours, against Wu's 160–269.
- [Fig. 1: `results/reproduction/ecotypes/cibersortx_wu/plots/celltype_z_heatmap.pdf`]

**Table 1.** Reproduced ecotypes. Defining states are those with the highest mean z-score; Wu's
labels are from their text and figure descriptions.

| Ours | n | Defining states | PAM50 (largest groups) | 5-yr OS | Wu |
|---|---|---|---|---|---|
| E1 | 255 | cDC1, IL1B monocytes, mature luminal | 151 LumA, 84 LumB | 0.82 | ? |
| E2 | 264 | CD4 IL7R/CCR7 and CD8 IFNG T cells, LAM2 macrophages | 112 claudin-low | 0.77 | E4 (immune), likely |
| E3 | 237 | iCAF s1, ACKR1 endothelium, immature PVL, myoepithelial | 107 LumA, 68 Normal | **0.88** | ? (best OS) |
| E4 | 187 | IFIT1 and ZFP36 CD8 T cells, LumB_SC | 117 LumB | 0.76 | ? |
| E5 | 205 | **Basal_SC, luminal progenitors, Cycling** | 153 Basal | **0.63** | **E3** (n = 205) |
| E6 | 238 | myCAF s4/s5, immature PVL | 142 LumA | 0.83 | ? |
| E7 | 154 | **Her2_SC, S100A9 monocytes** | 91 HER2 | **0.65** | **E7** |
| E8 | 217 | FCGR3A monocytes, RGS5 and LYVE1 endothelium | 123 LumA | 0.85 | ? |
| E9 | 223 | LumB_SC, AREG NK cells, CD8 T cells | 127 LumB | 0.77 | ? |

- Wu's two named poor-outcome ecotypes are clearly recovered:
  - **basal/proliferative** (our E5 = Wu E3, identical size);
  - **HER2-enriched** (our E7 = Wu E7).
- The immune-rich ecotype (Wu E4) most likely corresponds to our E2.
- Without Wu's per-tumour assignments, the remaining ecotypes cannot be matched with confidence.

**Survival.** [Fig. 1b: `.../cibersortx_wu/plots/km_OS.pdf`, `km_DSS.pdf`]
- Ecotypes differed in overall survival (log-rank χ² = 56.5, 8 df, p = 2.3 × 10⁻⁹) and more
  strongly in 5-year disease-specific survival (χ² = 101.1, p = 2.6 × 10⁻¹⁸).
- **Unadjusted Cox (OS).** With E3 (best OS) as reference, every ecotype had HR > 1. The highest was
  E7/HER2 (HR 2.28, 95% CI 1.74–3.00).
- **Adjusted for age and ER status:**
  - E7 (HR 1.74, 1.30–2.34), E4 (1.70) and E9 (1.57) remained significant.
  - The basal E5 dropped to HR 1.21 (p = 0.26), since ER status already captures most of what
    separates it.

### 4.2 Accuracy on held-out pseudo-bulk (Aim 3)

**Table 2.** Accuracy on 500 held-out mixtures, 43 testable types, comparison arm. A type is
"reliable" at r ≥ 0.39 (the paper's significance bar at n = 26) or at r ≥ 0.5.

| Method | Truth | Reliable r ≥ 0.39 | Reliable r ≥ 0.5 | Median r per type | Median r per sample | RMSE | Types r ≥ 0.5 in all 5 folds |
|---|---|---|---|---|---|---|---|
| BayesPrism | UMI | **36** | **31** | **0.64** | **0.69** | 0.053 | **10** |
| MuSiC | cell | 30 | 22 | 0.55 | 0.51 | 0.053 | 2 |
| CIBERSORTx | cell | 29 | 21 | 0.49 | 0.41 | **0.052** | 5 |
| MuSiC, all genes | cell | 13 | 9 | 0.29 | 0.28 | 0.070 | 1 |
| NNLS | cell | 10 | 4 | 0.26 | 0.21 | 0.078 | 1 |
| *Wu et al., CIBERSORTx in-sample* | cell | *32* | – | *0.64* | – | – | – |

[Fig. 2: `results/comparison/scores/plots/heatmap_r.pdf`]

- **Ranking.**
  - BayesPrism tracked the most types: it had the highest r for 27 of 43 types; CIBERSORTx and
    MuSiC had the highest r for 8 each.
  - MuSiC's gene weighting nearly doubled its median r compared with its own unweighted all-gene
    fit (0.55 vs 0.29), on the same genes. How genes are weighted mattered as much as the choice
    of method.
  - NNLS was the weakest.
- **Sensitivity to the truth used.** Scoring every method against the same truth narrows
  BayesPrism's lead:
  - Against cell fractions, BayesPrism has 32 reliable types and median r 0.53, against MuSiC's
    30 and 0.55 and CIBERSORTx's 29 and 0.49. It is best for 15 types, MuSiC for 14, CIBERSORTx
    for 12.
  - Against UMI fractions, BayesPrism stays ahead: 36 and 0.64, against CIBERSORTx's 33 and 0.57
    and MuSiC's 34 and 0.55.
  - So BayesPrism tracks the most types under either truth, but its median-r lead over MuSiC
    holds only when it is scored against the quantity it estimates.
- **Optimism of the in-sample check.** Tested on held-out patients, CIBERSORTx reached a median
  per-type r of 0.49, against Wu's in-sample 0.64. That is a drop of about 0.15, with 29 rather than
  32 reliable types (from 43 testable types rather than 46). This comparison mixes two differences,
  the leakage and the mixture design (26 whole tumours vs 500 varied mixtures), so we separated them
  (Table 2b).

**Table 2b.** The paper's in-sample check rebuilt: the same 26 whole-tumour pseudo-bulks, deconvolved
with a reference that excludes the tumour (held out) or includes it (in-sample, Wu's design). 43
types; reliable at r ≥ 0.388. [Fig. 2b: `results/comparison/scores/plots/insample_vs_heldout.pdf`]

| Method | Median r per type, held out → in-sample | Reliable types | Types higher in-sample | Paired Wilcoxon p | Median r per tumour |
|---|---|---|---|---|---|
| CIBERSORTx | 0.49 → **0.59** | 26 → 35 | 32 of 43 | **0.0001** | 0.49 → 0.69 |
| BayesPrism (UMI truth) | 0.56 → **0.67** | 28 → 34 | 34 of 43 | **0.0005** | 0.73 → 0.79 |
| MuSiC | 0.43 → **0.52** | 23 → 27 | 30 of 43 | **0.03** | 0.53 → 0.59 |
| NNLS | 0.24 → **0.36** | 15 → 19 | 24 of 39 | 0.11 | 0.23 → **0.56** |
| MuSiC, all genes | 0.35 → 0.30 | 18 → 17 | 21 of 42 | 0.70 | 0.27 → 0.28 |

- **Leakage inflates accuracy for every method that learns from the reference.**
  - CIBERSORTx gains 0.10 in median r and 9 reliable types (26 → 35), and BayesPrism gains 0.12 and
    6 types; both shifts are clear (paired Wilcoxon p < 0.001; 32 and 34 of 43 types higher in-sample).
  - MuSiC gains 0.09 in median r and 4 reliable types, and NNLS gains 0.12 and 4 types.
  - The gain is uneven across types: the median paired gain per type is 0.02 (MuSiC) and 0.07 (NNLS),
    and a few types gain a lot: for NNLS, Cancer Basal SC (0.24 → 0.90) and T-regs (0.18 → 0.68);
    for MuSiC, rare dendritic cells (cDC2 −0.11 → 0.49; LAMP3 DCs 0.09 → 0.60).
  - NNLS's per-tumour r more than doubles (0.23 → 0.56), so the composition-level check is the most
    flattering one.
  - MuSiC's unweighted all-gene fit shows no gain. This fits the idea that leakage acts through the
    genes a method picks (NNLS markers) or up-weights (MuSiC), which are then tuned to the test cells.
- **Size of the effect.** Leakage alone moves every gene-selecting method by 0.09–0.12 in median r.
  For CIBERSORTx it explains most of the 0.15 gap to Wu: rebuilt in-sample, our CIBERSORTx reaches
  0.59 with 35 reliable types, close to the paper's 0.64 and 32 (of 46 types); held out on the same 26
  tumours it falls to 0.49 with 26. The remaining ~0.05 is within what differs between the two runs
  (types scored, reference sampling, CIBERSORTx version). The mixture design matters less for
  CIBERSORTx (0.49 on both the 26 whole tumours and the 500 mixtures) than for MuSiC (0.43 vs 0.55)
  and BayesPrism (0.56 vs 0.64). [`results/comparison/scores/insample_*.csv`]
- **Reproduction-arm references give the same accuracy.** Re-running every method on the reproduction
  arm's 500 held-out mixtures (references from a random 15% of each type's cells, as Wu did, instead of
  at most 200 cells per patient) changed little: BayesPrism 36 reliable types, median r 0.63 (comparison
  arm 36, 0.64); CIBERSORTx 30, 0.49 (29, 0.49); MuSiC 28, 0.51 (30, 0.55); MuSiC all genes 13, 0.27
  (13, 0.29); NNLS 14, 0.30 (10, 0.26). So the ranking does not depend on how reference cells are
  sampled. [`results/reproduction/scores/pseudobulk_summary.csv`]
- **Stable vs fold-dependent types.** Few types passed r ≥ 0.5 in every fold (at most 10, for
  BayesPrism), so accuracy depends on which patients are held out.
- **Types that are easy or hard for every method.**
  - Recovered by all four methods (r ≥ 0.5): myoepithelial cells, ACKR1 endothelium and EGR1
    macrophages.
  - Below r = 0.39 for all four: naive B cells, Cancer LumB_SC and mature luminal cells.
  - CIBERSORTx recovered Cancer Her2_SC poorly (r = 0.17), even though Her2_SC defines E7.
- **Bias.** Summed over T-cell states, CIBERSORTx under-estimated T cells by 0.16 of the mixture and
  over-estimated myeloid cells by 0.10. The other methods' lineage biases were at most 0.06.

### 4.3 The methods give different METABRIC compositions (Aim 2)

[Fig. 3a: `results/comparison/agreement/plots/heatmap_pair_r.pdf`;
Fig. 3b: `.../link_accuracy_agreement.pdf`]

**Table 3.** Mean METABRIC fraction per lineage (sum of states; Wu's major cell types), comparison
arm. For context, the last column is the scRNA atlas's own mean composition over its 26 tumours; it
is not ground truth for METABRIC, because dissociation changes which cells are captured.
[Fig. 3c: `results/comparison/agreement/plots/lineage_composition.pdf`; all lineages in
`metabric_lineage_means.csv`, from `scripts/lineage_composition.R`]

| Lineage | NNLS | MuSiC | CIBERSORTx | BayesPrism | *scRNA atlas* |
|---|---|---|---|---|---|
| Cancer (4 SC states) | 0.41 | 0.48 | **0.11** | 0.29 | *0.20* |
| Cycling | 0.00 | 0.09 | 0.13 | 0.22 | *0.07* |
| T/NK cells | 0.01 | 0.01 | **0.26** | 0.04 | *0.33* |
| Myeloid | 0.18 | 0.05 | 0.15 | 0.04 | *0.10* |
| CAFs | 0.21 | 0.15 | 0.12 | 0.12 | *0.07* |
| Endothelial | 0.11 | 0.17 | 0.09 | 0.11 | *0.08* |
| Normal epithelial | 0.02 | 0.02 | 0.05 | 0.10 | *0.03* |
| PVL | 0.07 | 0.02 | 0.04 | 0.06 | *0.07* |
| B cells + plasmablasts | 0.00 | 0.00 | 0.05 | 0.04 | *0.06* |

- **Overall composition.**
  - CIBERSORTx assigns about a quarter of each tumour to T cells and about a tenth to the four cancer
    states.
  - The least-squares methods assign 40–48% to cancer and almost nothing to T cells.
  - On pseudo-bulk, CIBERSORTx *under*-estimated T cells (Section 4.2). Its high METABRIC T-cell
    share therefore most likely comes from the microarray-vs-scRNA platform difference, or from S-mode
    correcting it, and not from accuracy.
  - CIBERSORTx's METABRIC composition is the closest to the atlas's own (T/NK 0.26 vs 0.33; cancer
    0.11 vs 0.20). This fits S-mode pulling the bulk towards the reference's make-up. scRNA-seq
    over-samples immune cells, so the atlas's 33% T/NK is itself unlikely to describe a bulk tumour.
    The least-squares methods sit at the other extreme, with almost no T, B or plasma cells. Without
    ground truth we cannot say which is closer, only that the methods disagree by lineage, not just
    by state.
- **Agreement per tumour.**
  - The least-squares methods agree closely with each other (median per-tumour r: NNLS vs MuSiC
    0.79, MuSiC vs MuSiC all-gene 0.90).
  - They agree poorly with CIBERSORTx (NNLS 0.13, MuSiC 0.27).
  - BayesPrism sits closest to CIBERSORTx (0.61).
- **Agreement per cell type.** Across tumours, agreement with CIBERSORTx was low: median r over
  types 0.06 (MuSiC), 0.15 (NNLS) and 0.36 (BayesPrism).
- **Sparse states.** MuSiC and NNLS return near-zero fractions for many states: 22 and 21 states
  are non-zero in fewer than 20 tumours, against 1 each for CIBERSORTx and BayesPrism.
- **Accuracy does not predict agreement.**
  - Across method × state pairs with usable values, pseudo-bulk accuracy was unrelated to METABRIC
    agreement with CIBERSORTx (Spearman ρ = −0.14, n = 108). No method showed a positive relation.
  - So a state being accurate on pseudo-bulk does not mean the methods agree on it in METABRIC.

### 4.4 Ecotypes keep a survival signal but change membership (Aim 4)

**Clustering is stable within each method.**
- At k = 9, every run's partition was internally stable (1 − PAC 0.85–0.92).
- The disagreement below is therefore between methods, not noise within one.
- MuSiC and NNLS were clustered on fewer states (MuSiC 31–35, MuSiC all-gene 28, NNLS 37–40), since
  states that are zero in every tumour cannot be z-scored.

**Table 4.** Agreement with the reproduced ecotypes (reproduction-arm CIBERSORTx). "Matched" is the
share of tumours whose ecotype maps to the same reference ecotype after one-to-one matching by
largest overlap. [Fig. 4: `results/ecotype_comparison/plots/ari_heatmap.pdf`]

| Run | ARI | Matched | Basal E5, Jaccard | HER2 E7, Jaccard |
|---|---|---|---|---|
| CIBERSORTx, comparison reference | **0.47** | **68%** | 0.79 | 0.62 |
| BayesPrism | 0.32 | 60% | **0.81** | 0.48 |
| MuSiC | 0.21 | 44% | 0.43 | 0.53 |
| MuSiC, all genes | 0.14 | 36% | – | – |
| NNLS | 0.13 | 33% | 0.13 | 0.39 |
| MuSiC (reproduction ref.) | 0.17 | 40% | – | – |
| NNLS (reproduction ref.) | 0.13 | 36% | – | – |

- **Reference cells alone.** CIBERSORTx with the comparison-arm reference (up to 200 cells per
  patient per type, instead of Wu's 15% sample) reached ARI 0.47. Re-sampling the reference cells
  therefore already moves about a third of tumours.
- **The same method on both references** agreed even less for the other methods: ARI 0.30 (MuSiC),
  0.34 (MuSiC all-gene) and 0.16 (NNLS).
- **Changing the method lowers agreement further:**
  - BayesPrism 0.32;
  - MuSiC 0.21 (comparison) and 0.17 (reproduction);
  - MuSiC all-gene 0.14 and 0.12;
  - NNLS 0.13 in both arms.
- **Per ecotype.**
  - The basal/proliferative ecotype is the most robust: Jaccard 0.79–0.81 for both CIBERSORTx
    references and BayesPrism. It is only partly recovered by MuSiC and lost by NNLS. NNLS's matched
    group has a 5-year OS of 0.79 instead of 0.63.
  - The HER2 ecotype is recovered moderately by every method (Jaccard 0.39–0.62), and its matched
    group keeps its poor 5-year OS (0.57–0.65).
  - Most other ecotypes fall below Jaccard 0.5 outside CIBERSORTx.

**Survival.**
- Every run's ecotypes separate survival: OS log-rank p from 4 × 10⁻⁴ (NNLS) to 2 × 10⁻⁹
  (reproduction); 5-year DSS up to p = 10⁻²⁹ (BayesPrism).
- The NNLS and MuSiC all-gene runs gave the weakest separation in the comparison arm (OS χ² 28–34,
  against 45–52 for CIBERSORTx, MuSiC and BayesPrism, and 56.5 for the reproduction). In the
  reproduction arm, MuSiC (36.0) and MuSiC all-gene (33.4) were also weaker, and NNLS reached 43.5.
- After adjusting for age and ER, the number of ecotypes with a significant HR varied from 1 to 6 of
  8 across runs. Which ecotypes carry independent prognostic information therefore depends on the
  method.
- [Fig. 5: KM per run, `results/<arm>/ecotypes/<method>/plots/km_OS.pdf`; all log-rank results in
  `results/ecotype_comparison/survival_logrank_all.csv`]

**Summary of Aim 4.**
- That ecotypes predict survival holds for every method.
- Which tumours belong to which ecotype does not. Apart from the basal and HER2 ecotypes, membership
  depends on both the deconvolution method and the sampled reference cells.

### 4.5 Pseudo-bulk and METABRIC differ in composition and in marker behaviour

[Fig. 6a: `results/comparison/distributions/plots/composition_lineage.pdf`;
Fig. 6b: `.../coherence_vs_agreement.pdf`]

**Composition.**
- **Subtype mix.** The pseudo-bulk templates (Wu's patients) are 42% ER+, 21% HER2+ and 38% TNBC. METABRIC is 71% ER+, 13% HER2+ and 16% TNBC. Our accuracy test therefore over-represents TNBC-like compositions.
- **T cells.** The pseudo-bulk truth is T-cell rich: 33% of cells (16% of UMIs) are T/NK cells, against 20% cancer cells. This probably reflects dissociation, which keeps immune cells and loses cancer and stromal cells.
- **NNLS and MuSiC are outside the tested range.** They place 90–95% of METABRIC tumours below the pseudo-bulk range for T/NK cells (about 1% T cells). Their METABRIC compositions lie largely outside the space their accuracy was measured in.
- **CIBERSORTx and BayesPrism stay inside it** for every lineage (≤ 1% of tumours outside).
  - CIBERSORTx's METABRIC make-up (26% T cells, 11% cancer) is the closest to the atlas's dissociated make-up.
  - This fits a method that reproduces its reference's composition, but without ground truth it can't be told apart from accuracy.

**Gene behaviour.**
- **Average levels mostly carry over.** Mean expression per gene correlates moderately between platforms: Spearman 0.75 over 16,994 shared genes, and 0.69 over the 2,067 marker genes. Markers are not especially low on the array (19% in METABRIC's bottom quartile, against 25% of all genes).
- **Co-variation does not carry over.** A type's markers move together across pseudo-bulks (median coherence 0.31) but barely across METABRIC tumours (0.03).
- **The exceptions are where the methods agree.** The types whose markers stay coherent on the array include Cycling (0.59), myCAF s5 (0.36), IFIT1 T cells, CXCL10 macrophages and iCAF s1. Across 45 types, coherence on METABRIC tracks agreement between methods (ρ = 0.56, p = 6 × 10⁻⁵; with CIBERSORTx: BayesPrism 0.57, MuSiC 0.53).
- **Pseudo-bulk accuracy follows the pseudo-bulk markers instead.** It tracks coherence in pseudo-bulk (ρ = 0.42, p = 0.006) but not coherence on METABRIC (ρ = 0.09, p = 0.55).
- **Low expression is not the explanation.** The share of markers near the array background does not predict agreement (ρ = −0.11).

**Interpretation.**
- This explains why pseudo-bulk accuracy does not predict METABRIC agreement (Section 4.3, ρ = −0.14).
- On the microarray, most fine cell states no longer leave a coherent marker signal. Methods agree only on the types that still do.
- **Caveat.** Coherence on METABRIC also depends on how much a type really varies between tumours, which we cannot separate from the platform. Pseudo-bulk mixtures vary by design.
- Pseudo-bulk gene symbols were not updated to current HGNC names, so 16,994 rather than 18,094 genes were shared.

## 5. Discussion (~1 page)

- **Main answer.** The survival association of the ecotypes is a property of the tumours; most of
  the ecotype membership is a property of the method.
  - Every method's ecotypes separate OS and DSS.
  - Only the basal/proliferative and HER2-enriched poor-prognosis ecotypes are recovered across
    methods. They are driven by strong cancer-cell programmes that every method picks up, and they
    largely track PAM50 subtype (the basal ecotype loses significance after adjusting for ER).
  - The immune and stromal ecotypes depend on rare or closely related states, which is where the
    methods disagree most, both on pseudo-bulk and on METABRIC.
  - Membership is fragile even within one method: re-sampling CIBERSORTx's reference cells alone
    gives ARI 0.47, a noise floor that every other method falls below.
- **The paper's accuracy check was optimistic.** Held out, CIBERSORTx lost about 0.15 in median r.
  On identical tumours, putting the test tumour in the reference raised CIBERSORTx from 0.49 to 0.59
  (and the other gene-selecting methods by 0.09–0.12), so leakage accounts for most of that gap. Accuracy checks should hold the test
  patients out of the reference.
- **Platform, not accuracy, shapes the METABRIC composition.** CIBERSORTx's high METABRIC T-cell
  share, despite under-estimating T cells on pseudo-bulk, and its closeness to the atlas's own
  composition suggest that platform effects and their correction drive much of what each method
  reports on METABRIC.
- **Caveats:**
  - Tumours are deconvolved against one atlas (26 patients), so rare states have one or two donors.
  - Microarray and scRNA come from different platforms; only CIBERSORTx corrects for this
    explicitly (S-mode).
  - BayesPrism estimates UMI fractions and the others estimate cell fractions; we scored each
    against the matching truth.
  - We have 1,980 tumours, not 1,985, and cBioPortal does not mark the discovery/validation split
    that Wu used.
- Limitations of pseudo-bulk: it comes from the same platform as the reference and has no technical
  shift. Accuracy on METABRIC is therefore likely lower.
- **Implications:** report ecotypes from several methods or from a consensus, or restrict them to
  well-estimated states (as Wu's DWLS check did).

## 6. Reproducibility and contributions (~0.25 page)

- Code: github.com/katbren/CPSC545-Final-Project.
  - Shared `config.R`; pinned environment (`environment.yml`, Apptainer image).
  - MuSiC f21fe67, BayesPrism 1905205, HGNChelper 0.8.16.
  - Fixed seeds; md5 checks on the downloaded data and on the folds across the two HPCs.
- Contributions:
  - Steven: METABRIC preparation, CIBERSORTx, BayesPrism, ecotypes and survival.
  - Brennan: scRNA reference, simulator, MuSiC, NNLS, accuracy scoring.

## References (to complete)

- Wu SZ et al. A single-cell and spatially resolved atlas of human breast cancers. Nat Genet 53, 1334–1347 (2021).
- Newman AM et al. Determining cell type abundance and expression from bulk tissues with digital cytometry (CIBERSORTx). Nat Biotechnol (2019).
- Chu T et al. Cell type and gene expression deconvolution with BayesPrism. Nat Cancer (2022).
- Wang X et al. Bulk tissue cell type deconvolution with multi-subject single-cell expression reference (MuSiC). Nat Commun (2019).
- Hu M, Chikina M. Heterogeneous pseudobulk simulation enables realistic benchmarking of cell-type deconvolution methods. Genome Biol 25:169 (2024).
- Curtis C et al. The genomic and transcriptomic architecture of 2,000 breast tumours (METABRIC). Nature (2012).
- Gu Z et al. cola: an R/Bioconductor package for consensus partitioning. Nucleic Acids Res (2021).
- Avila Cobos F et al. Benchmarking of cell type deconvolution pipelines... Nat Commun (2020).
