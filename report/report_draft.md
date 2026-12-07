# Do breast cancer ecotypes survive a change of deconvolution method?

Steven Chen, Brennan Katsube. CPSC 545 final report (draft, 2026-11-30)

> Status (Dec 4): Methods and Results are drafted from the finished runs. Still to write: Abstract,
> Discussion, and Brennan's MuSiC/NNLS settings (3.3). Section 4.2 needs Brennan's review.
> Target length: 10 pages including figures. Suggested split: Steven writes Sections 3.1, 3.3, 3.5,
> 3.6 and 4.1/4.3/4.4; Brennan writes Sections 3.2, 3.4 and 4.2.

## Abstract (write last, ~200 words)

Wu et al. (2021) deconvolved 1,985 METABRIC bulk tumours with CIBERSORTx, using their single-cell
breast cancer atlas as the reference. They clustered the estimated cell-state fractions into nine
"ecotypes" with distinct survival. Deconvolution methods differ in their models and their known
biases, so we asked whether the ecotypes depend on that one choice. We kept the reference cells,
labels, genes and clustering fixed and changed only the method: CIBERSORTx, MuSiC, BayesPrism and
an NNLS baseline. On pseudo-bulk mixtures from held-out patients, [TBD: ranking]. On METABRIC, the
methods agreed [TBD] per cell type, and re-clustering gave ecotypes with ARI [TBD] against the
CIBERSORTx ecotypes. [TBD: survival conclusion.]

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
  - We kept 1,980 tumours that have expression and overall survival. Wu used 1,985.
    [TBD: one line on why the 5 differ, if we find out.]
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
- **MuSiC** (Wang 2019), commit f21fe67. [Brennan: settings]
- **NNLS** baseline: non-negative least squares on the mean expression profile of each type.
  [Brennan: normalisation]
- Everything except CIBERSORTx runs in one Apptainer image built from the shared `environment.yml`
  (R 4.5.3), so both HPCs use identical package versions.

### 3.4 Agreement between methods on METABRIC

- For each cell type, we compute the Spearman (and Pearson) correlation of its fractions across the
  1,980 tumours, for every pair of methods.
- We also compare the mean fraction of each major lineage per method, to show systematic offsets
  (for example, cell versus UMI fractions).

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
- **Reference ecotypes:** (a) our CIBERSORTx reproduction; (b) Wu's published METABRIC assignments,
  if available in their supplementary tables [TBD].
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

### 4.2 Accuracy on held-out pseudo-bulk (Aim 3) [Brennan to review]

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
  - MuSiC with marker genes nearly doubled its median r compared with MuSiC on all genes, so gene
    selection mattered as much as the choice of method.
  - NNLS was the weakest.
- **Optimism of the in-sample check.** Tested on held-out patients, CIBERSORTx reached a median
  per-type r of 0.49, against Wu's in-sample 0.64. That is a drop of about 0.15, with 29 rather than
  32 reliable types (from 43 testable types rather than 46).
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

**Table 3.** Mean METABRIC fraction per lineage (sum of states), comparison arm.

| Lineage | NNLS | MuSiC | CIBERSORTx | BayesPrism |
|---|---|---|---|---|
| Cancer (4 SC states) | 0.41 | 0.48 | **0.11** | 0.29 |
| Cycling | 0.00 | 0.09 | 0.13 | 0.22 |
| T cells | 0.01 | 0.01 | **0.26** | 0.04 |
| Myeloid | 0.18 | 0.05 | 0.15 | 0.04 |
| CAFs | 0.21 | 0.15 | 0.12 | 0.12 |
| Endothelial | 0.11 | 0.17 | 0.09 | 0.11 |

- **Overall composition.**
  - CIBERSORTx assigns about a quarter of each tumour to T cells and about a tenth to the four cancer
    states.
  - The least-squares methods assign 40–48% to cancer and almost nothing to T cells.
  - On pseudo-bulk, CIBERSORTx *under*-estimated T cells (Section 4.2). Its high METABRIC T-cell
    share therefore most likely comes from the microarray-vs-scRNA platform difference, or from S-mode
    correcting it, and not from accuracy.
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
- The NNLS and MuSiC all-gene runs gave the weakest separation (OS χ² 28–34 vs 45–57 for the other
  runs).
- After adjusting for age and ER, the number of ecotypes with a significant HR varied from 1 to 6 of
  8 across runs. Which ecotypes carry independent prognostic information therefore depends on the
  method.
- [Fig. 5: KM per run, `results/<arm>/ecotypes/<method>/plots/km_OS.pdf`; all log-rank results in
  `results/ecotype_comparison/survival_logrank_all.csv`]

**Summary of Aim 4.**
- That ecotypes predict survival holds for every method.
- Which tumours belong to which ecotype does not. Apart from the basal and HER2 ecotypes, membership
  depends on both the deconvolution method and the sampled reference cells.

## 5. Discussion (~1 page)

- Main answer. [TBD]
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
