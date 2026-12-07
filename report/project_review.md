# Project review: do deconvolution choices change breast cancer ecotypes?

CPSC 545 final project, Steven Chen and Brennan Katsube. This is a study guide for the presentation and the report: what we did, why, how the methods work, what the results mean, and questions to expect.

All numbers come from the committed outputs in `results/` (runs of Dec 4, 2026). The comparison arm is used unless stated otherwise.

---

## 1. The project in one paragraph

Wu et al. (2021, *Nat Genet*) built a single-cell atlas of 26 breast tumours. They used it as a reference to **deconvolve** 1,985 METABRIC bulk tumours with CIBERSORTx, which estimates how much of each of 46 cell types is in each tumour. They then **clustered** those fractions into nine "ecotypes" with different survival.

Every conclusion about ecotypes therefore rests on a single deconvolution method. We kept everything else fixed (the reference cells, labels, genes, clustering and survival analysis) and swapped only the method: CIBERSORTx, MuSiC, BayesPrism and an NNLS baseline. We then asked three questions:
1. How accurate is each method on simulated tumours with known answers?
2. Do the methods agree on real METABRIC tumours?
3. Do the ecotypes, and their survival differences, stay the same?

**Short answer:**
- **Survival.** Ecotypes predict survival under every method.
- **Membership.** Which tumours fall in which ecotype changes a lot (ARI 0.13–0.47).
- **Robust ecotypes.** Only the basal and HER2 poor-prognosis ecotypes are robust.
- **Accuracy.** The paper's own accuracy check was optimistic: when the test tumours are held out, CIBERSORTx's median r drops from 0.64 to 0.49.

---

## 2. What we did, step by step

| Step | What | Who | Script |
|---|---|---|---|
| 1 | Download Wu et al. scRNA counts from GEO (GSE176078), check checksums | Brennan | `download_scRNA.sh` |
| 2 | Build the single-cell reference object; merge the 4 cycling labels into one "Cycling" → 46 types | Brennan | `build_scRNA_ref.R` |
| 3 | Download and clean METABRIC: update gene symbols, average duplicate probes, convert to linear scale; 1,980 tumours | Steven | METABRIC prep |
| 4 | Shared gene list = genes in both datasets (18,094) | Steven | `resources/genes_common.txt` |
| 5 | Simulate 500 held-out pseudo-bulk mixtures (5 folds × 100) with known fractions | Brennan | `simulate_pseudobulk.R` |
| 6 | Deconvolve pseudo-bulk and METABRIC with NNLS and MuSiC | Brennan | `run_nnls.R`, `run_music.R` |
| 7 | Deconvolve with CIBERSORTx (Docker image via Apptainer) and BayesPrism | Steven | `02*`/`03_cibersortx_collect.R`, `run_bayesprism.R` |
| 8 | Score accuracy on pseudo-bulk | Brennan | `score_pseudobulk.R` |
| 9 | Measure agreement between methods on METABRIC | Brennan / Steven | `metabric_agreement.R` |
| 10 | Cluster each method's METABRIC fractions into 9 ecotypes; Kaplan–Meier, log-rank and Cox | Steven | `ecotypes.R` |
| 11 | Compare ecotypes across methods (ARI, matching, survival) | Steven | `compare_ecotypes.R` |

Everything except CIBERSORTx runs in a single Apptainer image (R 4.5.3) built from `environment.yml`, so both of our HPC accounts used identical package versions. Jobs ran through Slurm on the Fir cluster.

---

## 3. Data

### scRNA-seq reference (Wu et al. 2021)
- **Tumours:** 26 primary breast tumours: 11 ER+, 5 HER2+, 10 TNBC.
- **GEO counts:** 29,733 genes × 100,064 cells, as UMI counts. Slide 5 quotes 130,246 cells from the paper; we did not track down why the GEO object has fewer (see Q&A).
- **Labels:** we used the finest published labels, `celltype_subset`, which has 49 labels. We merged the four cycling labels (cancer, myeloid, PVL and T cells) into one "Cycling" type, giving **46 types**, as in the paper's Extended Data Fig. 10.

### METABRIC (Curtis et al. 2012)
- **Source:** Illumina microarray, log2 scale, from cBioPortal `brca_metabric`, with clinical tables.
- **Tumours:** we kept 1,980 tumours with expression and overall survival. The paper reports 1,985; we could not find the other 5 on cBioPortal.
- **Gene symbols:** updated with HGNChelper. 408 duplicate probes were averaged, giving 20,184 genes.
- **Scale:** every method receives **linear** values (2^x), because deconvolution assumes expression adds up linearly across cells, and that is only true on the linear scale.

### Shared genes
The 18,094 genes present in both datasets. Every method uses this list (or a subset it selects itself), so differences between methods are not caused by different gene universes.

---

## 4. Key design decisions and why

### 4.1 Two arms
| | Reproduction arm | Comparison arm |
|---|---|---|
| Goal | Follow the paper as closely as possible | Put every method on the same footing |
| Methods | CIBERSORTx | All four |
| Cell types | All 46 | Only types seen in ≥ 2 reference patients (each ≥ 5 cells); 45 on METABRIC |
| Reference cells | Random 15% of each type (the paper's code, seed 123) | Up to 200 cells per patient per type |

**Why two arms?**
- The reproduction arm checks that we can rebuild Wu's result at all. If we couldn't, any comparison would be meaningless.
- The comparison arm is needed because **MuSiC cannot use a type seen in only one patient**: it models variation *across* patients. If we kept the 46 types for CIBERSORTx but not for MuSiC, differences could come from the type list, not the method.

**Why cap at 200 cells per patient per type instead of 15%?**
- A random 15% is dominated by whichever patients contributed the most cells. A per-patient cap gives each patient a fairer say.
- The cap also keeps the reference small enough for MuSiC and BayesPrism to fit in memory.
- **Bonus:** comparing CIBERSORTx on the two references gives a built-in control for how much the *reference sampling alone* moves the ecotypes (ARI 0.47).

**Alternative considered:** run every method with 46 types and let MuSiC drop the single-patient ones. We rejected this because the methods would then estimate different sets of types.

### 4.2 Held-out pseudo-bulk (not the paper's in-sample check)
- **The paper's check:** 26 pseudo-bulks, one per tumour, built from the *same tumours* that were in the reference. That is like testing a model on its training data: the reference has already seen those exact cells.
- **Our check:** split the patients into 5 folds (balanced by subtype), and build fold k's reference only from the other folds. Holding patients out removes the leakage. This follows Hu & Chikina (2024).

**How a mixture is made:**
- 2,000 cells per mixture.
- The composition copies one real test patient's make-up, with random variation (Dirichlet, α = 100).
- All cells of a given type come from **one donor patient**. This keeps real patient-to-patient differences, as in a real tumour, instead of averaging them away.

We record both the **cell fractions** and the **UMI fractions** (each type's share of the total mRNA), so every method can be scored against the quantity it actually estimates.

**Why α = 100?** It keeps the mixtures realistic: close to a real tumour's composition, but varied enough that per-type correlations are meaningful.

**Why 5 folds?** With 26 patients, 5 folds leaves about 5 test patients and 21 reference patients per fold. More folds would leave too few test patients for rare types; fewer would shrink the reference.

### 4.3 Rare cell types ("Option B")
A type may appear in fold k's mixtures only if:
- at least 1 test patient has ≥ 5 cells of it, **and**
- at least 2 reference patients each have ≥ 5 cells of it.

Otherwise we would be scoring a method on a type its reference cannot contain. This makes **43 of 46** types testable. Three are never testable: SIGLEC1 macrophages, CD8+ GZMK T cells and FCGR3A monocytes.

### 4.4 Scoring
- **Main metric:** Pearson r per cell type across mixtures. This asks: when the true amount of a type goes up, does the estimate go up too?
  - This is what matters for ecotypes, because clustering uses z-scored fractions, i.e. *relative* differences between tumours, not absolute levels.
- **Reliable at r ≥ 0.388:** the paper's bar (p < 0.05 with n = 26). We also use a stricter bar of r ≥ 0.5, because with 500 mixtures almost any r is "significant".
- **Testable:** a type must be present in ≥ 20 mixtures.
- **Also reported:** per-sample r, RMSE and bias.
- **BayesPrism is scored against UMI fractions;** the others against cell fractions. BayesPrism estimates the share of mRNA, not the share of cells. Scoring it against cell fractions would penalise it for answering a different question.

### 4.5 METABRIC agreement
- There is no ground truth on METABRIC, so the only question we can ask is whether the methods agree.
- **Per tumour:** correlation of the full composition between two methods.
- **Per cell type:** correlation of that type's fractions across 1,980 tumours.
- A method pair counts for a type only if both methods vary and are non-zero in ≥ 20 tumours. Without this rule, near-all-zero columns gave r = 1 or r = 0 from one or two tumours.

### 4.6 Ecotypes: copy Wu's recipe exactly
- Each type is **z-scored** across tumours.
- `cola::consensus_partition` with **spherical k-means (skmeans)**, 100 repeats, seed 123.
- **k = 9 fixed** for every method.

**Why fix k = 9?**
- If each method picked its own k, a change in ecotypes could just mean a different number of clusters.
- Fixing k isolates the effect of the fractions themselves.
- cola's own suggested k was 9 for our reproduction anyway. For other runs it suggested 5–10.

**Types that are zero in every tumour** cannot be z-scored and are dropped. This mostly affects MuSiC and NNLS, which therefore cluster on fewer types (28–40 of 46).

**Version:** we used cola 2.16.1; the paper used 1.2.0. The method is the same, but defaults may differ slightly.

### 4.7 Comparing ecotypes
- **Adjusted Rand index (ARI):** how similar two partitions are, after correcting for chance.
  - 1 means identical; 0 means no better than random.
  - It does not need the cluster labels to match, which is important because "E3" in one run is not "E3" in another.
- **Hungarian matching:** to name the matching ecotypes, we pair each method's ecotypes one-to-one with the reproduction's, maximising the number of shared tumours. We then report:
  - the % of tumours in their matched ecotype;
  - the Jaccard overlap per ecotype (shared tumours ÷ tumours in either).
- **Reference run:** our reproduction-arm CIBERSORTx, the closest we can get to Wu's own ecotypes. Wu's per-tumour assignments are not public in a usable form.

### 4.8 Survival
- **Kaplan–Meier curves and log-rank tests** per run, for overall survival (OS) and disease-specific survival (DSS).
- **Cox models:**
  - ecotype as a factor, with each run's best 5-year-OS ecotype as the reference group;
  - unadjusted, and adjusted for age and ER status.
- The adjusted model asks whether an ecotype carries information *beyond* what ER status already tells you.

---

## 5. How the methods work

All four solve the same problem. A bulk tumour's expression **b** (one value per gene) is modelled as a mix of cell-type profiles:

> **b ≈ S f**, where S is the genes × cell types signature matrix from the single-cell data and f holds the cell-type fractions (f ≥ 0, sum = 1).

They differ in how they build S, which genes they use, how they weight genes, and whether they correct for differences between platforms.

### NNLS (non-negative least squares): the baseline
- **Signature:** S = the average raw counts per cell for each type.
- **Genes:** only marker genes, the top 50 per type ranked by specificity (expression in this type ÷ expression in the next-highest type, with ≥ 10 CPM). Markers are chosen from the reference patients only, separately for each fold.
- **Fit:** find the f ≥ 0 that minimises ‖b − S f‖², then rescale to sum to 1.
- **Weaknesses:**
  - Every gene counts equally, so a few highly expressed genes dominate the fit.
  - It has no notion of noise or of patient-to-patient variation.
  - It cannot separate closely related states, such as the CD8 T-cell subsets, whose markers overlap.
- **Estimates:** cell fractions, because the profiles are counts per cell.

### MuSiC (Wang et al. 2019): weighted least squares
- Builds S from the single cells, adjusting for **cell size** (total mRNA per cell), so its output is a fraction of cells.
- **Key idea:** it weights each gene by how *consistent* it is across reference patients. Genes whose expression in a cell type varies a lot between patients get down-weighted, because they are unreliable markers.
- It iterates: estimate f, re-weight the genes, estimate again.
- **Needs ≥ 2 patients per type** to measure cross-patient variance. This is why the comparison arm exists.
- **MuSiC all-gene:** MuSiC also returns a plain unweighted NNLS over all genes. We kept it as a cross-check. It shows that MuSiC's weighting roughly doubles accuracy (median r 0.55 vs 0.29).

### CIBERSORTx (Newman et al. 2019): the paper's method
- **Builds a compact signature matrix** of a few hundred discriminating genes from the single cells. We used Wu's settings: 300–500 genes per type, q < 0.01, 5 replicates, 50% sampling.
- **Fit:** ν-support-vector regression (ν-SVR) instead of least squares.
  - SVR ignores small errors and penalises large ones linearly, so it is **robust to noisy and outlier genes**.
  - It also handles correlated (similar) cell types better than least squares.
- **S-mode batch correction,** used on METABRIC only, adjusts for differences between the single-cell platform (10x droplet) and the bulk platform (microarray). It is the only one of our four methods that explicitly corrects for platform differences.
  - We did *not* use it on pseudo-bulk, because the mixtures come from the same platform as the reference.
- **Estimates:** relative cell fractions.
- **Practical note:** CIBERSORTx needs a token from the authors and runs from their Docker image, which we ran through Apptainer on the cluster.

### BayesPrism (Chu et al. 2022): Bayesian with a full prior
- Uses the **full single-cell expression** of each type, not a small signature, as a prior.
- **Model:** a Bayesian generative model. Each bulk sample's reads are split among cell types, and the sampler infers both the fractions and each type's sample-specific expression.
- **Updates the reference** for each bulk sample. This lets it absorb some differences between the reference and the bulk, a partial correction for batch effects.
- **Estimates the mRNA (UMI) share** of each type, not the cell share. A large cell with lots of mRNA counts more.
- **Our settings:** vignette defaults. Ribosomal, mitochondrial, MALAT1 and sex-chromosome genes are removed and only protein-coding genes are kept (~14,900 genes). We report θ after the reference update, with a fixed Gibbs seed per fold.
- **Trade-off:** it is the slowest of the four methods (about 17 minutes per fold of 100 mixtures).

### Quick comparison
| | NNLS | MuSiC | CIBERSORTx | BayesPrism |
|---|---|---|---|---|
| Model | Least squares | Weighted least squares | ν-SVR | Bayesian (Gibbs sampling) |
| Genes | 50 markers per type | All shared, weighted | 300–500 signature genes per type | ~14,900 protein-coding |
| Uses patient variation | No | Yes (weights) | No | Partly (prior) |
| Platform correction | No | No | Yes (S-mode) | Partial (reference update) |
| Output | Cell fraction | Cell fraction | Cell fraction | UMI fraction |

---

## 6. Results, explained

### 6.1 Reproduction: we recover Wu's structure
- cola's own suggested k was 9, the same as Wu's.
- The partition is stable: 1 − PAC 0.92, mean silhouette 0.82.
- Ecotype sizes are 154–264 tumours (Wu: 160–269).
- Clear matches to Wu's ecotypes:
  - Our **E5** (Basal_SC, luminal progenitors, Cycling; n = 205; worst 5-yr OS, 0.63) = **Wu's E3**, also n = 205.
  - Our **E7** (Her2_SC, S100A9 monocytes; 5-yr OS 0.65) = **Wu's E7**.
  - Our **E2** (CD4/CD8 T cells, macrophages) is most likely **Wu's E4**, the immune ecotype.
- Survival differs between ecotypes: OS log-rank p = 2.3 × 10⁻⁹; 5-year DSS p = 2.6 × 10⁻¹⁸.
- **Interpretation:** our pipeline is faithful enough that comparing methods within it is meaningful.

### 6.2 Accuracy on held-out pseudo-bulk
| Method | Reliable r ≥ 0.39 (of 43) | Reliable r ≥ 0.5 | Median r per type | RMSE |
|---|---|---|---|---|
| BayesPrism | **36** | **31** | **0.64** | 0.053 |
| MuSiC | 30 | 22 | 0.55 | 0.053 |
| CIBERSORTx | 29 | 21 | 0.49 | 0.052 |
| MuSiC all-gene | 13 | 9 | 0.29 | 0.070 |
| NNLS | 10 | 4 | 0.26 | 0.078 |
| *Paper, CIBERSORTx in-sample* | *32 (of 46)* | – | *0.64* | – |

**What it means:**
- **BayesPrism is the most accurate.** It is best for 27 of 43 types. Using the full single-cell profiles (rather than a few hundred genes) helps separate similar states.
- **Gene weighting matters as much as the method.** MuSiC's weighting doubles its accuracy over plain all-gene NNLS (0.55 vs 0.29). Plain NNLS on 50 markers is weakest.
- **The paper's check was optimistic.** CIBERSORTx held out reaches 0.49 against the paper's in-sample 0.64, a drop of about 0.15. Part of that gap is the leakage the paper's design allowed.
- **Cell type matters as much as method:**
  - Easy for all four: myoepithelial cells, ACKR1 endothelium and EGR1 macrophages. These have distinctive markers.
  - Hard for all four: naive B cells, LumB cancer cells and mature luminal cells. They are rare, or very similar to neighbouring states. LumB cancer cells blur into LumA and HER2 cancer cells.
- **Accuracy depends on which patients are held out.** At most 10 types (BayesPrism) pass r ≥ 0.5 in all 5 folds.
- **CIBERSORTx under-estimates T cells** on pseudo-bulk (−0.16 of the mixture) and over-estimates myeloid cells (+0.10).
- RMSE is similar across the top three methods because most fractions are small. Per-type r is more informative for clustering.

### 6.3 METABRIC: the methods tell different stories
| Lineage (mean fraction) | NNLS | MuSiC | CIBERSORTx | BayesPrism |
|---|---|---|---|---|
| Cancer cells | 0.41 | 0.48 | **0.11** | 0.29 |
| T cells | 0.01 | 0.01 | **0.26** | 0.04 |
| Cycling | 0.00 | 0.09 | 0.13 | 0.22 |
| Myeloid | 0.18 | 0.05 | 0.15 | 0.04 |

- **CIBERSORTx is the odd one out:** a quarter of each tumour is T cells and only 11% is cancer cells.
  - On pseudo-bulk, CIBERSORTx *under*-estimates T cells.
  - So its high METABRIC T-cell share is most likely produced by the microarray-vs-scRNA platform difference, or by S-mode's correction of it, and not by greater accuracy.
- **Agreement per tumour (median r):**
  - The least-squares methods agree with each other: NNLS vs MuSiC 0.79, MuSiC vs MuSiC all-gene 0.90.
  - Agreement with CIBERSORTx is low for NNLS (0.13) and MuSiC (0.27); BayesPrism agrees best, at 0.61.
- **Per type, agreement with CIBERSORTx is low for all methods:** median r 0.06 (MuSiC), 0.15 (NNLS), 0.36 (BayesPrism).
- **MuSiC and NNLS give near-zero fractions** for many types on METABRIC: about 20 types are non-zero in fewer than 20 tumours, against 1 for CIBERSORTx and BayesPrism.
- **Accuracy does not predict agreement** (Spearman −0.14 across 108 method × type points).
  - A type a method gets right on pseudo-bulk is not more likely to agree with CIBERSORTx on METABRIC.
  - **Interpretation:** pseudo-bulk accuracy is measured on the same platform as the reference, so it doesn't capture the platform shift. METABRIC is a different problem.

### 6.4 Ecotypes across methods
| Run (vs reproduction) | ARI | Tumours in matched ecotype | Basal ecotype, Jaccard | HER2 ecotype, Jaccard |
|---|---|---|---|---|
| CIBERSORTx, comparison reference | **0.47** | **68%** | 0.79 | 0.62 |
| BayesPrism | 0.32 | 60% | **0.81** | 0.48 |
| MuSiC | 0.21 | 44% | 0.43 | 0.53 |
| NNLS | 0.13 | 33% | 0.13 | 0.39 |

- **Baseline from reference sampling alone:** the same method (CIBERSORTx) with a different sample of reference cells gives ARI 0.47. About a third of tumours move just from re-sampling the reference. Ecotype membership is sensitive even before the method changes.
- **Changing the method lowers agreement further,** in the same order as METABRIC agreement with CIBERSORTx: BayesPrism > MuSiC > NNLS.
- **Each run is stable on its own:** 1 − PAC 0.85–0.92 for every run. So the disagreement is between methods, not clustering noise within one method.
- **The basal ecotype is the most robust:** Jaccard ~0.8 for CIBERSORTx and BayesPrism; lost by NNLS.
  - NNLS's "matched" group has a 5-year OS of 0.79 instead of 0.63, so it is a different group of tumours.
- **The HER2 ecotype** is moderately recovered by every method (0.39–0.62) and keeps its poor survival.
- **Survival:**
  - Every method's ecotypes separate OS and DSS (log-rank p from 4 × 10⁻⁴ to 10⁻²⁹).
  - NNLS and MuSiC all-gene separate it the least.
  - After adjusting for age and ER, the number of ecotypes with a significant hazard ratio ranges from 1 to 6 of 8 across runs.
  - So *which* ecotypes carry independent prognostic information depends on the method.

### 6.5 Bottom line
- **Holds under every method:** "ecotypes predict survival".
- **Does not hold:** "tumour X belongs to ecotype Y". It depends on the method and even on the reference sample.
- **Robust:** the basal and HER2 poor-prognosis ecotypes. They are driven by strong cancer-cell signals that every method picks up.
- **Fragile:** the immune and stromal ecotypes, which rely on rare or closely related immune and stromal states.

---

## 7. Limitations
1. **Platform mismatch.** METABRIC is microarray; the reference is 10x scRNA-seq. Only CIBERSORTx corrects for this explicitly. Our pseudo-bulk benchmark is same-platform, so it overstates how well every method does on METABRIC.
2. **Idealised mixtures.** Pseudo-bulk is summed single-cell counts. It has no dissociation bias and no RNA degradation, and it doesn't include cells lost during dissociation.
3. **Only 26 patients.** Rare types have one or two donors, so references for them are thin, and fold-to-fold variation is large.
4. **No truth on METABRIC.** Agreement is not accuracy: two methods can agree and both be wrong.
5. **Different quantities.** BayesPrism estimates mRNA share; the others estimate cell share. We score each against the matching truth, but on METABRIC we compare them directly.
6. **Different clustering inputs.** MuSiC and NNLS give all-zero columns for some types on METABRIC, so they cluster on fewer types.
7. **Small differences from the paper:** 1,980 vs 1,985 tumours, cola 2.16.1 vs 1.2.0, and no public per-tumour ecotype labels to compare against directly.

---

## 8. Questions classmates may ask

**Q: Why not just trust CIBERSORTx, since it's the paper's method?**
A: That is exactly the assumption we test. On held-out pseudo-bulk, CIBERSORTx is mid-pack (29 reliable types), behind BayesPrism (36). And on METABRIC it gives a very different composition from the other three methods.

**Q: Which method should people use for ecotypes, then?**
A: There is no single winner. BayesPrism is the most accurate on pseudo-bulk and agrees best with CIBERSORTx on METABRIC, so it is a good second method. The safer practice is to report ecotypes from more than one method, or restrict them to well-estimated cell types (as Wu's DWLS check did).

**Q: If every method's ecotypes predict survival, does it matter that membership changes?**
A: Yes, if you use ecotypes to say something about a specific tumour, or to say which cell types drive outcome. The survival signal is mostly carried by the basal and HER2 ecotypes, which are largely subtype. After adjusting for ER, the number of significant ecotypes swings from 1 to 6 of 8 depending on the method.

**Q: Isn't the survival signal just PAM50 subtype in disguise?**
A: Partly. The basal ecotype loses significance after adjusting for ER status (HR 1.21, p = 0.26 in our reproduction). The HER2 ecotype and two others stay significant, so ecotypes add some information beyond ER, but not much.

**Q: What does an ARI of 0.47 mean intuitively?**
A: About two-thirds of tumours (68%) land in the matching ecotype. An ARI of 0 would be random; 1 would be identical. For comparison, a random relabelling of 9 groups gives an ARI of about 0.

**Q: Why is the CIBERSORTx-vs-CIBERSORTx ARI only 0.47?**
A: The two runs differ only in which reference cells were sampled (15% random vs up to 200 per patient). Small changes in the signature matrix shift fractions slightly, and z-scoring plus clustering amplifies those shifts at the boundaries between ecotypes. It is our noise floor: method differences should be judged against it.

**Q: Why score per cell type rather than per sample?**
A: Ecotypes cluster tumours on z-scored fractions, so what matters is whether a method ranks tumours correctly for each cell type. That is the per-type correlation. Per-sample r is dominated by the big types (cancer cells, CAFs) and hides failures on small ones.

**Q: Why is 0.388 the reliability cut-off?**
A: It's the paper's: the correlation that is significant at p < 0.05 with n = 26 pseudo-bulks. We kept it for comparability and added r ≥ 0.5, because with 500 mixtures much smaller correlations would also be "significant".

**Q: Why does BayesPrism get scored against different truth?**
A: It estimates the share of mRNA, not the share of cells. A cancer cell with three times the mRNA of a T cell counts three times as much. Scoring it against cell fractions would mark it wrong for answering a different question correctly.

**Q: Is the comparison fair to BayesPrism, given it is scored against UMI fractions?**
A: It is the fairest choice available. Each method is scored against the quantity it claims to estimate. On METABRIC, where we compare methods directly, this difference is listed as a limitation.

**Q: Why does CIBERSORTx call so many T cells on METABRIC?**
A: We think it is platform-related. On same-platform pseudo-bulk it *under*-estimates T cells. Its S-mode batch correction adjusts the signature for microarray data, which may shift weight towards immune genes. We can't confirm this without METABRIC ground truth.

**Q: Why not use real bulk tumours with known composition, like flow cytometry?**
A: METABRIC has none, and we found no breast cancer bulk dataset with matched single-cell or flow data at this resolution (46 states). That's why we use pseudo-bulk plus agreement.

**Q: Why is pseudo-bulk accuracy unrelated to METABRIC agreement?**
A: Pseudo-bulk shares the reference's platform, so it tests the method under ideal conditions. METABRIC adds a platform shift that affects each method and cell type differently. A method can be accurate in the lab setting and still diverge on microarray data.

**Q: How did you choose the 50 NNLS markers and the other settings? Did you tune them?**
A: They were fixed in `config.R` before we looked at any accuracy results, and we did not tune them. CIBERSORTx used the paper's settings; BayesPrism and MuSiC used their documented defaults.

**Q: Why did MuSiC and NNLS give all-zero cell types on METABRIC?**
A: Least squares with a non-negativity constraint pushes weak or collinear types to exactly zero. When the microarray signal for a rare state is faint, or looks like a neighbouring state, the fit assigns it nothing. CIBERSORTx and BayesPrism spread weight more smoothly.

**Q: Why fix k = 9 rather than let each method choose?**
A: So that a change in ecotypes reflects the fractions, not a different number of clusters. cola independently suggested k = 9 for our reproduction; for the other runs it suggested 5–10.

**Q: How do you know ecotype E5 in one run is "the same" as in another?**
A: We don't rely on labels. We match ecotypes one-to-one by the largest tumour overlap (the Hungarian algorithm), then report how much they overlap (Jaccard). ARI doesn't need matching at all.

**Q: Why 1,980 tumours and not 1,985?**
A: cBioPortal's METABRIC release has 1,980 tumours with both expression and survival. We couldn't identify the 5 missing ones. That is 0.25% of the cohort, so it is unlikely to matter.

**Q: The slide says 130,246 cells but the data has about 100,000. Which is right?**
A: We used the 100,064 annotated cells in the public GEO object (GSE176078). The paper's headline figure is larger; we haven't confirmed exactly why (most likely cells the authors filtered out or did not deposit), so say that honestly. It doesn't affect the comparison, because every method uses the same cells. *Consider changing slide 5 to "about 100,000 cells" to avoid the question.*

**Q: Couldn't the differences just be random seeds?**
A: Within each method, the clustering is stable across 100 repeats (1 − PAC 0.85–0.92), and seeds are fixed. The CIBERSORTx two-reference control (ARI 0.47) measures reference-sampling noise. The other methods fall well below it.

**Q: What would you do with more time?**
A: Four things:
- run the paper-style in-sample check ourselves, to measure the optimism directly;
- add reproduction-arm pseudo-bulk for CIBERSORTx and BayesPrism;
- build a consensus ecotype across methods;
- test a platform-shifted benchmark, e.g. deconvolving a bulk RNA-seq dataset with matched single-cell data.

**Q: Why did you need two arms? Isn't that extra complexity?**
A: Without the reproduction arm, we couldn't show that our pipeline matches the paper. Without the comparison arm, MuSiC couldn't run on the same cell types as the others. As a bonus, the two CIBERSORTx runs give us the reference-sampling noise floor.

**Q: How long did things take to run?**
A:
- Clustering: each ecotype run took 4–6 minutes.
- BayesPrism: the slowest method, about 17 minutes per fold of 100 mixtures.
- CIBERSORTx: required a token and its Docker image (run through Apptainer).
- Everything ran as Slurm jobs, not on the login node.

**Q: What's the take-home message for someone using deconvolution in their own work?**
A: Three points:
- Fractions from one method shouldn't be treated as measurements.
- Coarse, strong signals (basal and HER2 cancer cells) are robust; fine immune and stromal states are not.
- Check results with at least two methods, and validate on held-out data, not the reference.

---

## 9. Numbers to remember
- **Data:** 26 patients; 46 cell types (43 testable); 500 held-out mixtures; 1,980 METABRIC tumours; 18,094 shared genes.
- **Reliable types (r ≥ 0.39):** BayesPrism 36, MuSiC 30, CIBERSORTx 29, NNLS 10.
- **CIBERSORTx median r:** 0.64 (paper, in-sample) → 0.49 (held out).
- **Accuracy vs agreement:** Spearman −0.14.
- **ARI vs reproduction:** CIBERSORTx other reference 0.47, BayesPrism 0.32, MuSiC 0.21, NNLS 0.13.
- **Reproduction survival:** OS log-rank p = 2.3 × 10⁻⁹; every run is significant.

## 10. References
- Wu SZ et al. A single-cell and spatially resolved atlas of human breast cancers. *Nat Genet* 53, 1334–1347 (2021).
- Newman AM et al. Determining cell type abundance and expression from bulk tissues with digital cytometry. *Nat Biotechnol* (2019).
- Chu T et al. Cell type and gene expression deconvolution with BayesPrism enables Bayesian integrative analysis across bulk and single-cell RNA sequencing in oncology. *Nat Cancer* (2022).
- Wang X et al. Bulk tissue cell type deconvolution with multi-subject single-cell expression reference. *Nat Commun* (2019).
- Hu M, Chikina M. Heterogeneous pseudobulk simulation enables realistic benchmarking of cell-type deconvolution methods. *Genome Biol* 25:169 (2024).
- Curtis C et al. The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups. *Nature* (2012).
- Gu Z et al. cola: an R/Bioconductor package for consensus partitioning. *Nucleic Acids Res* (2021).
- Avila Cobos F et al. Benchmarking of cell type deconvolution pipelines for transcriptomics data. *Nat Commun* (2020).
