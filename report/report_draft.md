# Do breast cancer ecotypes survive a change of deconvolution method?

Steven Chen, Brennan Katsube. CPSC 545 final report, December 2026.

## Abstract

Wu et al. (2021) deconvolved 1,985 METABRIC bulk tumours with CIBERSORTx, using their single-cell
breast cancer atlas as the reference, and clustered the estimated cell-state fractions into nine
"ecotypes" with distinct survival. We asked whether these ecotypes depend on the choice of
deconvolution method. Keeping the reference, genes and clustering fixed, we compared CIBERSORTx,
MuSiC, BayesPrism, and an NNLS baseline. On 500 pseudo-bulk mixtures from held-out patients,
BayesPrism recovered the most of the 43 testable cell states (36 with r ≥ 0.39), ahead of MuSiC
(30), CIBERSORTx (29) and NNLS (10). Rebuilding the paper's in-sample accuracy check showed that
including the test tumour in the reference raised CIBERSORTx's median r from 0.49 to 0.59, which
explains most of the gap to the published 0.64. On METABRIC, the methods disagreed: per-state
agreement with CIBERSORTx had a median r of 0.06–0.36, unrelated to pseudo-bulk accuracy. Ecotypes
from the other methods matched our CIBERSORTx reproduction with ARI 0.13–0.32, against 0.47 when
only the CIBERSORTx reference cells were re-sampled. Every method's ecotypes still separated overall
survival (log-rank p ≤ 4 × 10⁻⁴), but only the basal and HER2-enriched poor-prognosis ecotypes were
recovered consistently.

## 1. Introduction

Large bulk expression cohorts such as METABRIC have long clinical follow-up but no cellular
resolution, whereas single-cell RNA-seq atlases resolve cell states in only a few patients.
Deconvolution connects the two by estimating, for each bulk tumour, the share of each cell state
defined in a single-cell reference.

Wu et al. (2021) built such an atlas from 26 primary breast tumours (about 100,000 cells, 49
published cell states), deconvolved the METABRIC cohort with CIBERSORTx, and clustered the resulting
fractions into nine ecotypes (E1–E9). The ecotypes differed in survival: E3 had a poor outcome and
the immune-rich E4 a good one. As a robustness check, they repeated the analysis with DWLS (Tsoucas
et al. 2019) on 32 well-predicted states, which tests a second method but only on a restricted set of
cell types.

It is expected that the choice of deconvolution method matters. These methods differ in their noise model,
in whether they use a signature matrix or all genes, in how they handle differences between the bulk
and reference platforms, and in whether they estimate fractions of cells or of mRNA. Benchmarks find
that methods disagree most on rare and closely related states (Avila Cobos et al. 2020; Hu & Chikina
2024), and these are exactly what the 46-state ecotypes rely on.

We therefore asked whether the ecotype structure and its association with survival are properties of
the tumours or of the deconvolution method. Our aims were to (1) reproduce Wu's CIBERSORTx fractions
and ecotypes, (2) compare four methods on METABRIC, (3) measure their accuracy on pseudo-bulk mixtures
with known composition, and (4) test whether ecotype membership and survival associations survive a
change of method.

## 2. Data

**Single-cell reference.** We used the GEO release GSE176078: UMI counts for 29,733 genes and 100,064
cells from 26 patients, with the published `celltype_subset` labels (49 states). Following Wu et al.,
the four cycling states were merged into one "Cycling" state, giving the 46 states used for
deconvolution. Wu et al. also moved every cancer cell with a positive proliferation score into Cycling;
the GEO "Cancer Cycling" label already reflects this step (93.6% agreement with our recomputed 11-gene
score).

**METABRIC.** We downloaded the Illumina microarray expression (log2) and clinical tables of
`brca_metabric` from cBioPortal (Curtis et al. 2012) and kept the 1,980 tumours with both expression
and overall survival. Wu et al. used 1,985; the current release has no further tumours with both, and
we could not identify the missing five (0.25% of the cohort). Gene symbols were updated with
HGNChelper 0.8.16 (Oh et al. 2020) and 408 duplicate probes were averaged in log2, giving 20,184
genes. All methods received linear values (2^x).

**Shared genes and endpoints.** Every method used the same 18,094 genes, the overlap between METABRIC
and the single-cell data after symbol updates. Endpoints were overall survival (OS) and
disease-specific survival (DSS, deaths recorded as "Died of Disease").

## 3. Methods

### 3.1 Two analysis arms

We ran two arms (Table M1). The reproduction arm stays as close as possible to Wu's CIBERSORTx run;
the comparison arm gives all four methods identical inputs. In the comparison arm a state enters a
reference only if at least two patients each contribute at least five cells, because MuSiC models
variation across patients. This excludes SIGLEC1 macrophages (one patient) on METABRIC, leaving 45
states. Excluded states are written as zero, so every output has the same 46 columns.

**Table M1.** The two analysis arms.

| | Reproduction arm | Comparison arm |
|---|---|---|
| Purpose | Reproduce Wu et al. | Identical inputs for all methods |
| Methods | CIBERSORTx (Wu-style) on METABRIC, plus MuSiC and NNLS; all four on pseudo-bulk | CIBERSORTx, MuSiC, BayesPrism, NNLS |
| Reference cells | Random 15% of each state's cells (Wu's code, seed 123) | Up to 200 cells per patient per state |
| States on METABRIC | 46 | 45 (a state needs ≥ 2 patients with ≥ 5 cells) |

### 3.2 Pseudo-bulk benchmark

Patients were split into five folds (seed 2026), and 100 mixtures of 2,000 cells were built from each
fold's test patients, with proportions drawn from a Dirichlet distribution. Following Hu & Chikina
(2024), each state in a mixture is sampled from a single patient, which keeps patient-to-patient
variation between states as in a real tumour. The reference for fold k is built only from the patients
in the other folds. A state may appear in fold k's mixtures only if at least one test patient and at
least two reference patients each have five or more cells of it. Under this rule 43 of the 46 states
are testable; SIGLEC1 macrophages, CD8⁺ GZMK T cells and FCGR3A monocytes never are.

The true composition is recorded both as cell fractions and as UMI (mRNA) fractions. BayesPrism
estimates mRNA shares, so it is scored against UMI fractions and the other methods against cell
fractions. The main metric is the Pearson correlation between true and estimated fractions of each
state across the 500 mixtures, because ecotype clustering depends on how a state varies between
tumours. A state is reliable at r ≥ 0.388 (Wu's threshold, p < 0.05 at n = 26) or, more strictly, at
r ≥ 0.5. We also report the per-sample correlation, RMSE and bias.

**In-sample check.** Wu et al. validated CIBERSORTx on 26 pseudo-bulks, one per tumour, using a
reference built from the same tumours. To measure how much this inflates accuracy, we rebuilt the
check: each of the 26 whole-tumour pseudo-bulks (the sum of all of a patient's cells, with that
patient's real composition as truth) was deconvolved twice, once with the reference from all 26
patients (in-sample, as in the paper) and once with its fold's reference, which excludes that patient
(held out). Only the reference differs between the two runs. Each state is scored by r across the 26
tumours on the 43 testable states, and the two designs are compared with a paired Wilcoxon test.

### 3.3 Deconvolution methods

**CIBERSORTx** (Newman et al. 2019) was run from the official container with Wu's settings: a
single-cell signature matrix (`G.min 300`, `G.max 500`, `q 0.01`, 5 replicates, sampling 0.5,
fraction 0.75) and relative fractions. On METABRIC we used S-mode batch correction, as Wu did; on
pseudo-bulk, which comes from the same platform as the reference, we did not.

**BayesPrism** (Chu et al. 2022, v2.2.3) used raw reference counts with each state as its own cell
type. Following the vignette, ribosomal, mitochondrial, MALAT1 and sex-chromosome genes were removed
and only protein-coding genes kept (about 14,900 genes). We report the final fractions after the
reference update; the Gibbs sampler used a fixed seed per fold. Its output is mRNA fractions.

**MuSiC** (Wang et al. 2019, v1.0.0) was run with `music_prop()` defaults on raw counts and all
shared genes. MuSiC weights each gene by how consistent its expression is across patients within each
state and adjusts for cell size, so its output is cell fractions. We also kept its unweighted all-gene
least-squares estimate as a cross-check ("MuSiC, all genes").

**NNLS** served as a baseline. Its signature is the mean raw count per cell of each state, restricted
to the 50 most specific markers per state, ranked by (CPM in the state + 1) / (CPM in the next-highest
state + 1) with at least 10 CPM in the state. Markers are chosen from the reference patients only, and
the non-negative solution is rescaled to sum to one. All settings were fixed before any accuracy
results were seen. Every method except CIBERSORTx ran in one container built from a shared
environment (R 4.5.3), so both of our clusters used identical package versions.

### 3.4 Agreement between methods on METABRIC

METABRIC has no ground truth, so we measured agreement between methods. *Per tumour*, we correlated
two methods' estimated compositions of each tumour (46 values) and took the median over the 1,980
tumours. *Per state*, we correlated a state's fractions across tumours for each pair of methods. A
pair counted for a state only if both methods gave it a non-zero fraction in at least 20 tumours;
without this rule, nearly all-zero columns produced correlations of 1 or 0 from one or two tumours.
We related each method's pseudo-bulk accuracy for a state to its METABRIC agreement with CIBERSORTx
(Spearman's ρ), and summed states into Wu's major lineages to compare overall composition.

### 3.5 Pseudo-bulk versus METABRIC

To check whether the pseudo-bulk test resembles METABRIC, we compared the true pseudo-bulk
composition with each method's METABRIC estimates per lineage, counting the METABRIC tumours that fall
outside the 1st–99th percentile of the pseudo-bulk truth, and compared the subtype mix of the patients
behind the mixtures with METABRIC's (from ER, PR and HER2 status). We also asked whether each state's
marker genes behave alike on both platforms. For each state we took the NNLS markers chosen from all
26 patients (up to 50 per state) and defined *coherence* as the median pairwise Spearman correlation
between the markers across samples, on log2(CPM + 1) for pseudo-bulk and log2 for METABRIC. Markers
of one state should rise and fall together as that state's share changes. Across states, we related
coherence to METABRIC agreement and to pseudo-bulk accuracy.

### 3.6 Ecotypes and survival

Ecotypes were built with Wu's code: each state was z-scored across tumours and clustered with
`cola::consensus_partition` (Gu et al. 2021) using spherical k-means (Hornik et al. 2012), all rows,
up to 10 clusters, 100 repeats and seed 123. We fixed k = 9 for every method so that partitions are
comparable. States that are zero in every tumour cannot be z-scored and were dropped, which affects
MuSiC and NNLS. We used cola 2.16.1; Wu used 1.2.0.

Wu's per-tumour ecotype assignments are not public in a usable form, so our CIBERSORTx reproduction
served as the reference partition, and we compared it with Wu's published ecotype sizes, defining
states and survival. Each method's ecotypes were matched one-to-one to the reference ecotypes by
largest tumour overlap (Hungarian matching; Hornik 2005), and agreement was measured with the adjusted
Rand index (ARI; Hubert & Arabie 1985) and per-ecotype Jaccard index. As a control, we compared two
CIBERSORTx runs that differ only in the sampled reference cells (reproduction vs comparison arm),
which separates the effect of the method from that of reference sampling. Survival was analysed with
Kaplan–Meier curves and log-rank tests per run, and with Cox models using each run's best-surviving
ecotype as reference, unadjusted and adjusted for age at diagnosis and ER status.

## 4. Results

### 4.1 Our CIBERSORTx run reproduces Wu's ecotype structure (Aim 1)

CIBERSORTx (S-mode) fitted the 1,980 METABRIC tumours with a median correlation of 0.64 between
observed and reconstructed expression, and all 46 states were non-zero in at least 1,479 tumours. The
four cancer-cell subtype states each peaked in the matching PAM50 group, except that LumA tumours
received more LumB_SC than LumA_SC. Cycling cells made up 14.7% of each tumour on average.

Following Wu's clustering approach, cola's own preferred number of clusters was k = 9, the same as
Wu's, and the partition was stable (1 − PAC 0.92, mean silhouette 0.82). Ecotype sizes were 154–264
tumours, against Wu's 160–269 (Table 1, Figure 1). Wu's two named poor-outcome ecotypes were clearly
recovered: the basal/proliferative ecotype (our E5 = Wu's E3, identical size of 205 tumours) and the
HER2-enriched ecotype (our E7 = Wu's E7). Our E2 most likely corresponds to Wu's immune-rich E4.
Without Wu's per-tumour assignments, the remaining ecotypes cannot be matched with confidence.

**Table 1.** Reproduced ecotypes. Defining states are those with the highest mean z-score.

| Ours | n | Defining states | PAM50 (largest groups) | 5-yr OS | Wu |
|---|---|---|---|---|---|
| E1 | 255 | cDC1, IL1B monocytes, mature luminal | 151 LumA, 84 LumB | 0.82 | – |
| E2 | 264 | CD4 IL7R/CCR7 and CD8 IFNG T cells, LAM2 macrophages | 112 claudin-low | 0.77 | E4 (immune), likely |
| E3 | 237 | iCAF s1, ACKR1 endothelium, immature PVL, myoepithelial | 107 LumA, 68 Normal | **0.88** | – |
| E4 | 187 | IFIT1 and ZFP36 CD8 T cells, LumB_SC | 117 LumB | 0.76 | – |
| E5 | 205 | **Basal_SC, luminal progenitors, Cycling** | 153 Basal | **0.63** | **E3** |
| E6 | 238 | myCAF s4/s5, immature PVL | 142 LumA | 0.83 | – |
| E7 | 154 | **Her2_SC, S100A9 monocytes** | 91 HER2 | **0.65** | **E7** |
| E8 | 217 | FCGR3A monocytes, RGS5 and LYVE1 endothelium | 123 LumA | 0.85 | – |
| E9 | 223 | LumB_SC, AREG NK cells, CD8 T cells | 127 LumB | 0.77 | – |

![Figure 1](figures/fig1_ecotypes.png)

**Figure 1.** Reproduced ecotypes. Left: mean z-scored fraction of each state per ecotype. Right:
overall survival by ecotype (log-rank p = 2.3 × 10⁻⁹; dotted line at 5 years).

The ecotypes differed in overall survival (log-rank χ² = 56.5, 8 df, p = 2.3 × 10⁻⁹) and more
strongly in 5-year DSS (χ² = 101.1, p = 2.6 × 10⁻¹⁸). With E3, the best-surviving ecotype, as
reference, every ecotype had an unadjusted hazard ratio above 1, the highest for E7/HER2 (HR 2.28,
95% CI 1.74–3.00). After adjusting for age and ER status, E7 (HR 1.74, 1.30–2.34), E4 (1.70) and E9
(1.57) remained significant, whereas the basal E5 fell to HR 1.21 (p = 0.26), since ER status already
captures most of what separates it.

### 4.2 Accuracy on held-out pseudo-bulk (Aim 3)

BayesPrism recovered the most states on held-out mixtures (Table 2, Figure 2): 36 of 43 were reliable,
and it had the highest r for 27 states, against 8 each for CIBERSORTx and MuSiC. NNLS was the weakest.
MuSiC's gene weighting nearly doubled its median r compared with its own unweighted fit on the same
genes (0.55 vs 0.29), so how genes are weighted mattered as much as the choice of method.

**Table 2.** Accuracy on 500 held-out mixtures, 43 testable states, comparison arm.

| Method | Truth | Reliable r ≥ 0.39 | Reliable r ≥ 0.5 | Median r per state | Median r per sample | RMSE | States r ≥ 0.5 in all 5 folds |
|---|---|---|---|---|---|---|---|
| BayesPrism | UMI | **36** | **31** | **0.64** | **0.69** | 0.053 | **10** |
| MuSiC | cell | 30 | 22 | 0.55 | 0.51 | 0.053 | 2 |
| CIBERSORTx | cell | 29 | 21 | 0.49 | 0.41 | **0.052** | 5 |
| MuSiC, all genes | cell | 13 | 9 | 0.29 | 0.28 | 0.070 | 1 |
| NNLS | cell | 10 | 4 | 0.26 | 0.21 | 0.078 | 1 |
| *Wu et al., CIBERSORTx in-sample* | cell | *32* | – | *0.64* | – | – | – |

![Figure 2](figures/fig2_accuracy.png)

**Figure 2.** Pearson r between true and estimated fractions for each state (rows) and method
(columns) on the 500 held-out mixtures. ·: r ≥ 0.388; *: r ≥ 0.5; grey: never testable.

BayesPrism's lead depends partly on the truth it is scored against. Scored against cell fractions
like the others, it still had the most reliable states (32) but a median r of 0.53, slightly below
MuSiC's 0.55, and it was best for 15 states against 14 for MuSiC and 12 for CIBERSORTx. Scored against
UMI fractions, CIBERSORTx improved but BayesPrism stayed ahead (36 and 0.64, against
CIBERSORTx's 33 and 0.57 and MuSiC's 34 and 0.55).

Re-running all methods on the reproduction arm's mixtures, with references drawn as a random 15% of
each state's cells instead of up to 200 cells per patient, changed little: BayesPrism had 36 reliable
states (median r 0.63), CIBERSORTx 30 (0.49), MuSiC 28 (0.51), MuSiC all-gene 13 (0.27) and NNLS 14
(0.30). The ranking therefore does not depend on how reference cells are sampled.

For each method, certain cell state fractions were challenging to estimate, whilst others were easier. Myoepithelial cells, ACKR1 endothelium and EGR1
macrophages reached r ≥ 0.5 with all four methods, whereas naive B cells, LumB_SC cancer cells and
mature luminal cells stayed below 0.39 for all four. CIBERSORTx recovered Her2_SC poorly (r = 0.17),
even though this state defines the HER2 ecotype. Few states passed r ≥ 0.5 in every fold (at most 10,
for BayesPrism), so accuracy also depends on which patients are held out. Summed over states,
CIBERSORTx under-estimated T cells by 0.16 of the mixture and over-estimated myeloid cells by 0.10;
no other method had a lineage bias above 0.06.

**The paper's in-sample check was optimistic.** Held out, CIBERSORTx reached a median r of 0.49,
against 0.64 in Wu's in-sample check. Rebuilding that check on the same 26 tumours (Table 3, Figure 3)
showed that leakage of the test tumour into the reference explains most of this gap. In-sample, our
CIBERSORTx reached 0.59 with 35 reliable states, close to the paper's 0.64 and 32 reliable states
(of 46); held out on the same tumours it fell to 0.49 with 26. The remaining difference of about 0.05
is within what still differs between the two runs, namely the states scored (43 vs 46) and how
reference cells were sampled. The mixture design mattered little for CIBERSORTx, which scored 0.49
both on the 26 whole tumours and on the 500 mixtures.

**Table 3.** The paper's in-sample check rebuilt: the same 26 whole-tumour pseudo-bulks, deconvolved
with a reference that excludes the tumour (held out) or includes it (in-sample, Wu's design); 43
states, reliable at r ≥ 0.388.

| Method | Median r per state, held out → in-sample | Reliable states | States higher in-sample | Paired Wilcoxon p | Median r per tumour |
|---|---|---|---|---|---|
| CIBERSORTx | 0.49 → **0.59** | 26 → 35 | 32 of 43 | **0.0001** | 0.49 → 0.69 |
| BayesPrism (UMI truth) | 0.56 → **0.67** | 28 → 34 | 34 of 43 | **0.0005** | 0.73 → 0.79 |
| MuSiC | 0.43 → **0.52** | 23 → 27 | 30 of 43 | **0.03** | 0.53 → 0.59 |
| NNLS | 0.24 → **0.36** | 15 → 19 | 24 of 39 | 0.11 | 0.23 → **0.56** |
| MuSiC, all genes | 0.35 → 0.30 | 18 → 17 | 21 of 42 | 0.70 | 0.27 → 0.28 |

![Figure 3](figures/fig3_insample.png)

**Figure 3.** Per-state accuracy on the same 26 whole-tumour pseudo-bulks with the test tumour held
out of the reference (light) and included in it (dark, the paper's design), for each method. Dashed
line: r = 0.388.

Leakage inflated accuracy for every method except MuSiC's unweighted fit, by 0.09–0.12 in median r.
CIBERSORTx gained nine reliable states and BayesPrism six, and both shifts were consistent across
states (p < 0.001). The gain was uneven: for NNLS, Cancer Basal_SC rose from 0.24 to 0.90 and
regulatory T cells from 0.18 to 0.68; for MuSiC, cDC2 dendritic cells rose from −0.11 to 0.49. NNLS's
per-tumour r more than doubled (0.23 → 0.56), so composition-level checks are the most optimistically biased.
The pattern fits leakage acting through what each method learns from the reference cells: the marker
genes NNLS selects, the genes MuSiC up-weights, the signature CIBERSORTx builds, and the reference
profiles BayesPrism uses as its prior. MuSiC's unweighted fit, which uses every gene equally, showed
no gain.

### 4.3 The methods give different METABRIC compositions (Aim 2)

The methods disagreed not only on individual states but on whole lineages (Table 4, Figure 4a).
CIBERSORTx assigned about a quarter of each tumour to T cells and a tenth to cancer cells, whereas the
least-squares methods assigned 40–48% to cancer cells and almost nothing to T cells. On pseudo-bulk,
CIBERSORTx *under*-estimated T cells, so its high METABRIC T-cell share most likely reflects the
microarray–single-cell platform difference, or S-mode's correction of it, rather than accuracy.
CIBERSORTx's composition was also the closest to the atlas's own, which fits S-mode pulling the bulk
towards the reference's make-up. Single-cell dissociation over-samples immune cells, however, so the
atlas's 33% T cells is itself unlikely to describe a bulk tumour, and without ground truth we cannot
say which method is closer.

**Table 4.** Mean METABRIC fraction per lineage (sum of states), comparison arm. The last column is
the atlas's own mean composition over its 26 tumours, for context; it is not ground truth for METABRIC.

| Lineage | NNLS | MuSiC | CIBERSORTx | BayesPrism | *scRNA atlas* |
|---|---|---|---|---|---|
| Cancer (4 subtype states) | 0.41 | 0.48 | **0.11** | 0.29 | *0.20* |
| Cycling | 0.00 | 0.09 | 0.13 | 0.22 | *0.07* |
| T/NK cells | 0.01 | 0.01 | **0.26** | 0.04 | *0.33* |
| Myeloid | 0.18 | 0.05 | 0.15 | 0.04 | *0.10* |
| CAFs | 0.21 | 0.15 | 0.12 | 0.12 | *0.07* |
| Endothelial | 0.11 | 0.17 | 0.09 | 0.11 | *0.08* |
| Normal epithelial | 0.02 | 0.02 | 0.05 | 0.10 | *0.03* |
| PVL | 0.07 | 0.02 | 0.04 | 0.06 | *0.07* |
| B cells + plasmablasts | 0.00 | 0.00 | 0.05 | 0.04 | *0.06* |

These compositions also show how far METABRIC lies from our test mixtures. The mixtures are rich in
T cells (33% of cells) because they come from dissociated tumours, and the patients behind them are
38% triple-negative, against 16% in METABRIC (42% vs 71% ER-positive). NNLS and MuSiC placed 90–95%
of METABRIC tumours below the range of T-cell shares covered by the mixtures, so their METABRIC
estimates lie largely outside the space in which their accuracy was measured. CIBERSORTx and
BayesPrism stayed within the tested range for every lineage (at most 1% of tumours outside).

The least-squares methods agreed closely with each other in overall composition (median per-tumour
r: NNLS vs MuSiC 0.79; MuSiC vs MuSiC all-gene 0.90) but poorly with CIBERSORTx (NNLS 0.13, MuSiC
0.27); BayesPrism was closest to CIBERSORTx (0.61). Per state, across tumours, agreement with
CIBERSORTx was low: the median r over states was 0.06 for MuSiC, 0.15 for NNLS and 0.36 for
BayesPrism. MuSiC and NNLS also returned near-zero fractions for many states, with 22 and 21 states
non-zero in fewer than 20 tumours, against one each for CIBERSORTx and BayesPrism.

Pseudo-bulk accuracy did not predict agreement. Across method–state pairs with usable values, a
method's accuracy for a state was unrelated to its METABRIC agreement with CIBERSORTx (Spearman
ρ = −0.14, n = 108; Figure 4b), and no method showed a positive relation.

![Figure 4](figures/fig4_metabric.png)

**Figure 4.** (a) Mean METABRIC fraction per lineage for each method, with the atlas's composition in
grey. (b) Pseudo-bulk accuracy of each method and state (x) against its METABRIC correlation with
CIBERSORTx (y); dashed lines at r = 0.388 and 0.5.

### 4.4 Why accuracy does not carry over: marker genes behave differently on the array

Average gene levels carried over between platforms reasonably well: mean expression per gene
correlated with Spearman ρ = 0.75 over the 18,094 shared genes and 0.69 over the 2,181 marker genes,
and markers were not especially low on the array (19% in METABRIC's bottom quartile, against 25% of
all genes). How markers co-vary did not carry over. A state's markers moved together across
pseudo-bulk mixtures (median coherence 0.30) but barely across METABRIC tumours (0.02).

The few states whose markers stayed coherent on the array were the ones on which the methods agreed
(Figure 5). These included Cycling (coherence 0.56), myCAF s5 (0.36), IFIT1 T cells (0.21), CXCL10
macrophages (0.18) and iCAF s1 (0.14). Across 45 states, coherence on METABRIC tracked agreement
between methods (ρ = 0.58, p = 3 × 10⁻⁵), including agreement with CIBERSORTx for BayesPrism (0.57)
and MuSiC (0.54). Pseudo-bulk accuracy instead followed coherence within pseudo-bulk (ρ = 0.42,
p = 0.005) and not coherence on METABRIC (ρ = 0.12, p = 0.45). Low expression on the array did not
explain agreement (ρ = −0.13).

Accuracy on pseudo-bulk is therefore governed by how markers behave in single-cell-derived data, and
agreement on METABRIC by how they behave on the microarray, and the two are largely unrelated. This
explains why pseudo-bulk accuracy did not predict METABRIC agreement. One caveat is that a state's
coherence on METABRIC also depends on how much that state truly varies between tumours, which we
cannot separate from the platform effect; the pseudo-bulk mixtures vary by design.

![Figure 5](figures/fig6_coherence.png)

**Figure 5.** For each state, the coherence of its marker genes across METABRIC tumours (x) against
the median agreement between methods on METABRIC (y), coloured by lineage.

### 4.5 Ecotypes keep a survival signal but change membership (Aim 4)

Every run's k = 9 partition was internally stable (1 − PAC 0.85–0.92), so the differences below lie
between methods rather than within one. MuSiC and NNLS were clustered on fewer states (28–40), since
states that are zero in every tumour cannot be z-scored.

Re-sampling the reference cells alone already changed ecotype membership substantially (Table 5,
Figure 6). CIBERSORTx with the comparison-arm reference reached ARI 0.47 against the reproduction,
moving about a third of tumours to a different ecotype. The other methods were even less stable across
the two references (ARI 0.30 for MuSiC, 0.34 for MuSiC all-gene and 0.16 for NNLS). Changing the method
lowered agreement further: BayesPrism reached 0.32, MuSiC 0.21 (0.17 with the reproduction
reference), MuSiC all-gene 0.14 (0.12) and NNLS 0.13 in both arms.

**Table 5.** Agreement with the reproduced ecotypes (reproduction-arm CIBERSORTx). "Matched" is the
share of tumours whose ecotype maps to the same reference ecotype after one-to-one matching.

| Run | ARI | Matched | Basal E5, Jaccard | HER2 E7, Jaccard |
|---|---|---|---|---|
| CIBERSORTx, comparison reference | **0.47** | **68%** | 0.79 | 0.62 |
| BayesPrism | 0.32 | 60% | **0.81** | 0.48 |
| MuSiC | 0.21 | 44% | 0.43 | 0.53 |
| MuSiC, all genes | 0.14 | 36% | – | – |
| NNLS | 0.13 | 33% | 0.13 | 0.39 |
| MuSiC (reproduction reference) | 0.17 | 40% | – | – |
| NNLS (reproduction reference) | 0.13 | 36% | – | – |

![Figure 6](figures/fig5_ari.png)

**Figure 6.** Adjusted Rand index between the ecotype partitions of every run.

The basal/proliferative ecotype was the most robust, with Jaccard 0.79–0.81 for both CIBERSORTx
references and for BayesPrism. MuSiC recovered it only partly and NNLS lost it: NNLS's best-matching
group had a 5-year OS of 0.79 instead of 0.63. The HER2 ecotype was recovered moderately by every
method (Jaccard 0.39–0.62) and its matched group kept its poor 5-year OS (0.57–0.65). Most other
ecotypes fell below Jaccard 0.5 outside CIBERSORTx.

Every run's ecotypes nevertheless separated survival, with OS log-rank p from 4 × 10⁻⁴ (NNLS) to
2 × 10⁻⁹ (reproduction) and 5-year DSS p as low as 10⁻²⁹ (BayesPrism). The separation was weakest for
NNLS and MuSiC all-gene in the comparison arm (OS χ² 28–34, against 45–52 for CIBERSORTx, MuSiC and
BayesPrism and 56.5 for the reproduction), and for MuSiC (36.0) and MuSiC all-gene (33.4) in the
reproduction arm, where NNLS reached 43.5. After adjusting for age and ER status, the number of
ecotypes with a significant hazard ratio ranged from 1 to 6 of 8 across runs, so which ecotypes carry
independent prognostic information depends on the method.

## 5. Discussion

From our analysis, our main findings are that the survival association of the ecotypes is a property of the tumours, but
most of the ecotype membership is a property of the method. Every method's ecotypes separated overall
and disease-specific survival, yet only the basal/proliferative and HER2-enriched poor-prognosis
ecotypes were recovered across methods. These two are driven by strong cancer-cell programmes that
every method detects, and they largely track PAM50 subtype; the basal ecotype loses significance once
ER status is accounted for. The immune and stromal ecotypes depend on rare or closely related states,
which is where the methods disagree most, on pseudo-bulk and on METABRIC alike. Membership is fragile
even within one method: re-sampling CIBERSORTx's reference cells alone gave ARI 0.47, a noise floor
that every other method fell below.

The paper's accuracy check was optimistic. Held out, CIBERSORTx lost about 0.15 in median r, and on
identical tumours, putting the test tumour in the reference raised it from 0.49 to 0.59, so leakage
accounts for most of the gap. The same leakage inflated every method that learns genes or profiles
from the reference. Accuracy checks for deconvolution should hold the test patients out of the
reference.

Platform effects, more than accuracy, shape what each method reports on METABRIC. CIBERSORTx's high
T-cell share despite under-estimating T cells on pseudo-bulk, and its closeness to the atlas's own
composition, point to S-mode correction pulling estimates towards the reference. The marker analysis
gives a mechanism: on the microarray, most fine cell states no longer leave a coherent marker signal,
the methods agree only on the states that still do, and pseudo-bulk accuracy, which depends on marker
behaviour in single-cell-derived data, says little about these states.

Our study has several limitations. The single atlas has only 26 patients, so rare states rely on one
or two donors. The pseudo-bulk mixtures come from the same platform as the reference and from a
patient set with more triple-negative tumours and more T cells than METABRIC, so accuracy on METABRIC
is likely lower than on pseudo-bulk and may rank the methods differently. Only CIBERSORTx corrects
explicitly for the platform difference. BayesPrism estimates mRNA fractions (via UMI fractions) and the others cell
fractions; we scored each against the matching truth, but its lead narrows when all methods are
scored against cell fractions. Finally, we analysed 1,980 rather than 1,985 tumours, and cBioPortal
does not mark the discovery/validation split Wu used.

These results suggest that ecotype analyses should be reported with more than one deconvolution
method or as a consensus, or restricted to states that are estimated reliably and agree across
methods, as Wu's DWLS check partly did. Survival associations alone are not evidence that the
underlying cell-state composition has been estimated correctly.

## 6. Reproducibility and contributions

All code, settings and summary outputs are at github.com/katbren/CPSC545-Final-Project. A shared
`config.R` holds every setting, and all methods except CIBERSORTx run in one container built from a
pinned `environment.yml` (MuSiC commit f21fe67, BayesPrism commit 1905205, HGNChelper 0.8.16). Seeds
are fixed, and md5 checksums confirm that the downloaded data and the patient folds are identical on
both of our clusters. Steven Chen prepared METABRIC, ran CIBERSORTx and BayesPrism, and performed the
ecotype and survival analyses. Brennan Katsube built the single-cell reference and the pseudo-bulk
simulator, ran MuSiC and NNLS, and wrote the accuracy scoring. Both group members equally contributed to
the writing and editing of the project presentation and the final report.

## References

- Avila Cobos F, Alquicira-Hernandez J, Powell JE, Mestdagh P, De Preter K. Benchmarking of cell type deconvolution pipelines for transcriptomics data. *Nat Commun* 11, 5650 (2020).
- Chu T, Wang Z, Pe'er D, Danko CG. Cell type and gene expression deconvolution with BayesPrism enables Bayesian integrative analysis across bulk and single-cell RNA sequencing in oncology. *Nat Cancer* 3, 505–517 (2022).
- Curtis C et al. The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups. *Nature* 486, 346–352 (2012).
- Gu Z, Schlesner M, Hübschmann D. cola: an R/Bioconductor package for consensus partitioning through a general framework. *Nucleic Acids Res* 49, e15 (2021).
- Hornik K. A CLUE for CLUster Ensembles. *J Stat Softw* 14(12) (2005).
- Hornik K, Feinerer I, Kober M, Buchta C. Spherical k-means clustering. *J Stat Softw* 50(10), 1–22 (2012).
- Hu M, Chikina M. Heterogeneous pseudobulk simulation enables realistic benchmarking of cell-type deconvolution methods. *Genome Biol* 25, 169 (2024).
- Hubert L, Arabie P. Comparing partitions. *J Classif* 2, 193–218 (1985).
- Newman AM et al. Determining cell type abundance and expression from bulk tissues with digital cytometry. *Nat Biotechnol* 37, 773–782 (2019).
- Oh S et al. HGNChelper: identification and correction of invalid gene symbols for human and mouse. *F1000Research* 9, 1493 (2020).
- Tsoucas D et al. Accurate estimation of cell-type composition from gene expression data. *Nat Commun* 10, 2975 (2019).
- Wang X, Park J, Susztak K, Zhang NR, Li M. Bulk tissue cell type deconvolution with multi-subject single-cell expression reference. *Nat Commun* 10, 380 (2019).
- Wu SZ et al. A single-cell and spatially resolved atlas of human breast cancers. *Nat Genet* 53, 1334–1347 (2021).
