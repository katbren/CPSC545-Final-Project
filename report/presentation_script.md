# Presentation script (15 minutes)

For the 20-slide deck "CPSC545 Final Project". Skip slide 1, the duplicate title slide. There is one handover, after slide 11.
The timings assume speaking at about 130 words a minute. Slide 4 (scRNA-seq basics) is cut to save time; its key point has moved to slide 5.

| Part | Slides | Target |
|---|---|---|
| Brennan: background and design | 2–11 | ~7:30 |
| Steven: methods, results, wrap-up | 12–20 | ~7:30 |

---

## Brennan

### Slide 2: Title (0:20)
Hi, I'm Brennan, and this is Steven. Our project asks one question: do deconvolution choices change breast cancer ecotypes? We re-tested the ecotypes from Wu et al. 2021 with four different deconvolution methods.

### Slide 3: Background divider (click through)
First, some background.

### Slide 4: scRNA-seq basics (skip)
*Click straight past this slide; its main point is on the next one.*

### Slide 5: The Wu et al. atlas (1:15)
Our starting point is the single-cell atlas from Wu et al. It covers 26 primary breast tumours: 11 ER-positive, 5 HER2-positive and 10 triple-negative.
They profiled about 130,000 cells and labelled them in three tiers. The finest tier has 46 cell types once cycling cells are merged.
They also built SCSubtype, a single-cell version of PAM50 that calls each cancer cell LumA, LumB, HER2-enriched or Basal-like.
The catch with single-cell data is that it is expensive and needs fresh tissue, so cohorts are small: 26 tumours here, against nearly 2,000 bulk tumours in METABRIC.
The counts and metadata are public on GEO, and that is what made this project possible.

### Slide 6: From cells to ecotypes (1:00)
So how did Wu et al. get from 26 tumours to statements about 2,000? They used the atlas as a reference and deconvolved the METABRIC bulk tumours with CIBERSORTx. That gives an estimate of the 46 cell-type fractions in every tumour.
They then ran consensus clustering on those fractions and found nine "ecotypes", groups of tumours with a similar cellular make-up. These ecotypes were linked to subtype and to survival.
The step we vary is the deconvolution, highlighted in red. A small note: the paper reports 1,985 METABRIC tumours, but we could only find 1,980 on cBioPortal.

### Slide 7: What is deconvolution? (1:00)
Deconvolution treats a bulk tumour, b, as a mix of cell types. S is the signature matrix, the average expression of each cell type, taken from the single-cell data. f is the vector of fractions we want.
We solve b ≈ S f, with all fractions non-negative and summing to one. The simplest version is NNLS, plain non-negative least squares.
The methods differ in how they weight genes and how they handle noise and batch effects, and that is exactly why they might give different answers.

### Slide 8: Our aims (1:15)
The paper used CIBERSORTx, with DWLS as a second check. They validated it on 26 pseudo-bulks, one per tumour, but built from the same tumours that were in the reference. That gave a median correlation of about 0.64 across cell types, with 32 types significant.
We ask three questions.
One: how accurate are four methods when the test tumours are held out of the reference?
Two: do the methods agree on the real METABRIC tumours?
Three: do the nine ecotypes, and their links to survival, hold up when the method changes?

### Slide 9: Methods divider (click through)
Here's how we set it up.

### Slide 10: Two arms (1:15)
We ran two arms. The reproduction arm follows the paper as closely as we can: all 46 cell types, and a reference made of 15% of the cells of each type, as the paper did.
The comparison arm puts every method on the same footing. It keeps only cell types seen in at least two reference patients, because MuSiC cannot use a type that appears in only one patient. That leaves 45 types on METABRIC. It also caps the reference at 200 cells per patient per type.
Only the reference rules differ between the arms; everything else is identical.

### Slide 11: Testing on held-out mixtures (1:30)
To measure accuracy fairly, we split the 26 patients into five folds, balanced by subtype. For each fold, we build the reference only from the other folds' patients.
From the test patients, we mix 100 pseudo-bulks per fold. Each has 2,000 cells, its composition is based on a real test tumour, and each cell type is drawn from one donor patient. That gives 500 held-out mixtures where we know the true cell and UMI fractions exactly.
Why not just repeat the paper's check? Their pseudo-bulks reused the reference tumours, so accuracy looks better than it really is. Holding patients out removes that leakage, following Hu and Chikina 2024.
So that's how we test the methods. Steven will show what happened when we ran them.

---

## Steven

### Slide 12: The four methods (1:00)
Thanks, Brennan. We compared four methods. NNLS is the baseline. MuSiC is a weighted least squares that trusts genes that are stable across patients. CIBERSORTx is the paper's method: support-vector regression with batch correction. BayesPrism is a Bayesian model that uses the full single-cell profiles as a prior; it estimates UMI fractions, so we score it against UMI fractions.
For each cell type we take the Pearson correlation between true and estimated fractions. A type counts as reliable at r of at least 0.39, the paper's bar, and we also use a stricter bar of 0.5.

### Slide 13: Results divider (click through)
So, the results.

### Slide 14: Pseudo-bulk accuracy (1:30)
This heatmap shows the correlation for each of the 43 testable cell types (rows) and each method (columns); darker red is better.
BayesPrism tracks the most cell types: 36 of 43 are reliable. MuSiC gets 30, CIBERSORTx 29, and NNLS only 10. BayesPrism is the best method for 27 of the 43 types.
Some types are easy for everyone: myoepithelial cells, ACKR1 endothelium and EGR1 macrophages are recovered well by all four methods.
Others are hard for everyone: naive B cells, LumB cancer cells and mature luminal cells are poor for all four. So the cell type matters as much as the method.

### Slide 15: Versus the paper (1:00)
How optimistic was the paper's check? In-sample, the paper reports a median r of 0.64 for CIBERSORTx. When we hold the test patients out, CIBERSORTx drops to 0.49, a fall of about 0.15.
BayesPrism, on the other hand, reaches 0.64 even when held out. MuSiC sits at 0.55 and NNLS at 0.26.
So the paper's validation overstated CIBERSORTx's accuracy, but a held-out method can still match it.

### Slide 16: Where the methods disagree on real tumours (1:50)
Now METABRIC, where there is no ground truth, so we can only ask whether the methods agree.
They give quite different pictures. CIBERSORTx calls about a quarter of each tumour T cells and only 11% cancer cells; the least-squares methods call about 1% T cells and over 40% cancer cells.
The least-squares methods agree with each other: NNLS and MuSiC have a median per-tumour correlation of 0.79. But they agree poorly with CIBERSORTx, at 0.13 to 0.27. BayesPrism is closest to CIBERSORTx, at 0.61.
On the right, each point is one method for one cell type. The x-axis is how accurate that method was for that type on our held-out mixtures. The y-axis is how well it agrees with CIBERSORTx for that type on METABRIC. We compare against CIBERSORTx because it's the paper's method, the one the ecotypes were built from, so it has no points of its own.
What we hoped to see was points sloping up and to the right: a method that's accurate for a cell type on our mixtures should also agree with CIBERSORTx on that type in real tumours.
What we actually see is a shapeless cloud, with a Spearman correlation of −0.14. Being accurate on our mixtures tells you nothing about agreeing on real tumours.
The most likely reason is the platform. Our mixtures are built from the same single-cell data as the reference, but METABRIC is microarray data, and each method handles that shift differently.

### Slide 17: Can we reproduce the ecotypes with other methods? (1:25)
Finally, the ecotypes. First, our CIBERSORTx reproduction does recover Wu's structure: we find the basal poor-survival ecotype, the HER2 ecotype and the immune ecotype.
This heatmap shows the adjusted Rand index between runs; 1 means identical assignments. Just changing the reference cells for CIBERSORTx gives an ARI of 0.47, and moves about a third of tumours. Swapping the method lowers it further: BayesPrism 0.32, MuSiC 0.21 and NNLS 0.13.
The most robust ecotype is the basal poor-survival one, kept by CIBERSORTx and BayesPrism but lost by NNLS. The HER2 ecotype is recovered moderately by every method.
And every method's ecotypes still separate survival, with log-rank p below 0.001.
So the take-home is: ecotypes predict survival no matter which method you use, but which tumours land in which ecotype depends heavily on the method, and even on which reference cells were sampled. Only the basal and HER2 poor-prognosis ecotypes are robust.

### Slide 18: Limitations (0:45)
The main limitation is the platform mismatch. METABRIC is microarray data and our reference is 10x single-cell data. Only CIBERSORTx corrects for that, which likely explains why accuracy on our mixtures didn't carry over to METABRIC.
We also have only 26 patients, our mixtures are idealised, and there is no ground truth on METABRIC.

### Slide 19: Summary and next steps (1:00)
To sum up: we built a held-out pseudo-bulk framework and ran all four methods on it and on METABRIC.
The paper's in-sample check overstated CIBERSORTx's accuracy by about 0.15 in median r, while BayesPrism matched the paper's level even when held out.
Ecotypes keep their survival signal under every method, but tumour membership changes, with an ARI of 0.13 to 0.47. The basal and HER2 poor-prognosis ecotypes are the most robust.
Next, we'd like to add reproduction-arm pseudo-bulk results for CIBERSORTx and BayesPrism, and run the paper-style in-sample check to measure the optimism directly.

### Slide 20: Thank you (0:10)
Thank you for listening. We're happy to take questions.
