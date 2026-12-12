# Q&A prep: questions you may get

Each question has a short answer you can say out loud, organised by topic. Numbers are from the comparison arm unless stated otherwise. For longer explanations, see `project_review.md`.

---

## A. Motivation and the big picture

**1. Why does this question matter?**
Ecotypes are used to say which tumour ecosystems have better or worse outcomes. They were built from one deconvolution method. If changing the method changes the ecotypes, then claims about specific ecotypes rest on a method choice, not just on biology.

**2. What's an ecotype, in one sentence?**
A group of tumours with a similar mix of cell types, found by clustering the estimated cell-type percentages of the 1,980 METABRIC tumours.

**3. Why not just use single-cell data on METABRIC directly?**
METABRIC only has bulk microarray data; nobody has single cells from those tumours. Single-cell studies are small (26 tumours here), so deconvolution is how you take an atlas to a big cohort with survival data.

**4. What's the one-line answer to your question?**
Ecotypes predict survival under every method, but which tumours fall in which ecotype changes a lot (ARI 0.13–0.47). Only the basal and HER2 ecotypes are robust.

**5. Is this a criticism of Wu et al.?**
No. Their atlas and the ecotype idea hold up: we reproduced their structure and the survival signal. Our point is that the finer details depend on the method, and their accuracy check was optimistic.

---

## B. Data

**6. Why 1,980 tumours and not 1,985?**
cBioPortal has 1,980 tumours with both expression and survival. We couldn't identify the other 5, which is 0.25% of the cohort.

**7. The paper says 130,246 cells. Why do you have about 100,000?**
We used the 100,064 annotated cells in the public GEO object. We haven't confirmed exactly why the paper's number is higher. It doesn't affect the comparison, because every method uses the same cells.

**8. Why 46 cell types?**
The paper's finest labels have 49 states. We merged four cycling states into one "Cycling" type, as the paper did, which gives 46.

**9. Why convert METABRIC to the linear scale?**
Deconvolution assumes expression adds up across cells, and that is only true on the linear scale, not on log2.

**10. Why do all methods use the same gene list?**
So that a difference between methods can't come from them seeing different genes. The list is the 18,094 genes present in both datasets.

---

## C. Study design and rationale

**11. What does "in-sample" mean, and what's wrong with it?**
The paper tested CIBERSORTx on fake tumours built from the same patients used in the reference. The method had already seen those cells, like an exam that reuses practice questions, so accuracy looks too good.

**12. What does "held-out" mean?**
We split the 26 patients into 5 groups. For each group, the reference is built only from the other 4 groups, so the test cells are never in the reference.

**13. Why 5 folds?**
That leaves about 5 test patients and 21 reference patients per fold. More folds leave too few test patients for rare types; fewer folds shrink the reference.

**14. How are the fake tumours (pseudo-bulks) made?**
Each one has 2,000 single cells. Its composition is based on one real test patient, with random variation. All cells of a given type come from one donor patient, which keeps real patient-to-patient differences (following Hu & Chikina 2024). There are 100 per fold, 500 in total.

**15. Why do the pseudo-bulks use only 43 cell types?**
A type can be tested only if a test patient has it *and* at least 2 reference patients have it. Three types live in too few patients to meet both: SIGLEC1 macrophages (1 patient), CD8+ GZMK T cells (2) and FCGR3A monocytes (3).

**16. Why require 2 reference patients, not 1?**
MuSiC needs at least 2 patients per cell type to measure variation between patients. We wanted every method to see the same types.

**17. Why two arms?**
- The **reproduction arm** checks that we can rebuild the paper's result (all 46 types, the paper's 15% reference sample).
- The **comparison arm** puts all four methods on equal footing (types in ≥ 2 patients, up to 200 cells per patient per type).
- As a bonus, comparing CIBERSORTx across the two arms measures how much the reference sample alone changes things.

**18. Why cap the reference at 200 cells per patient instead of 15%?**
A random 15% is dominated by the patients who contributed the most cells. A per-patient cap is fairer across patients and keeps MuSiC and BayesPrism within memory limits.

**19. Why fix k = 9 for every method?**
So that a change in ecotypes reflects the fractions, not a different number of clusters. cola's own suggestion was also 9 for our reproduction.

**20. Did you tune any method's settings to get better results?**
No. CIBERSORTx used the paper's settings; MuSiC and BayesPrism used their documented defaults. The NNLS marker settings were fixed in the config before we looked at any results.

---

## D. The methods

**21. What's the basic idea of deconvolution?**
A bulk tumour's gene activity is treated as a weighted mix of each cell type's typical gene activity. You solve for the weights, which are the cell-type percentages.

**22. How do the four methods differ?**
- **NNLS:** plain least squares on 50 marker genes per type; every gene counts equally.
- **MuSiC:** weighted least squares that trusts genes that are consistent across patients more.
- **CIBERSORTx:** support-vector regression, which is robust to noisy genes, plus a correction for platform differences (S-mode).
- **BayesPrism:** a Bayesian model that uses the full single-cell profiles and adapts the reference to each tumour.

**23. What's "MuSiC all-gene"?**
MuSiC's second output: the same genes with no weighting, i.e. plain least squares. It's a free control showing that the weighting roughly doubles accuracy (0.55 vs 0.29).

**24. How is NNLS different from MuSiC all-gene?**
Both are plain least squares. NNLS uses only 50 hand-picked marker genes per type; MuSiC all-gene uses all genes.

**25. Why is BayesPrism scored against "UMI fractions"?**
It estimates each type's share of the mRNA, not its share of the cells. A big cell with lots of mRNA counts more. Scoring it against cell fractions would mark it wrong for answering a different question.

**26. Why is CIBERSORTx batch correction used on METABRIC but not pseudo-bulk?**
The pseudo-bulks come from the same platform as the reference, so there is nothing to correct. METABRIC is microarray data, a different platform.

**27. Why did you include NNLS if it's so simple?**
It's the baseline. It shows how much the more sophisticated methods actually add.

---

## E. Pseudo-bulk accuracy (slides 14–15)

**28. Why score per cell type rather than per tumour?**
Ecotypes cluster tumours on each type's relative level, so what matters is whether a method ranks tumours correctly for each type. Per-tumour scores are dominated by big types and hide failures on small ones.

**29. Why is the cut-off r ≥ 0.388?**
It's the paper's bar: the correlation that is significant at p < 0.05 with 26 samples. We kept it for comparability and added a stricter r ≥ 0.5.

**30. Why is BayesPrism the most accurate?**
It uses the full single-cell profiles rather than a few hundred genes, which helps separate similar cell states. It also models noise explicitly.

**31. Why are some cell types hard for every method?**
- **Naive B cells** are rare.
- **LumB cancer cells** look very similar to LumA and HER2 cancer cells.
- **Mature luminal cells** overlap with luminal cancer cells.

When types look alike, every method struggles to split them.

**32. Which types are easy, and why?**
Myoepithelial cells, ACKR1 endothelium and EGR1 macrophages. Each has distinctive marker genes that no other type shares.

**33. Is slide 15 comparing pseudo-bulk results?**
Yes, all of it. The paper's 0.64 is from their in-sample pseudo-bulks; our numbers are from our held-out pseudo-bulks. No METABRIC data is involved.

**34. Is the 0.64 → 0.49 drop entirely due to leakage?**
Probably not entirely. The two tests also differ in the number of mixtures (26 vs 500) and of cell types (46 vs 43). Running the paper-style test ourselves is in our next steps.

**35. What does "BayesPrism matches the paper when held out" mean?**
On the harder held-out test, BayesPrism scores 0.64, the same as CIBERSORTx did on the paper's easier test. So the paper's accuracy level is achievable on unseen patients, just not by CIBERSORTx.

**36. Do the results depend on which patients are held out?**
Yes. At most 10 cell types (BayesPrism) stay at r ≥ 0.5 in all 5 folds, so accuracy varies by fold.

---

## F. METABRIC agreement (slide 16)

**37. Why compare methods to each other instead of checking accuracy?**
METABRIC has no answer key: nobody counted its cells. Agreement is the only thing we can measure.

**38. What does "CIBERSORTx calls 26% T cells" mean?**
On average across the 1,980 tumours, CIBERSORTx estimates that 26% of a tumour's cells are T cells. NNLS and MuSiC estimate about 1%.

**39. Which one is right?**
We can't tell. On pseudo-bulk, CIBERSORTx *under*-estimates T cells, so its high METABRIC number probably comes from the platform correction, not from better accuracy. NNLS and MuSiC's 1% is probably too low, because they push weak signals to zero.

**40. Where does r = 0.79 (NNLS vs MuSiC) come from?**
For each tumour, we correlate NNLS's 46 percentages with MuSiC's 46 percentages. That gives 1,980 correlations; the median is 0.79. It means they agree on the overall make-up of a typical tumour.

**41. If NNLS and MuSiC agree at 0.79, are they interchangeable?**
No. Per cell type, meaning whether they rank tumours the same way for one type, they agree only at 0.33. They agree on the rough recipe, not on which tumours have more of each type.

**42. What is the x-axis of the right-hand plot?**
How accurate that method was for that cell type on our held-out pseudo-bulk. Each dot is one method for one cell type.

**43. What is the y-axis?**
How well that method agrees with CIBERSORTx for that cell type across the METABRIC tumours.

**44. Why only CIBERSORTx on the y-axis?**
It's the paper's method: the ecotypes we're testing were built from its numbers. So "agrees with CIBERSORTx" means "would reproduce the paper's inputs". CIBERSORTx has no dots of its own, because it would just be compared with itself.

**45. What did you expect, and what did you see?**
- **Expected:** dots sloping up to the right, i.e. accurate types also agree.
- **Saw:** a shapeless cloud (Spearman −0.14).
- **Meaning:** accuracy on pseudo-bulk doesn't predict agreement on METABRIC.

**46. Why doesn't pseudo-bulk accuracy carry over?**
Most likely the platform. Pseudo-bulk is built from the same single-cell data as the reference; METABRIC is microarray. Each method handles that shift differently, and only CIBERSORTx explicitly corrects for it.

**47. Why do MuSiC and NNLS give so many zeros on METABRIC?**
Least squares with a "no negative numbers" rule pushes weak or look-alike cell types to exactly zero. About 20 types are non-zero in fewer than 20 tumours for these two methods, against 1 for CIBERSORTx and BayesPrism.

---

## G. Ecotypes and survival (slide 17)

**48. How do you know your reproduction matches Wu's ecotypes?**
- cola independently picked k = 9.
- Our basal ecotype has exactly 205 tumours, like Wu's E3.
- We find the same HER2 and immune ecotypes.
- Survival differs strongly between ecotypes (p = 2.3 × 10⁻⁹).

**49. What does ARI mean, intuitively?**
How similar two groupings are, corrected for chance. 1 means identical; 0 means no better than random. It doesn't care about group names.

**50. What does ARI 0.47 mean in practice?**
About two-thirds of tumours (68%) land in the matching ecotype; a third move.

**51. Why is CIBERSORTx vs CIBERSORTx only 0.47?**
The two runs differ only in which reference cells were randomly sampled. Small shifts in the fractions get amplified at the boundaries between ecotypes. This is our noise floor: method differences should be judged against it.

**52. Isn't the disagreement just random clustering noise?**
No. Each method's clustering is stable when repeated 100 times (1 − PAC 0.85–0.92), so the differences come from the methods' fractions.

**53. How do you match "ecotype 3" in one run to another run?**
We pair groups one-to-one by the largest number of shared tumours (Hungarian matching), then measure their overlap (Jaccard). ARI itself doesn't need matching.

**54. Why are the basal and HER2 ecotypes robust?**
They are defined by cancer cells with very strong, distinctive signals that every method picks up. The fragile ecotypes depend on rare or look-alike immune and stromal cells.

**55. Isn't the survival signal just breast cancer subtype?**
Partly. The basal ecotype stops being significant after adjusting for ER status (HR 1.21, p = 0.26). The HER2 ecotype and two others stay significant, so ecotypes add a bit beyond ER, but not much.

**56. If every method's ecotypes predict survival, does membership matter?**
Yes, if you want to say which tumour is in which ecotype, or which cell types drive outcome. After adjusting for age and ER, the number of significant ecotypes ranges from 1 to 6 of 8 depending on the method.

**57. Why do MuSiC and NNLS cluster on fewer cell types?**
Types that are zero in every tumour can't be standardised, so they're dropped. That leaves MuSiC and NNLS with 28–40 of 46 types.

---

## H. Limitations and next steps

**58. What's your biggest limitation?**
The platform mismatch: microarray bulk vs single-cell reference. Our pseudo-bulk test is same-platform, so it overstates how well every method does on METABRIC.

**59. Agreement isn't accuracy, so how do you know any method is right on METABRIC?**
We don't, and we say so. Two methods can agree and both be wrong. That's why we report agreement and accuracy separately.

**60. Are 26 patients enough?**
For common types, yes. For rare types, the reference has only one or two donors, which is why three types aren't testable and why accuracy varies by fold.

**61. What would you do next?**
- Run the paper-style in-sample check ourselves, to measure the optimism directly.
- Add reproduction-arm pseudo-bulk for CIBERSORTx and BayesPrism.
- Build consensus ecotypes across methods.
- Test on bulk data with known composition from a different platform.

**62. What should someone using deconvolution take away?**
- Treat one method's fractions as estimates, not measurements.
- Strong signals (basal and HER2 cancer cells) are robust; fine immune and stromal states are not.
- Check key results with a second method, and validate on held-out patients.

---

## I. Tricky or "gotcha" questions

**63. Couldn't CIBERSORTx just be better on real data, given it has batch correction?**
It's possible, and we can't rule it out without ground truth. But on pseudo-bulk it under-estimates T cells, and on METABRIC it calls far more T cells than any other method. That pattern looks more like a correction artefact than accuracy.

**64. Isn't comparing BayesPrism's UMI fractions with the others' cell fractions unfair?**
On pseudo-bulk, each method is scored against the matching truth, so it's fair there. On METABRIC we compare them directly, which is a listed limitation. Clustering z-scores each type, though, which removes most of the scale difference.

**65. Why didn't you use DWLS, like the paper's second check?**
We chose methods representing different approaches: least squares, weighted least squares, SVR and Bayesian. MuSiC already covers the weighted least-squares family that DWLS belongs to.

**66. Did different package versions affect the results?**
We used cola 2.16.1 against the paper's 1.2.0. The algorithm is the same, and our reproduction recovered k = 9 and the key ecotypes, so the effect looks small.

**67. How do you know your simulator is realistic?**
It follows a published benchmark design (Hu & Chikina 2024): compositions based on real tumours, and each type drawn from one donor. It is still idealised: same platform, no dissociation bias.

**68. Why not let each method pick its own number of ecotypes?**
Then you couldn't tell whether a change comes from the fractions or from a different k. cola's own picks for the other methods ranged from 5 to 10.
