# Slide updates from the current results (Dec 4)

For Brennan's deck "CPSC545 Final Project" (16 slides). All numbers are from the comparison arm unless the slide says otherwise. Pseudo-bulk scores and METABRIC agreement were rescored on Dec 4 with all five methods (NNLS, MuSiC, MuSiC all-gene, CIBERSORTx, BayesPrism).

## Slide 2 (title) and slide 5 (from cells to ecotypes)
- METABRIC: we deconvolved **1,980 tumours** (the paper reports 1,985). Replace "~1,900".

## Slide 8 (two arms)
- Reference-cells row, reproduction arm: drop "[re-run pending]". The 15% re-run is done, and our METABRIC reference has exactly the same 15,011 cells that CIBERSORTx used.

## Slide 10 (methods and status)
- CIBERSORTx: **Done** (Docker, S-mode, both arms).
- BayesPrism: **Done** (both datasets, comparison arm; scored against UMI fractions).

## Slide 11 (pseudo-bulk accuracy heatmap)
- Figure: `results/comparison/scores/plots/heatmap_r.pdf` (now includes CIBERSORTx and BayesPrism).
- Suggested title: **"BayesPrism tracks the most cell types; NNLS the fewest"**.
- Takeaways (43 testable types):
  - Reliable at r ≥ 0.39 / r ≥ 0.5: BayesPrism 36 / 31, MuSiC 30 / 22, CIBERSORTx 29 / 21, NNLS 10 / 4.
  - BayesPrism is the best method for 27 of the 43 types; CIBERSORTx and MuSiC for 8 each.
  - Well recovered by all four methods (r ≥ 0.5): Myoepithelial, ACKR1 endothelium, EGR1 macrophages.
  - Poorly recovered by all four (r < 0.39): naive B cells, Cancer LumB SC, mature luminal cells.
  - Lineage pattern: mature luminal and B cells are weak for every method. T-cell subsets reach a median r of 0.5–0.7 with MuSiC, CIBERSORTx and BayesPrism, but only 0.19 with NNLS.

## Slide 12 (versus the paper)

| Method and test | Reliable, r ≥ 0.39 | Reliable, r ≥ 0.5 | Median r per type |
|---|---|---|---|
| Paper: CIBERSORTx, in-sample | 32 | – | 0.64 (per type) |
| NNLS, held-out | 10 | 4 | 0.26 |
| MuSiC, held-out | 30 | 22 | 0.55 |
| CIBERSORTx, held-out | 29 | 21 | 0.49 |
| BayesPrism, held-out (UMI truth) | 36 | 31 | 0.64 |

- Takeaway: held-out, CIBERSORTx falls from the paper's median r of 0.64 to 0.49, a drop of about 0.15. BayesPrism reaches the paper's in-sample level even when held out.
- Caveat for the notes: the paper's 32 types came from 46 types, ours from 43 testable types. BayesPrism is scored against UMI fractions.
- The "[per type or per sample?]" note can go: 0.64 is the median per type (Extended Data Fig. 10a). Our per-sample medians are NNLS 0.21, MuSiC 0.51, CIBERSORTx 0.41 and BayesPrism 0.69.

## Slide 13 (METABRIC agreement)
- Figures: `results/comparison/agreement/plots/heatmap_pair_r.pdf` and `link_accuracy_agreement.pdf`. CIBERSORTx is the comparator on the link plot.
- Median per-tumour correlation between methods:
  - Methods that agree closely with each other: NNLS vs MuSiC 0.79, MuSiC vs MuSiC all-gene 0.90.
  - Methods that agree with CIBERSORTx: BayesPrism 0.61, MuSiC 0.27, NNLS 0.13.
  - So the least-squares family and CIBERSORTx give quite different METABRIC compositions, and BayesPrism sits closest to CIBERSORTx.
- Per cell type, the agreement with CIBERSORTx is low for every method: median r across types is 0.06 (MuSiC), 0.15 (NNLS) and 0.36 (BayesPrism).
- Takeaway: pseudo-bulk accuracy does **not** predict METABRIC agreement. The Spearman correlation is −0.14 across 108 method × type points, and none of the methods shows a positive correlation. Types a method gets right on pseudo-bulk are not the ones on which it agrees with CIBERSORTx on METABRIC. This points to the platform mismatch (slide 15) rather than to accuracy.
- Many MuSiC and NNLS types are constant or near-zero on METABRIC: 19 MuSiC types and 18 NNLS types are excluded from the link plot.

## Slide 14 (ecotypes); change "(IN PROGRESS)" to final
- Figure: `results/ecotype_comparison/plots/ari_heatmap.pdf`, or the table below.
- Reproduction first, as one line or a small inset. Our CIBERSORTx reproduction gives 9 ecotypes. cola's own suggested k was also 9, and the ecotypes have 152–266 tumours each (Wu: 160–269).
  - Our E5: Basal_SC + luminal progenitors + Cycling, n = 205, worst survival. This matches **Wu's E3** (n = 205).
  - Our E7: HER2_SC, poor survival. This matches **Wu's E7**.
  - Our E2: CD4/CD8 T cells + macrophages. This is likely **Wu's E4**, the immune ecotype.
  - Survival differs between ecotypes: OS log-rank p = 2 × 10⁻⁹.
- ARI with the reproduced ecotypes, and the share of tumours in the matched ecotype:

| Run | ARI | Tumours in matched ecotype |
|---|---|---|
| CIBERSORTx, comparison reference (only the reference cells changed) | 0.47 | 68% |
| BayesPrism | 0.32 | 60% |
| MuSiC | 0.21 | 44% |
| NNLS | 0.13 | 33% |

- Ecotypes recovered across methods (Jaccard overlap with the matched ecotype):
  - The basal poor-survival ecotype is recovered by CIBERSORTx (0.79) and BayesPrism (0.81), partly by MuSiC (0.43), and lost by NNLS (0.13). NNLS's matched group has a 5-year OS of 0.79 instead of 0.63.
  - The HER2 poor-survival ecotype is recovered moderately by every method (0.39–0.62), and its poor survival is kept.
  - The other ecotypes mostly fall to a Jaccard below 0.5 outside CIBERSORTx.
- Survival kept? **Yes, as a whole**: every method's ecotypes separate OS and DSS (log-rank p from 4 × 10⁻⁴ to 10⁻²⁹). **Partly, ecotype by ecotype**: the specific tumour groups change.
- Notes line: changing only the reference cells (CIBERSORTx 15% vs capped) already moves a third of tumours. Methods change things beyond that baseline.
- Caveat for the notes: MuSiC and NNLS give constant-zero columns for some types on METABRIC, so they cluster on 28–40 of the 46 types.

## Slide 15 (limitations)
- The platform mismatch now has evidence behind it: the pseudo-bulk accuracy of MuSiC and BayesPrism does not carry over to agreement with CIBERSORTx on METABRIC (slide 13).
- Add a line under "different quantities": clustering inputs differ because some methods give all-zero types on METABRIC.

## Slide 16 (summary)
- So far:
  - Four methods are scored held-out.
  - CIBERSORTx loses about 0.15 in median r compared with the paper's in-sample check.
  - The reproduced ecotypes match Wu's basal, HER2 and immune ecotypes.
  - A one-line finding: "Ecotypes keep their survival signal under every method, but tumour membership changes: ARI 0.13–0.47 against the reproduction."
- Next:
  - Remove "CIBERSORTx once access is approved; BayesPrism full runs".
  - Keep the in-sample check.
  - Optionally add reproduction-arm pseudo-bulk for CIBERSORTx and BayesPrism.
- Closing sentence: "Deconvolution choice changes which tumours fall in which ecotype, but not whether ecotypes predict survival; the basal and HER2 poor-prognosis ecotypes are the most robust."
