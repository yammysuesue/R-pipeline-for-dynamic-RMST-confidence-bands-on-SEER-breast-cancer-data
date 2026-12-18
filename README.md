# Breast cancer prognosis across follow-up horizons

**First-author study · Yixuan Zeng et al. · SEER · R**

How much longer, on average, did patients in one group survive over a given period? And how did the difference change as the follow-up horizon grew? I used dynamic restricted mean survival time (RMST) curves to examine these questions in women with early breast cancer.

[Dynamic contrasts](#how-to-read-the-curves) · [Survival curves](#survival-by-group) · [Method and code](#method-and-code)

## Study design

The manuscript reports **5,453 women** diagnosed in 2000–2015 with T1–2, N1–3, M0 breast cancer. The event of interest was death from breast cancer. Median follow-up was **6.33 years**. We compared groups using univariable log-rank tests, fixed-horizon RMST tests and dynamic differences in RMST.

## How to read the curves

![Dynamic RMST differences for estrogen receptor status, chemotherapy and radiotherapy](figures/dynamic-rmst-en.png)

*Figure 3 from the study. From left to right, the panels compare estrogen receptor (ER) status, chemotherapy and radiotherapy. The solid line shows the estimated difference, dashed lines show pointwise intervals and shading shows a simultaneous confidence band.*

| Contrast | Difference at 18.92 years | RMST test | What the curve adds |
| --- | ---: | ---: | --- |
| ER positive vs. negative | +2.499 years | p < 0.001 | The estimated difference grows as follow-up lengthens. |
| Chemotherapy vs. none | −0.321 years | p = 0.130 | The band includes zero across the plotted range. |
| Radiotherapy vs. none | +1.627 years | p < 0.001 | The simultaneous band includes zero late in follow-up. |

Values come from Table 1 of the manuscript. The radiotherapy comparison illustrates why the inferential question matters. A test at one prespecified horizon can show a difference even when the band covering the entire curve includes zero at that horizon.

These are **unadjusted observational comparisons**. Treatment selection and group imbalance limit causal interpretation. For radiotherapy, the two groups contained 5,324 and 129 patients.

## Survival by group

![Survival curves for the same three comparisons in the same order](figures/survival-en.png)

*Figure 2 from the study. Black denotes ER positive, chemotherapy or radiotherapy. Gray denotes the corresponding comparison group.*

## Method and code

RMST is the area under a survival curve up to a horizon $t$. The dynamic contrast accumulates the difference between two survival curves as that horizon changes.

$$
\\Delta(t) = \\int_0^t [S_1(u)-S_0(u)]\\,du
$$

The original SEER analysis used R 4.1.2. Its scripts are no longer available. This repository presents the study figures and aggregate results without patient records.

The [supplementary R example](biom12384-sup-0001-suppdatacode/README.txt) accompanies Zhao et al., *On the Restricted Mean Survival Time Curve in Survival Analysis*. It illustrates confidence bands using the Mayo Clinic PBC dataset. To run that separate example from the repository root with the R package `survival` installed:

```r
source("biom12384-sup-0001-suppdatacode/Sample-RMST-code.R", chdir = TRUE)
```

**Study** · Zeng Y, Yu Z, Geng X, et al. *Determination of prognostic factors of breast cancer patients: Application of a dynamic restricted mean survival time curve*. [Author profile](https://scholar.google.com/citations?user=CRzTCHsAAAAJ&hl=en)
