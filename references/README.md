# References used, and where each formula comes from

At most two papers per topic, chosen from the papers the report cites. The numbers in brackets are the report's reference numbers. Papers the report cites but that are not included here (paywalled or books) are listed at the end.

## Papers in this folder

| Topic | Paper | What we took from it |
|---|---|---|
| Evaluation | G. Kataria, D. Sequeira, A. Yardi, "Sequential change point detection for PSK modulation switching," arXiv:2610.14208, 2026 | The scoring used everywhere: PFA = P(T ≤ ν), ADD = E[T − ν \| T > ν], thresholds from the pre-change running maximum, ADD-vs-PFA and ADD-vs-SNR plots |
| Single sensor | M. Basseville, I. V. Nikiforov, *Detection of Abrupt Changes: Theory and Application*, Prentice Hall, 1993 | CUSUM recursion W_t = max(0, W_{t−1} + ℓ_t) with the Gaussian log-likelihood ratio ℓ_t = δx_t − δ²/2; Shewhart, filtered-derivative and EWMA charts; variance-change log-likelihood ratio (Part 8); CUSUM change-time estimate (last reset) and maximum-likelihood size estimate (Part 12) |
| Single sensor | D. Siegmund, E. S. Venkatraman, "Using the generalized likelihood ratio statistic for sequential detection of a change-point," *Ann. Stat.* 23(1), 1995 | GLR statistic max_k (S_t − S_k)² / 2(t − k) for an unknown fault size (Part 3) |
| Theory, survey | L. Xie, S. Zou, Y. Xie, V. V. Veeravalli, "Sequential (quickest) change detection: classical results and new directions," *IEEE JSAIT* 2(2), 2021 | Overview of CUSUM, its optimality, the first-order delay ≈ log(ARL₀)/D, and the max rule over many sensors |
| Theory, survey | G. V. Moustakides, "Optimal stopping times for detecting changes in distributions," *Ann. Stat.* 14(4), 1986 | Why CUSUM is the reference detector (exact optimality) |
| Many sensors | Y. Xie, D. Siegmund, "Sequential multi-sensor change-point detection," *Ann. Stat.* 41(2), 2013 | Mixture rule Σ_i log(1 − p₀ + p₀ e^{W_i}) (Part 5) |
| Kernel methods | T. Flynn, S. Yoo, "Change detection with the kernel cumulative sum algorithm," *Proc. IEEE CDC*, 2019 | Kernel CUSUM on block MMD² (Part 6), applied to whole sensor vectors in Part 11 |
| No noise model | V. Vovk et al., "Retrain or not retrain: conformal test martingales for change-point detection," arXiv:2102.10439, 2021 | Conformal p-value p_t = (1 + #{reference scores ≥ s_t}) / (n + 1) and betting e-values (Part 10) |
| No noise model | J. Shin, A. Ramdas, A. Rinaldo, "E-detectors: a nonparametric framework for sequential change detection," arXiv:2203.03532, 2023 | e-detector R_t = (1 + R_{t−1}) e_t and the guarantee ARL₀ ≥ γ for any noise (Part 10) |
| False discoveries | R. Wang, A. Ramdas, "False discovery rate control with e-values," *J. R. Stat. Soc. B* 84(3), 2022 | e-BH rule: flag the top k̂ sensors, k̂ = max{k : E_(k) ≥ N/(αk)} (Section 10.3) |
| False discoveries | S. Dandapanthula, A. Ramdas, "Multiple testing in multi-stream sequential change detection," arXiv:2501.04130, 2025 | Sequential version of the many-stream false-discovery problem (Section 10.3) |
| Calibration (Part 9 extension) | J. M. Barceló-Ordinas et al., "Self-calibration methods for uncontrolled environments in sensor networks: a reference survey," *Ad Hoc Networks* 88, 2019 | Background for remote recalibration (Section 9.2, an extension beyond the brief) |

## Formula → source, by part

| Part | Formula or method | Source |
|---|---|---|
| All | PFA, ADD, threshold sweep, ROC plots | Kataria et al. 2026 |
| 1 | CUSUM recursion and Gaussian LLR | Page 1954; Basseville & Nikiforov 1993 |
| 1 | Threshold for a target ARL₀ (Siegmund's approximation, b' = b + 1.166) | Siegmund 1985 (book, not included) |
| 2 | Shewhart, EWMA, filtered derivative | Shewhart 1931; Roberts 1959; Basseville & Nikiforov 1993 |
| 3 | GLR statistic | Siegmund & Venkatraman 1995 |
| 4–5 | Max rule, sum rule, mixture rule | Xie et al. 2021; Mei 2010 (not included); Xie & Siegmund 2013 |
| 6, 11 | Block MMD² and kernel CUSUM | Flynn & Yoo 2019; Gretton et al. 2012 (not included) |
| 7 | Neighbour residual with weights summing to 1 | **Ours** (derivation in the report appendix); the idea of checking against neighbours: Krishnamachari & Iyengar 2004 (not included) |
| 8 | Variance-change LLR; BIC model choice | Basseville & Nikiforov 1993; Schwarz 1978 (not included). The detector bank and the type rule are ours |
| 9 (extension) | Self-healing; remote recalibration (â = slope / κ) | **Ours**; background: Balzano & Nowak 2007 (not included), Barceló-Ordinas et al. 2019 |
| 10 | Conformal p-value, e-value, e-detector; e-BH | Vovk et al. 2021; Shin et al. 2023; Wang & Ramdas 2022. Using e-BH on review windows is ours |
| 11 | Correlation-break test, residual-variance detector on vectors | **Ours**, built from Parts 6–8 |
| 11, 13.7 | Multivariate variance CUSUM (Gaussian LLR on whitened vectors); Hotelling T² of block means | Basseville & Nikiforov 1993; Hotelling 1931 (not included) |
| 13.6–13.7 | All methods on real data with injected faults | **Ours** (test design); data: Madden 2004 |
| 12 | Size estimate = mean after the CUSUM's last reset | Basseville & Nikiforov 1993 |
| 13 | Intel Berkeley Lab data | Madden 2004, http://db.csail.mit.edu/labdata/labdata.html |

## Cited in the report but not included here

Page 1954; Lorden 1971; Hotelling 1931; Siegmund 1985 (book); Shewhart 1931 (book); Roberts 1959; Lucas & Saccucci 1990; Lai 1998; Mei 2010; Gretton et al. 2012; Ni et al. 2009; Sharma et al. 2010; Krishnamachari & Iyengar 2004; Nikiforov 1995; Schwarz 1978; Chen, Zhang & Poor 2020; Balzano & Nowak 2007; Bychkovskiy et al. 2003; Madden 2004 (data set). Full entries are in the report's reference list.

## Note on sharing

These PDFs are the publishers' or authors' files and are kept here for the team and the evaluators. Before pushing this folder to a public GitHub repository, check that each paper may be redistributed; otherwise keep only this README in the public repository.
