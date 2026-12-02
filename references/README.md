# References used, and where each formula comes from

At most two papers per topic. The report and the slides cite exactly these 12 papers, plus the Intel Berkeley Lab data set (Madden 2004, a web page, not a paper).

## Papers in this folder

| Topic | Paper | What we took from it |
|---|---|---|
| Evaluation | G. Kataria, D. Sequeira, A. Yardi, "Sequential change point detection for PSK modulation switching," arXiv:2610.14208, 2026 | The scoring used everywhere: PFA = P(T ≤ ν), ADD = E[T − ν \| T > ν], thresholds from the pre-change running maximum, ADD-vs-PFA and ADD-vs-SNR plots |
| Single sensor | M. Basseville, I. V. Nikiforov, *Detection of Abrupt Changes: Theory and Application*, Prentice Hall, 1993 | CUSUM recursion W_t = max(0, W_{t−1} + ℓ_t) with the Gaussian log-likelihood ratio ℓ_t = δx_t − δ²/2; Shewhart, filtered-derivative and EWMA charts; variance-change log-likelihood ratio (Part 9); multivariate variance and χ² (Hotelling) tests (Part 7); CUSUM change-time estimate (last reset) and maximum-likelihood size estimate (Part 12) |
| Single sensor | D. Siegmund, E. S. Venkatraman, "Using the generalized likelihood ratio statistic for sequential detection of a change-point," *Ann. Stat.* 23(1), 1995 | GLR statistic max_k (S_t − S_k)² / 2(t − k) for an unknown fault size (Part 3) |
| Theory, survey | L. Xie, S. Zou, Y. Xie, V. V. Veeravalli, "Sequential (quickest) change detection: classical results and new directions," *IEEE JSAIT* 2(2), 2021 | Overview of CUSUM, its optimality, the first-order delay ≈ log(ARL₀)/D, and the max rule over many sensors |
| Theory, survey | G. V. Moustakides, "Optimal stopping times for detecting changes in distributions," *Ann. Stat.* 14(4), 1986 | Why CUSUM is the reference detector (exact optimality) |
| Many sensors | Y. Xie, D. Siegmund, "Sequential multi-sensor change-point detection," *Ann. Stat.* 41(2), 2013 | Mixture rule Σ_i log(1 − p₀ + p₀ e^{W_i}) (Part 5) |
| Kernel methods | T. Flynn, S. Yoo, "Change detection with the kernel cumulative sum algorithm," *Proc. IEEE CDC*, 2019 | Kernel CUSUM on block MMD² (Part 6), applied to whole sensor vectors in Part 7 |
| No noise model | V. Vovk et al., "Retrain or not retrain: conformal test martingales for change-point detection," arXiv:2102.10439, 2021 | Conformal p-value p_t = (1 + #{reference scores ≥ s_t}) / (n + 1) and betting e-values (Part 11) |
| No noise model | J. Shin, A. Ramdas, A. Rinaldo, "E-detectors: a nonparametric framework for sequential change detection," arXiv:2203.03532, 2023 | e-detector R_t = (1 + R_{t−1}) e_t and the guarantee ARL₀ ≥ γ for any noise (Part 11) |
| False discoveries | R. Wang, A. Ramdas, "False discovery rate control with e-values," *J. R. Stat. Soc. B* 84(3), 2022 | e-BH rule: flag the top k̂ sensors, k̂ = max{k : E_(k) ≥ N/(αk)} (Section 11.3) |
| False discoveries | S. Dandapanthula, A. Ramdas, "Multiple testing in multi-stream sequential change detection," arXiv:2501.04130, 2025 | Sequential version of the many-stream false-discovery problem (Section 11.3) |
| Calibration (Part 10 extension) | J. M. Barceló-Ordinas et al., "Self-calibration methods for uncontrolled environments in sensor networks: a reference survey," *Ad Hoc Networks* 88, 2019 | Background for remote recalibration (Section 10.2, an extension beyond the brief) |

## Formula → source, by part

| Part | Formula or method | Source |
|---|---|---|
| All | PFA, ADD, threshold sweep, ROC plots | Kataria et al. 2026 |
| 1 | CUSUM recursion and Gaussian LLR; optimality | Basseville & Nikiforov 1993; Moustakides 1986 |
| 1 | Threshold for a target ARL₀ (Siegmund's approximation, b' = b + 1.166) | Basseville & Nikiforov 1993 |
| 2 | Shewhart, EWMA, filtered derivative | Basseville & Nikiforov 1993 |
| 3 | GLR statistic | Siegmund & Venkatraman 1995 |
| 4–5 | Max rule, sum rule, mixture rule | Xie et al. 2021; Xie & Siegmund 2013 |
| 6, 7 | Block MMD² and kernel CUSUM (one sensor; whole vectors) | Flynn & Yoo 2019 |
| 7 | Correlation-break test, residual-variance detector on vectors | **Ours**, built from Parts 6, 8 and 9 |
| 7, 13.7 | Multivariate variance CUSUM (Gaussian LLR on whitened vectors); Hotelling T² (χ²) of block means | Basseville & Nikiforov 1993 |
| 8 | Neighbour residual with weights summing to 1 | **Ours** (derivation in the report appendix); comparing with neighbours: Barceló-Ordinas et al. 2019 |
| 9 | Variance-change LLR; detection with isolation | Basseville & Nikiforov 1993. The detector bank, the BIC type rule and its use here are ours |
| 10 (extension) | Self-healing; remote recalibration (â = slope / κ) | **Ours**; background: Barceló-Ordinas et al. 2019 |
| 11 | Conformal p-value, e-value, e-detector; e-BH | Vovk et al. 2021; Shin et al. 2023; Wang & Ramdas 2022. Using e-BH on review windows is ours |
| 12 | Size estimate = mean after the CUSUM's last reset | Basseville & Nikiforov 1993 |
| 13 | Intel Berkeley Lab data | Madden 2004, http://db.csail.mit.edu/labdata/labdata.html |
| 13.6–13.7 | All methods on real data with injected faults | **Ours** (test design); data: Madden 2004 |

Part numbers follow the slide order (Part 7 is at the end of Notebook 2). The report copy submitted on 2 December 2026 used an earlier numbering: its Parts 7, 8, 9, 10 and 11 are Parts 8, 9, 10, 11 and 7 here.

## Note on sharing

These PDFs are the publishers' or authors' files and are kept here for the team and the evaluators. Before pushing this folder to a public GitHub repository, check that each paper may be redistributed; otherwise keep only this README in the public repository.
