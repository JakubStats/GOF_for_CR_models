# Errata and updates

This file lists corrections to the Supporting Information (and the code) of:

Stoklosa, J., Laitly, B. and Lafaye de Micheaux, P. (2026). Residual diagnostics for assessing closed population capture--recapture models. *Methods in Ecology and Evolution*, 17, 2277--2284. https://doi.org/10.1111/2041-210x.70352

None of these items changes the methodology, the residual diagnostics, or the conclusions of the main article. A corrected Supporting Information file is provided with this release (changes are marked in colour in the `.tex` source).

## Corrections that affect interpretation

1. **Closure tests (Web Appendices B2 and C1--C4).** Results were described as Stanley--Burnham tests, but `secr::closure.test()` with default settings computes the test of Otis et al. (1978). The Stanley--Burnham test requires `SB = TRUE`. The reported values (for example z = -12.83 for the dipper data) are Otis test results. The example scripts now use `SB = TRUE`, and both tests are printed. Results (Otis test; Stanley--Burnham overall test Xc):

   | Data | Otis p | Stanley--Burnham Xc |
   |---|---|---|
   | Possum | 0.53 | chi-square(6) = 21.56, p = 0.001 |
   | Deer mice | 0.78 | chi-square(7) = 11.67, p = 0.11 |
   | Taxi | 0.46 | chi-square(16) = 24.24, p = 0.08 |
   | Dipper | < 0.00001 (z = -12.83) | chi-square(10) = 353.32, p < 0.00001 |

   The possum data are therefore not supported by the Stanley--Burnham test, although that test can also reject closure under individual heterogeneity or behavioural response; closure was assumed there, as in earlier analyses. For the dipper data the z statistic is -12.83 (not -12.82).

2. **Partial likelihood population size for models with occasion effects (Web Appendix A; Web Appendices D1, D4, D5).**
   - Under the partial likelihood, the capture probability on the first occasion is not identifiable from recaptures. Horvitz--Thompson estimates of N are valid for M_h and for M_bh with the Markov behavioural response. For M_t, M_th, M_tb and M_tbh the code sets the first-occasion probability equal to that of the second occasion, so the estimates are indicative only and are biased when these differ. In Scenarios 4 and 5 the first-occasion effect is smaller than the second, which explains the downward bias (about 4--12%) in Web Tables 5 and 6.
   - The identifiability constraint for the time effects is alpha_2 = 0 (not alpha_1 = 0), and alpha_1 is not estimated.

3. **Web Appendix D1.** The text states the bias of the misspecified model was smaller when the covariate was binary. Web Tables 1 and 2 show it was larger. The statement that the correctly specified model was "nearly unbiased" should read "close to unbiased for N = 400, and within about 7% of N for N = 50". Consistency of the PL estimator holds for M_h-type models (and M_bh with the Markov response).

4. **Web Appendix D6.** The conditional likelihood GLMM did not "substantially improve" population size estimates: relative bias was about +8.5%, +7.0% and +2.8% at N = 250, 500 and 1000. These results came from `TMB_Mh_RE.cpp`, in which the random-effect prior standard deviation (0.5) was inconsistent with the denominator integral, which tends to overstate N. The updated code (`cpp/TMB_Mh_eps_sparse.cpp`) corrects this. A rerun with the updated code for N = 250 and tau = 10 (50 replicates only) gave a median relative bias of -2.1% for the CL-GLMM (mean N-hat 250.5), against +8.5% originally; PL-GLM and PL-GLMM were -15.5% and -10.1%. The other values of N were not rerun, and the published tables were not regenerated.

5. **Real-data examples (Web Appendices C1--C4).** Several statements overstated what the diagnostics show:
   - C1: the Mbh GAM "successfully accounted for" the effects, and the Mtbh dispersion result is marginal (p = 0.038, D = 43), so overparameterisation is speculative.
   - C2: the KS, dispersion and outlier tests were not significant, while the combined adjusted quantile test was significant for all three models. The statement that the Mbh model had the "most consistent diagnostic performance" is not supported (D = 38).
   - C3: the reported M_t standard error (4.64) was a typographical error; the correct value is 14.65. The earlier M_th standard error (27.58) omitted the sampling variance of the Horvitz--Thompson estimator. With the updated code, N-hat for M_th is 395.19 (SE 30.30), and for M_t is 369.07 (SE 14.65).
   - C4: the outlier tests were not significant for the dipper data.

6. **Web Appendix B (guidance).** The "soft" lower bound of tau >= 5 is not supported by the simulations (tau = 7 and 15 only). The statement about boundary effects on Type I error was not investigated.

## Minor corrections

- Web Table 4: one row sums to 114% (24% + 90%); the correct value is being checked.
- Web Table 5: 0.404 should be 0.40 (decimal places).
- Web Table 6: 19.15 should be -19.15 (sign).
- Web Tables 3 and 5: "(well-spec.)" should read "(flexible)" for consistency.
- Web Figure 2: the caption refers to panels (a) and (b); these are panels (c) and (d).
- Web Appendix D introduction: the range "D1--D7" should be "D6--D7", and the cross-reference for the scenario descriptions should point to Web Appendix D.

## Code notes (not changed in the results of the paper)

- Example 3 (taxi, M_th) and Scenario 6 now use the newer conditional likelihood models (`cpp/TMB_eps_sparse.cpp`, `cpp/TMB_Mh_eps_sparse.cpp`, helpers in `CR_GOF_CL_helpers.R`). The standard errors now include the sampling variance. Results differ from those published (see items 4 and 5 above).
- Example 1 and Scenarios 3--5 build the Horvitz--Thompson prediction grid from `unique(pl_data$ID)`, which omits individuals first captured on the last occasion, so N-hat is slightly low. In Example 1 the variance calculation also assumes consecutive rows per individual. These were left unchanged so that published results can be reproduced.
- The R Markdown document now defines `seed` in its YAML header.
