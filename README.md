-------------------------------------------------------------------------------
README: Reproducible R-code for "Residual diagnostics for assessing closed 
population capture-recapture models.” 
-------------------------------------------------------------------------------

Jakub Stoklosa, Bernice Laitly, and Pierre Lafaye de Micheaux. 

Accepted in Methods in Ecology and Evolution.

All real examples and simulation studies are presented in the accompanying supplementary 
materials (Web Appendices C and D).

[![10.5281/zenodo.20621528](https://zenodo.org/badge/1068249756.svg)](https://doi.org/10.5281/zenodo.20621527)

-------------------------------------------------------------------------------
FILES INCLUDED
-------------------------------------------------------------------------------

Main analysis file:
  - CR_GOF_Examples.R

Simulation files:
  - CR_GOF_Simulation_Scenario1.R
  - CR_GOF_Simulation_Scenario2.R
  - CR_GOF_Simulation_Scenario3.R
  - CR_GOF_Simulation_Scenario4.R
  - CR_GOF_Simulation_Scenario5.R
  - CR_GOF_Simulation_Scenario6.R
  - CR_GOF_Simulation_Scenario7.R

Custom functions:
  - CR_GOF_Functions.R (partial likelihood data preparation)
  - CR_GOF_CL_helpers.R (fitting the conditional-likelihood GLMMs with TMB)

Data files:
  - poss2003.RData (Obtained from Stoklosa et al. (2012)). It contains capture histories as well as
    body weight measurements for each capture possum. The number of unique possums captured is D = 43.
    The number of capture occasions is 5. 
  - TaxiM.inp (obtained from the publicly avaiable software MARK: White, G. C. & Burnham, K. P. (1999). 
    Program MARK: survival estimation from populations of marked animals. Bird study, 
    46, S120–S139). It only contains capture histories across 10 capture occasions. The number of unique
    taxi cabs identified (or captured) is D = 283.

Additional C++ files (folder cpp/):
  - TMB_eps_sparse.cpp (M_th GLMM: occasion effects and an individual random effect)
  - TMB_Mh_eps_sparse.cpp (M_h GLMM: covariates and an individual random effect)

-------------------------------------------------------------------------------
REQUIRED R PACKAGES
-------------------------------------------------------------------------------

The following R-packages are required:

  library(DHARMa)
  library(mgcv)
  library(tidyverse)
  library(secr)
  library(VGAM)
  library(TMB)
  library(RMark)
  library(marked)
  library(glmmTMB)
  library(statmod)

If these packages are not installed, they can be installed using:

  install.packages(c(
    "DHARMa", "mgcv", "tidyverse", "secr",
    "VGAM", "TMB", "RMark", "marked", "glmmTMB", "statmod"
  ))

-------------------------------------------------------------------------------
TMB / C++ REQUIREMENTS
-------------------------------------------------------------------------------

Example 3 and Simulation Scenario 6 additionally require the Template Model
Builder (TMB) package and the accompanying C++ files:

  - cpp/TMB_eps_sparse.cpp
  - cpp/TMB_Mh_eps_sparse.cpp

which are compiled by compile_and_load() in CR_GOF_CL_helpers.R. In these models, 
the numerator of the conditional likelihood is integrated over the individual random 
effect by a Laplace approximation and the denominator (the probability of being captured 
at least once) by Gauss--Hermite quadrature (level 10). The standard error of the population 
size estimate includes the sampling variance and the variance due to estimating the 
parameters (Huggins, 1989).

Users must also have a working C++ compiler configured for R to compile the 
TMB models. See:

  https://cran.r-project.org/package=TMB

for installation and setup instructions.

-------------------------------------------------------------------------------
NOTES ON DIFFERENCES FROM THE PUBLISHED RESULTS
-------------------------------------------------------------------------------

1. Conditional-likelihood GLMMs. The published results for Example 3 (M_th) and for
   the CL-GLMM in Simulation Scenario 6 were produced with earlier C++ files
   (TMB_eps_NEW2.cpp and TMB_Mh_RE.cpp; see version v1.2 on Zenodo). In 
   TMB_Mh_RE.cpp the standard deviation of the random-effect prior was 0.5 rather 
   than 1, which is inconsistent with the denominator integral and tends to 
   overstate the population size; and the earlier standard errors did not include 
   the sampling variance of the Horvitz-Thompson estimator. This version uses 
   cpp/TMB_eps_sparse.cpp and cpp/TMB_Mh_eps_sparse.cpp, so results for these two 
   analyses will differ somewhat from the published ones.

2. Partial likelihood population size under occasion effects. For models with
   occasion effects (M_t, M_th, M_tbh), the capture probability on the first 
   occasion is not identifiable from recaptures, and the code sets it equal to that 
   of the second occasion. The partial likelihood estimates of N for these models 
   are therefore indicative only (downward biased in Scenarios 4 and 5).

3. Individuals first captured on the last occasion. In some scripts (Example 1, 
   Scenarios 3-5) the prediction grid for the Horvitz-Thompson sum is built from 
   unique(pl_data$ID), which omits these individuals; using all D captured
   individuals (ID = seq_len(D)) is the correct choice and gives slightly larger 
   estimates. The published numbers use the original code.

4. Closure tests. closure.test() in secr computes only the Otis et al. (1978) test by
   default; the Stanley-Burnham (1999) test requires SB = TRUE. The examples now use 
   SB = TRUE (both tests are printed); the p-values quoted in code comments are 
   from the Otis test.

-------------------------------------------------------------------------------
WORKING DIRECTORY SETUP
-------------------------------------------------------------------------------

To ensure the code runs correctly, place all R scripts, function files,
data files, and C++ files in the same working directory before running
the analyses.

The scripts assume that:

  - CR_GOF_Functions.R
  - poss2003.RData
  - TaxiM.inp
  - CR_GOF_CL_helpers.R

are located in the current working directory, and that the C++ files are in the 
folder cpp/ inside it.

-------------------------------------------------------------------------------
RUNNING THE REAL DATA EXAMPLES
-------------------------------------------------------------------------------

The file:

  CR_GOF_Examples.R

contains the code used to reproduce the real-data analyses presented in the
manuscript and Web Appendix C.

-------------------------------------------------------------------------------
RUNNING THE SIMULATION STUDIES
-------------------------------------------------------------------------------

Simulation scenarios are provided as separate R scripts:

  - CR_GOF_Simulation_Scenario1.R
  ...
  - CR_GOF_Simulation_Scenario7.R

Each file reproduces the corresponding simulation scenario described in
Web Appendix D.

Random seeds (set.seed()) are included in the scripts to facilitate
reproducibility of the reported results.

-------------------------------------------------------------------------------
NOTES
-------------------------------------------------------------------------------

The code was developed and tested in R (version 4.6.0).

Closure tests: closure.test() in the secr package computes only the test of Otis 
et al. (1978) by default. The test of Stanley and Burnham (1999) is computed with 
SB = TRUE, which the real data examples use; both tests are then printed.

The custom functions contained in:

  CR_GOF_Functions.R

which prepares capture-recapture data under the partial likelihood framework. 
For additional details, see Web Appendix B.

-------------------------------------------------------------------------------
CONTACT
-------------------------------------------------------------------------------

For questions regarding the code or methodology, please contact:

  Dr. Jakub Stoklosa (j.stoklosa@unsw.edu.au)
