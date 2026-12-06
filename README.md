
<!-- badges: start -->
[![arXiv](https://img.shields.io/badge/arXiv-2603.15884-b31b1b.svg)](https://arxiv.org/abs/2603.15884)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

# DoseOptDesign

A utility score framework for dose optimization studies with binary
efficacy-safety endpoints. Implements sample size determination and
selection-induced bias characterization as described in:


> Gu, X., Xu, C., Xu, L., & Yuan, Y. (2026). A Utility Score Framework for Dose
> Optimization Studies with Binary Efficacy-Safety Endpoints: Sample Size
> Determination and Bias Characterization. *arXiv preprint arXiv:2603.15884*. https://arxiv.org/abs/2603.15884

Section numbers below refer to this paper.

## Citation

If you use this package in your research, please cite:
```bibtex
@misc{gu2026utility,
  title={A Utility Score Framework for Dose Optimization Studies with Binary 
         Efficacy-Safety Endpoints: Sample Size Determination and Bias Characterization},
  author={Gu, Xuemin and Xu, Cong and Xu, Lei and Yuan, Ying},
  year={2026},
  eprint={2603.15884},
  archivePrefix={arXiv},
  primaryClass={stat.ME},
  url={https://arxiv.org/abs/2603.15884}
}
```
## Documentation

- **Function help**: `?calc_sample_size_utility_exact`, `?calc_utility`, `?calc_analytical_bias`
- **Package overview**: `?DoseOptDesign`
- **arXiv manuscript**: https://arxiv.org/abs/2603.15884
- **Reproducing the paper**: the [`paper`](paper) folder holds the base-R
  scripts that produce every table and figure of the paper, with the output of
  a full run. It is not part of the installed package.

## Installation

```r
# From GitHub
# install.packages("remotes")
remotes::install_github("gux9/DoseOptDesign")

# Or from a local copy of the source
install.packages("path/to/DoseOptDesign", repos = NULL, type = "source")
```

## Quick Start

### 1. Utility Scores

The clinical team supplies an efficacy margin `delta`, a safety margin `d` and,
when the value of a response depends on whether the patient also has the
adverse event, an interaction `eta` (Section 2.3). The scores are
u = (1, (1 - eta)/(1 + r), r(1 - eta)/(1 + r), 0) with r = delta/d.

```r
library(DoseOptDesign)

calc_utility(r = 0.10 / 0.15)             # 1.00 0.60 0.40 0.00 (eta = 0)
calc_utility(r = 0.10 / 0.15, eta = 0.2)  # 1.00 0.48 0.32 0.00
```

Planning values for the response rate `p`, the no-AE rate `q` and their
correlation `phi` can be estimated from prior counts:

```r
estimate_params(n11 = 30, n10 = 10, n01 = 45, n00 = 15)  # p, q, phi, n
phi_bounds(p = 0.3, q = 0.5)                             # attainable range of phi
```

### 2. Sample Size

Use the exact calculation for the final sample size; the normal approximation
is optimistic at the sample sizes of these designs and serves as a starting
value (Section 3.4).

```r
# Exact multinomial calculation: n = 46 per arm, PCS 0.812 and 0.802
design_exact <- calc_sample_size_utility_exact(
  pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0,
  alpha_L = 0.8, alpha_H = 0.8
)
print(design_exact)

# Normal approximation: n = 44 per arm. It also reports the PCS that this
# n attains (PCS_L_exact = 0.807, PCS_H_exact = 0.796)
design <- calc_sample_size_utility_approx(
  pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0,
  alpha_L = 0.8, alpha_H = 0.8
)

# With an interaction eta = 0.2: n = 44
calc_sample_size_utility_exact(
  pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0, eta = 0.2
)
```

By default the threshold `lambda_u` is the one that minimizes the sample size
(Section 3.3.2); with an interaction it can be negative, and a tie then selects
Dose H. To fix the threshold in advance, pass `lambda_u` (Section 3.3.1).
`lambda_u = 0` gives a design in which a tie selects Dose L:

```r
# eta = 0.2 with lambda_u = 0: n = 45
calc_sample_size_utility_exact(
  pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0, eta = 0.2,
  lambda_u = 0
)

# ROSE design (efficacy only, for comparison): n = 122
rose <- calc_sample_size_rose_exact(pL = 0.3, delta = 0.10)
```

### 3. Selection-Induced Bias and Type I Error

```r
# Bias of the selected dose's response rate when the doses are identical
# (Section 4.1), and its value when the Stage 1 data (n1 per arm) are pooled
# with n2 confirmatory patients
bias <- calc_analytical_bias(
  p = 0.3, q = 0.8, phi = 0,
  u = c(1, 0.8, 0.2, 0),
  n1 = 60, n2 = 140
)
bias$bias_utility_combined     # 0.00978, at the planning values
bias$bias_bound_null_combined  # 0.01001, bound over H0: p <= 0.3 (Proposition 1)

# Bias when the doses differ (Section 4.2): Dose H has a response rate 0.05
# higher than Dose L
calc_analytical_bias_nonnull(
  pL = 0.25, qL = 0.5, pH = 0.30, qH = 0.5, phi = 0,
  u = c(1, 0.6, 0.4, 0), n1 = 46
)$bias_stage1                  # 0.027

# Type I error of the pooled confirmatory test (Section 4.3)
t1e <- calc_analytical_type1_error(
  p0 = 0.3,
  bias_combined = bias$bias_utility_combined,
  n_total = 200, alpha = 0.025
)
t1e$type1_z    # Z-test: 0.0487
t1e$type1_bin  # exact binomial test: 0.0403
```

### 4. Monte Carlo Simulation

```r
# Full simulation with TTE endpoints (requires copula, survival packages)
sim <- compare_bias_methods_fast_enhanced_v2(
  pL = 0.3, pH = 0.3, qL = 0.8, qH = 0.8, phi = 0,
  N1 = 60, N2 = 140,
  u = c(1, 0.8, 0.2, 0),
  perform_tte_analysis = TRUE,
  corr_efficacy_tte = 0.3,
  nSim = 10000,
  Alpha = 0.025, Alpha_tte = 0.025,
  return_raw = FALSE
)
```

### 5. Shiny App

```r
DoseOptDesign::run_app()
```

The app calls the package's functions. Its margin-based mode takes the
interaction `eta`; it uses the threshold that minimizes the sample size, so to
fix `lambda_u` in advance use the functions above.

## Key Functions

| Function | Description |
|---|---|
| `calc_utility()` | Utility scores from the trade-off ratio and the interaction |
| `estimate_params()` | Planning values p, q, phi from prior 2x2 counts |
| `phi_bounds()` | Attainable range of phi |
| `calc_pi()` | Joint probabilities from marginals |
| `calc_sample_size_utility_exact()` | Exact multinomial sample size |
| `calc_sample_size_utility_approx()` | Normal approximation sample size |
| `calc_attained_pcs()` | Exact PCS of a given design (n, lambda_u) |
| `calc_sample_size_rose_exact()` | ROSE design (exact) |
| `calc_sample_size_rose_approx()` | ROSE design (approximate) |
| `calc_analytical_bias()` | Selection-induced bias for identical doses, and its bound over the null |
| `calc_analytical_bias_nonnull()` | Selection-induced bias when the doses differ |
| `calc_analytical_type1_error()` | Type I error inflation estimates |
| `compare_bias_methods_fast_enhanced_v2()` | Monte Carlo simulation |

## Dependencies

**Required:** R >= 4.0.0, stats

**Optional (for simulation/TTE):** copula, survival, future, future.apply, parallelly

**Optional (for Shiny app):** shiny, shinythemes, DT, shinyBS
