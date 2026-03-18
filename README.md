# sarsani

**SARSANI: Correcting SAR Inference for Rho-Estimation Uncertainty**

[![Python 3.8+](https://img.shields.io/badge/Python-3.8+-blue.svg)](python/)
[![R 3.5+](https://img.shields.io/badge/R-3.5+-green.svg)](R/)
[![Stata 14+](https://img.shields.io/badge/Stata-14+-red.svg)](stata/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---

## The Problem

In spatial autoregressive (SAR) models

$$y = \rho_0 W y + X\beta + \varepsilon$$

the standard two-step procedure estimates $\rho$ by profile MLE, then computes $\hat\beta(\hat\rho)$ treating $\hat\rho$ as known. **The reported standard errors for $\beta$ are systematically too small** because they ignore the sampling uncertainty in $\hat\rho$.

This package quantifies and corrects the distortion. It provides two methods — VIF (instant, analytical) and SANI (accurate, numerical) — in Python, R, and Stata, with identical results across all three platforms.

## Key Findings

| Fact | Number |
|------|--------|
| True variance inflation | 1–5% of baseline, depending on n and ρ |
| VIF correction captures | 38–52% of true inflation |
| SANI correction captures | ~93% of true inflation |
| Computational cost (VIF) | instant (<0.01s) |
| Computational cost (SANI) | ~3–15 seconds |

The VIF always **improves** on naive SEs (moves in the right direction) but systematically **understates** the correction. The SANI method achieves near-exact calibration. See [Why does the VIF understate?](#why-does-the-vif-understate) below.

---

## Installation

### Python
```bash
pip install git+https://github.com/WillWeiQiang/sarsani.git#subdirectory=python
```

Dependencies: numpy ≥ 1.20, scipy ≥ 1.7. Optional: spreg (for PySAL integration).

### R
```r
# From GitHub:
devtools::install_github("WillWeiQiang/sarsani", subdir = "R/sarsani")

# Or from local source:
install.packages("R/sarsani", repos = NULL, type = "source")
```

Dependencies: Matrix, stats. Suggested: spatialreg, spdep.

### Stata
```stata
* From GitHub:
net install sarsani, from("https://raw.githubusercontent.com/WillWeiQiang/sarsani/main/stata")

* Or copy sarsani.ado and sarsani.sthlp to your personal ado directory.
* Find it with: sysdir
```

For the SANI method in Stata (requires Stata 16+ with Python):
```stata
! pip install git+https://github.com/WillWeiQiang/sarsani.git#subdirectory=python
```

---

## Quick Start

### Python

```python
from sarsani import rho_test

# Basic usage with raw matrices
result = rho_test(W, X, y, rho_hat=0.3)

# With PySAL/spreg
from spreg import ML_Lag
from sarsani import correct

model = ML_Lag(y, X, w=w)
correct(model)             # VIF (instant)
correct(model, 'sani')     # SANI (accurate, ~10s)
correct(model, 'both')     # Both side by side

# Quick SE multiplier (no y needed)
from sarsani import vif_correction
factor = vif_correction(W, X, rho_hat=0.3)
se_corrected = se_naive * factor
```

### R

```r
library(sarsani)

# With spatialreg
library(spatialreg)
model <- lagsarlm(crime ~ income + hoval, data = columbus,
                  listw = col.listw)
correct_sar(model)

# With raw matrices
W <- make_rook_W(7)
n <- 49
X <- cbind(1, rnorm(n), rnorm(n))
y <- solve(diag(n) - 0.3*W) %*% (X %*% c(1, 0.5, -0.3) + rnorm(n))
rho_test(W, X, y, rho_hat = 0.3)

# Quick SE multiplier
factor <- vif_correction(W, X, rho_hat = 0.3, test_idx = 2)
```

### Stata

```stata
* After SAR estimation
spregsar crime income hoval, wmfile(W)
spmatrix matafromsp W_mata = W
sarsani, rho(e(rho)) wmatrix(W_mata)

* With SANI (Stata 16+ with Python)
sarsani, rho(e(rho)) wmatrix(W_mata) method(sani)
```

---

## Example Output

```
================================================================
  SARSANI: Correcting SAR Inference for Rho-Uncertainty
================================================================
  n = 49,  p = 3,  nu = 46
  rho_hat = 0.3987
  Testing: beta[1] = 0

                          Naive        VIF       SANI
  -------------------- ---------- ---------- ----------
  beta_hat               0.4823
  Std. Error             0.1542     0.1576     0.1598
  t-statistic            3.1278     3.0605     3.0186
  p-value                0.0031     0.0037     0.0042

  SE multiplier (VIF):  1.0221  (variance +4.49%)
  SE multiplier (SANI): 1.0363  (variance +7.49%)

  VIF captures ~60% of true correction (typical: 38-52%)
================================================================
```

---

## API Reference

### Python

| Function | Purpose |
|----------|---------|
| `rho_test(W, X, y, rho_hat, method, test_idx)` | Core function: test one coefficient |
| `rho_test_all(W, X, y, rho_hat, method)` | Test all non-intercept coefficients |
| `correct(model, method)` | Correct a PySAL spreg model object |
| `vif_correction(W, X, rho_hat, test_idx)` | Quick SE multiplier (no y needed) |
| `make_rook_W(m)` | Utility: m×m Rook contiguity matrix |

**RhoTestResult attributes**: `beta_hat`, `se_naive`, `se_vif`, `se_sani`, `t_naive`, `t_vif`, `t_sani`, `vif_factor`, `sani_factor`, `rho_hat`, `V0`, `V_vif`, `V_sani`, `qG0q`, `diagnostics`.

**Methods**: `.to_dict()` (for pandas), `.to_latex()` (for papers).

### R

| Function | Purpose |
|----------|---------|
| `rho_test(W, X, y, rho_hat, method, test_idx)` | Core function (note: test_idx is 1-based, default 2) |
| `rho_test_all(W, X, y, rho_hat, method)` | Test all non-intercept coefficients |
| `correct_sar(model, method)` | Correct a spatialreg::lagsarlm object |
| `vif_correction(W, X, rho_hat, test_idx)` | Quick SE multiplier |
| `make_rook_W(m)` | Utility: m×m Rook contiguity matrix |

### Stata

```stata
sarsani, rho(#) wmatrix(matname) [method(string) sani_draws(#) sani_seeds(#)]
```

Stored results (r-class): `r(se_naive_j)`, `r(se_vif_j)`, `r(se_sani_j)`, `r(vif_factor_j)`, `r(V_vif_j)`, `r(beta_j)`, `r(varname_j)` for j = 1, ..., k.

---

## Methods

### VIF (Variance Inflation Factor)

The VIF correction uses trace formulas derived from a second-order Taylor expansion of the plug-in t-statistic around ρ₀:

$$V_{\text{VIF}} = V_0 + \frac{E[Z_0'^2]}{I_P}$$

where $V_0 = \nu/(\nu-2)$, $E[Z_0'^2]$ is the sensitivity variance (a function of $G_0 = W(I-\rho_0 W)^{-1}$ and $M_X$), and $I_P$ is the profile Fisher information. The formula involves only trace operations on matrices that are standard SAR estimation output.

**Pros**: Instant, deterministic, no simulation noise.  
**Cons**: Captures only 38–52% of the true correction due to phantom substitution (see below).

### SANI (Semi-Analytical Numerical Integration)

SANI evaluates the conditional variance $V(X) = E[Z(\hat\rho)^2 | X]$ by numerical integration, exploiting the orthogonal decomposition $\varepsilon = tq + s_\xi e_\xi + Q_\theta w$:

1. **Gauss-Hermite quadrature** over $t$ (signal component, ~10 nodes)
2. **Gauss-Laguerre quadrature** over $s$ (residual scale, ~10 nodes)  
3. **Monte Carlo** over $\theta$ (spherical direction, ~300 draws with antithetic sampling)

This Rao-Blackwellized design eliminates two sources of sampling noise, requiring only ~30,000 MLE evaluations instead of ~500,000 for brute-force MC at comparable precision.

**Pros**: Near-exact (r = 0.97 with MC truth), closes 93% of plug-in gap.  
**Cons**: Takes 3–15 seconds depending on n.

---

## Why Does the VIF Understate?

The conditional variance function $f(\rho) = E[Z(\rho)^2 | X]$ is **nearly linear** at $\rho_0$: its second derivative $f''(\rho_0) \approx 0$ because two O(1) components (sensitivity variance $E[Z_0'^2]$ and curvature feedback $E[Z_0 Z_0'']$) nearly cancel.

This means:
- The true variance correction is dominated by the **first-order** cross term $T_{\text{cross}} = E[2Z_0 Z_0' \Delta\rho]$
- The VIF's **second-order** correction $T_{\text{quad}} = E[Z_0'^2] \cdot E[\Delta\rho^2]$ is structurally incomplete
- The VIF accidentally captures a fraction (38–52%) via **phantom substitution**: $T_{\text{quad}}$ happens to be proportional to $T_{\text{cross}}$ even though it estimates a different quantity

The four-layer decomposition (Taylor → Independence → Jensen → Trace) reveals that the Jensen layer is negligible (<0.04%) and the dominant error is the independence approximation discarding $T_{\text{cross}}$.

For full details, see the [paper](#citation).

---

## Cross-Platform Consistency

An important design principle: **all three packages implement identical trace formulas**, so given the same inputs (W, X, y, ρ̂), Python, R, and Stata produce identical VIF results to machine precision. The SANI results match to Monte Carlo precision (controlled by the random seed for spherical draws).

Note that different SAR estimation commands (`spreg.ML_Lag` in Python, `spatialreg::lagsarlm` in R, `spregsar` in Stata) may produce slightly different ρ̂ due to differences in optimization algorithms and convergence criteria. Our package **does not estimate ρ** — it corrects standard errors given an externally supplied ρ̂. If you feed the same ρ̂ to all three platforms, the corrections will be identical.

To verify cross-platform consistency:
```bash
python cross_validate.py            # Generates test data + runs Python
Rscript cross_validate_R.R          # Runs R on same data (auto-generated)
stata -b do cross_validate_stata.do # Runs Stata on same data (auto-generated)
python cross_validate.py --check    # Compares all results
```

Expected: all VIF quantities agree to < 10⁻⁶ relative error.

---

## Platform-Specific Notes

### Stata and SANI

Stata 16+ can call Python via `python:`. The ado file automatically:
1. Checks if Stata version ≥ 16
2. Checks if Python is configured (`python query`)
3. Checks if `sarsani` is pip-installed
4. Falls back to VIF-only with a helpful message at each step

### Large n

For n > 500, dense matrix operations become slow. Consider:
- **Python**: Future versions will add `scipy.sparse` support
- **R**: The `Matrix` package handles sparse W natively
- **Stata**: Mata is efficient up to ~2000

### Sparse W

The current implementation uses dense matrices. For n > 5000, a sparse implementation is recommended. The VIF formulas only require trace operations, which can be computed efficiently with sparse matrices. Sparse support is planned for v0.3.

---

## Replication

The simulation results described in the accompanying working paper can be replicated using supplementary scripts. These are available upon request from the authors.

---

## Citation

If you use this package, please cite:

```bibtex
@unpublished{qiang2026sarsani,
  title={Finite-sample variance inflation from plug-in estimation 
         in spatial autoregressive models},
  author={Qiang, Wei},
  year={2026},
  note={Working paper}
}
```

---

## License

MIT — see [LICENSE](LICENSE).

## Contributing

Issues and pull requests are welcome. Please ensure cross-platform consistency by running `python cross_validate.py --check` before submitting.
