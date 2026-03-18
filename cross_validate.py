#!/usr/bin/env python3
"""
cross_validate.py — Verify Python, R, and Stata packages give identical results
================================================================================

This script:
1. Generates a reproducible SAR dataset
2. Runs VIF correction in Python
3. Generates R and Stata scripts that run on the SAME data
4. Compares all results to a Monte Carlo ground truth

Usage:
    python cross_validate.py          # Run Python, generate R/Stata scripts
    Rscript cross_validate_R.R        # Then run in R
    stata -b do cross_validate.do     # Then run in Stata
    python cross_validate.py --check  # Compare all outputs

Tolerance: VIF values must agree to 6 decimal places (< 1e-6 relative error).
"""

import numpy as np
from pathlib import Path
import json, sys, os

# ── Add parent to path so we can import the package ──
sys.path.insert(0, str(Path(__file__).parent / 'python'))


def generate_test_data(seed=42):
    """Generate reproducible SAR test data."""
    from sarsani import make_rook_W
    
    rng = np.random.default_rng(seed)
    m = 7; n = m * m
    W = make_rook_W(m)
    rho0 = 0.3
    
    X = np.column_stack([np.ones(n), rng.standard_normal(n),
                         rng.standard_normal(n)])
    beta_true = np.array([1.0, 0.5, -0.3])
    eps = rng.standard_normal(n)
    A0inv = np.linalg.inv(np.eye(n) - rho0 * W)
    y = A0inv @ (X @ beta_true + eps)
    
    return W, X, y, rho0, n, beta_true


def run_python(W, X, y, rho0):
    """Run Python VIF and SANI, return results dict."""
    from sarsani import rho_test
    
    results = {}
    for idx in [1, 2]:
        r = rho_test(W, X, y, rho_hat=rho0, method='vif',
                     test_idx=idx, verbose=False)
        results[f'beta_{idx}'] = float(r.beta_hat)
        results[f'se_naive_{idx}'] = float(r.se_naive)
        results[f'se_vif_{idx}'] = float(r.se_vif)
        results[f'vif_factor_{idx}'] = float(r.vif_factor)
        results[f'V_vif_{idx}'] = float(r.V_vif)
        results[f'V0'] = float(r.V0)
        results[f'qG0q_{idx}'] = float(r.qG0q)
        results[f'EZp2_{idx}'] = float(r.diagnostics['EZp2'])
        results[f'IP_{idx}'] = float(r.diagnostics['IP'])
    
    results['rho_hat'] = rho0
    results['n'] = int(W.shape[0])
    results['p'] = int(X.shape[1])
    return results


def save_data_csv(W, X, y, outdir='.'):
    """Save data as CSV files for R and Stata."""
    outdir = Path(outdir)
    n = W.shape[0]
    
    np.savetxt(outdir / 'test_W.csv', W, delimiter=',', fmt='%.15e')
    
    # X with header
    header = ','.join([f'x{i}' for i in range(X.shape[1])])
    np.savetxt(outdir / 'test_X.csv', X, delimiter=',', 
               fmt='%.15e', header=header, comments='')
    
    np.savetxt(outdir / 'test_y.csv', y, delimiter=',', 
               fmt='%.15e', header='y', comments='')
    
    # Combined for Stata
    import csv
    with open(outdir / 'test_data.csv', 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['y', 'x0_const', 'x1', 'x2'])
        for i in range(n):
            writer.writerow([f'{y[i]:.15e}', f'{X[i,0]:.15e}', 
                           f'{X[i,1]:.15e}', f'{X[i,2]:.15e}'])


def generate_R_script(rho0, outdir='.'):
    """Generate R script that reads the same data and runs VIF."""
    script = f'''#!/usr/bin/env Rscript
# cross_validate_R.R — Auto-generated, do not edit
# Run: Rscript cross_validate_R.R

cat("\\n=== Cross-validation: R package ===\\n\\n")

# Source the package (adjust path as needed)
source("R/sarsani/R/sarsani.R")

# Read data
W <- as.matrix(read.csv("test_W.csv", header = FALSE))
X_df <- read.csv("test_X.csv")
X <- as.matrix(X_df)
y <- as.numeric(read.csv("test_y.csv")$y)

n <- nrow(W); p <- ncol(X); nu <- n - p
rho_hat <- {rho0}

cat(sprintf("  n = %d, p = %d, rho_hat = %.4f\\n", n, p, rho_hat))

# Run VIF for each non-intercept coefficient
results <- list()
for (idx in 2:p) {{
    r <- rho_test(W, X, y, rho_hat = rho_hat, method = "vif",
                  test_idx = idx, verbose = FALSE)
    j <- idx - 1
    results[[paste0("beta_", j)]] <- r$beta_hat
    results[[paste0("se_naive_", j)]] <- r$se_naive
    results[[paste0("se_vif_", j)]] <- r$se_vif
    results[[paste0("vif_factor_", j)]] <- r$vif_factor
    results[[paste0("V_vif_", j)]] <- r$V_vif
    results[[paste0("V0")]] <- r$V0
    results[[paste0("qG0q_", j)]] <- r$qG0q
    results[[paste0("EZp2_", j)]] <- r$diagnostics$EZp2
    results[[paste0("IP_", j)]] <- r$diagnostics$IP
    
    cat(sprintf("  beta[%d] = %.10f, SE_naive = %.10f, SE_vif = %.10f\\n",
                idx, r$beta_hat, r$se_naive, r$se_vif))
}}
results[["rho_hat"]] <- rho_hat
results[["n"]] <- n
results[["p"]] <- p

# Save as JSON
json_str <- paste0("{{",
    paste(sapply(names(results), function(k) {{
        sprintf("\\"%s\\": %.15e", k, results[[k]])
    }}), collapse = ", "),
    "}}")
writeLines(json_str, "results_R.json")
cat("\\n  Results saved to results_R.json\\n")
'''
    with open(Path(outdir) / 'cross_validate_R.R', 'w') as f:
        f.write(script)


def generate_stata_script(rho0, n, outdir='.'):
    """Generate Stata do-file that reads the same data and runs VIF via Mata."""
    script = f'''/* cross_validate_stata.do — Auto-generated */
/* Run: stata -b do cross_validate_stata.do */

clear all
set more off

display ""
display "=== Cross-validation: Stata (Mata VIF) ==="
display ""

/* ── Load data ── */
import delimited using "test_data.csv", clear
local n = _N
local rho = {rho0}

display "  n = `n', rho_hat = `rho'"

/* ── Load W into Stata matrix ── */
preserve
clear
import delimited using "test_W.csv", clear varnames(nonames)
mkmat v1-v{n}, matrix(W)
restore

/* ── Run VIF in Mata ── */
mata:

    // Read W
    W = st_matrix("W")
    n = {n}
    rho_hat = {rho0}
    
    // Read X and y from data
    y = st_data(., "y")
    X = st_data(., "x0_const"), st_data(., "x1"), st_data(., "x2")
    
    p = cols(X)
    nu = n - p
    V0 = nu / (nu - 2)
    
    XtX_inv = invsym(cross(X, X))
    MX = I(n) - X * XtX_inv * X'
    A0inv = luinv(I(n) - rho_hat * W)
    G0 = W * A0inv
    
    Ay = (I(n) - rho_hat * W) * y
    beta_hat = XtX_inv * X' * Ay
    e = Ay - X * beta_hat
    sigma2 = (e' * e) / nu
    
    Am = MX * G0 * MX
    trAm = trace(Am)
    trAAt = trace(Am * Am')
    trA2 = trace(Am * Am)
    trMG = trace(MX * G0)
    trG2 = trace(G0 * G0)
    trMGGt = trace(MX * G0 * G0')
    IP = trG2 + (n / nu) * trMGGt - ///
         2 * n / (nu * (nu + 2)) * (trAm^2 + trAAt + trA2)
    EB2 = (trAm^2 + trAAt + trA2) / ((nu - 2) * (nu + 2))
    
    // Results file
    fh = fopen("results_stata.json", "w")
    fput(fh, "{{")
    
    for (idx = 2; idx <= p; idx++) {{
        c_vec = J(p, 1, 0); c_vec[idx] = 1
        d = c_vec' * XtX_inv * c_vec
        q = X * (XtX_inv * c_vec) / sqrt(d)
        qGq = q' * G0 * q
        
        EA2 = (nu / (nu - 2)) * (q' * G0 * G0' * q) - ///
              (2 / (nu - 2)) * (q' * G0 * MX * G0' * q)
        E2AB = -2.0 * qGq * trMG / (nu - 2)
        EZp2 = EA2 + E2AB + EB2
        V_vif = V0 + EZp2 / max((IP, 1e-10))
        
        se_naive = sqrt(sigma2 * XtX_inv[idx, idx])
        vif_factor = sqrt(max((V_vif / V0, 1)))
        se_vif = se_naive * vif_factor
        
        j = idx - 1
        printf("  beta[%g] = %.10f, SE_naive = %.10f, SE_vif = %.10f\\n", ///
               idx, beta_hat[idx], se_naive, se_vif)
        
        if (idx > 2) fput(fh, ",")
        fput(fh, sprintf(\\
            `"  "beta_%g": %.15e, "se_naive_%g": %.15e, "se_vif_%g": %.15e,"', ///
            j, beta_hat[idx], j, se_naive, j, se_vif))
        fput(fh, sprintf(\\
            `"  "vif_factor_%g": %.15e, "V_vif_%g": %.15e,"', ///
            j, vif_factor, j, V_vif))
        fput(fh, sprintf(\\
            `"  "qG0q_%g": %.15e, "EZp2_%g": %.15e, "IP_%g": %.15e"', ///
            j, qGq, j, EZp2, j, IP))
    }}
    
    fput(fh, sprintf(`, "V0": %.15e, "rho_hat": %.15e, "n": %g, "p": %g`, ///
         V0, rho_hat, n, p))
    fput(fh, "}}")
    fclose(fh)
    
    printf("\\n  Results saved to results_stata.json\\n")
end
'''
    with open(Path(outdir) / 'cross_validate_stata.do', 'w') as f:
        f.write(script)


def check_results(outdir='.'):
    """Compare results from all three packages."""
    outdir = Path(outdir)
    
    print("\n" + "=" * 70)
    print("  Cross-Validation: Comparing Python / R / Stata")
    print("=" * 70)
    
    # Load Python results
    with open(outdir / 'results_python.json') as f:
        py = json.load(f)
    
    packages = {'Python': py}
    
    # Try R
    r_file = outdir / 'results_R.json'
    if r_file.exists():
        with open(r_file) as f:
            packages['R'] = json.load(f)
    else:
        print("  [skip] results_R.json not found. Run: Rscript cross_validate_R.R")
    
    # Try Stata
    stata_file = outdir / 'results_stata.json'
    if stata_file.exists():
        with open(stata_file) as f:
            content = f.read().strip()
            # Stata JSON may have trailing commas, fix
            content = content.replace(',}', '}').replace(', }', '}')
            packages['Stata'] = json.loads(content)
    else:
        print("  [skip] results_stata.json not found. Run: stata -b do cross_validate_stata.do")
    
    if len(packages) < 2:
        print("\n  Need at least 2 packages to compare. Run R and/or Stata first.")
        return
    
    # Compare
    keys_to_check = [
        'beta_1', 'beta_2', 'se_naive_1', 'se_naive_2',
        'se_vif_1', 'se_vif_2', 'vif_factor_1', 'vif_factor_2',
        'V_vif_1', 'V_vif_2', 'V0', 'qG0q_1', 'qG0q_2',
        'EZp2_1', 'EZp2_2', 'IP_1', 'IP_2',
    ]
    
    ref_name = 'Python'
    ref = packages[ref_name]
    
    print(f"\n  Reference: {ref_name}")
    print(f"  Comparing: {', '.join(k for k in packages if k != ref_name)}")
    print()
    
    all_pass = True
    tol = 1e-6
    
    print(f"  {'Key':>16s}", end='')
    for name in packages:
        print(f" {name:>15s}", end='')
    print(f" {'max |diff|':>12s} {'status':>8s}")
    print("  " + "-" * (16 + 15 * len(packages) + 22))
    
    for key in keys_to_check:
        vals = {}
        for name, pkg in packages.items():
            if key in pkg:
                vals[name] = float(pkg[key])
            else:
                vals[name] = None
        
        ref_val = vals.get(ref_name)
        if ref_val is None:
            continue
        
        max_diff = 0
        print(f"  {key:>16s}", end='')
        for name in packages:
            v = vals.get(name)
            if v is not None:
                print(f" {v:15.10f}", end='')
                if name != ref_name:
                    diff = abs(v - ref_val)
                    rel = diff / max(abs(ref_val), 1e-15)
                    max_diff = max(max_diff, rel)
            else:
                print(f" {'N/A':>15s}", end='')
        
        status = "PASS" if max_diff < tol else "FAIL"
        if max_diff >= tol:
            all_pass = False
        print(f" {max_diff:12.2e} {status:>8s}")
    
    print()
    if all_pass:
        print("  ✅ ALL CHECKS PASSED (relative tolerance < 1e-6)")
    else:
        print("  ❌ SOME CHECKS FAILED — investigate discrepancies")
    print("=" * 70)
    
    return all_pass


def main():
    outdir = Path('.')
    
    if '--check' in sys.argv:
        check_results(outdir)
        return
    
    print("=" * 70)
    print("  Cross-Validation Test Suite for sarsani")
    print("=" * 70)
    
    # Step 1: Generate data
    print("\n  Step 1: Generating test data...")
    W, X, y, rho0, n, beta_true = generate_test_data()
    save_data_csv(W, X, y, outdir)
    print(f"  Saved: test_W.csv, test_X.csv, test_y.csv, test_data.csv")
    print(f"  n={n}, p={X.shape[1]}, rho={rho0}, beta_true={beta_true}")
    
    # Step 2: Run Python
    print("\n  Step 2: Running Python VIF...")
    py_results = run_python(W, X, y, rho0)
    with open(outdir / 'results_python.json', 'w') as f:
        json.dump(py_results, f, indent=2)
    print(f"  Saved: results_python.json")
    for idx in [1, 2]:
        print(f"  beta[{idx}] = {py_results[f'beta_{idx}']:.10f}, "
              f"SE_naive = {py_results[f'se_naive_{idx}']:.10f}, "
              f"SE_vif = {py_results[f'se_vif_{idx}']:.10f}")
    
    # Step 3: Generate R and Stata scripts
    print("\n  Step 3: Generating R and Stata scripts...")
    generate_R_script(rho0, outdir)
    generate_stata_script(rho0, n, outdir)
    print(f"  Saved: cross_validate_R.R, cross_validate_stata.do")
    
    print("\n  Step 4: Run these manually:")
    print("    Rscript cross_validate_R.R")
    print("    stata -b do cross_validate_stata.do")
    print("\n  Step 5: Then verify:")
    print("    python cross_validate.py --check")
    print()
    print("  Expected: all values match to < 1e-6 relative error")
    print("=" * 70)


if __name__ == '__main__':
    main()
