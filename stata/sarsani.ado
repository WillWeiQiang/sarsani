*! sarsani v0.3.0
*! Correcting SAR inference for rho-estimation uncertainty
*! 
*! Syntax:
*!   sarsani, rho(#) wmatrix(matname) [method(string) sani_draws(#)]
*!
*! Methods:
*!   method(vif)   - Instant, pure Mata. Works on Stata >= 14.
*!   method(sani)  - Accurate (~10s). Requires Stata >= 16 + Python.
*!                   Install first: pip install sarsani
*!   method(both)  - Reports both (default).
*!
*! After spregsar / spatreg / spxtregress:
*!   sarsani, rho(e(rho)) wmatrix(W)
*!   sarsani, rho(e(rho)) wmatrix(W) method(sani)
*!
*! Reference: [Author] (2026). "Finite-sample variance inflation from
*!   plug-in estimation in spatial autoregressive models."
*!   Journal of Econometrics, forthcoming.

program define sarsani, rclass
    version 14.0
    syntax, Rho(real) Wmatrix(name) ///
        [Method(string) SANI_draws(integer 300) SANI_seeds(integer 3)]
    
    * ── Default method ──
    if "`method'" == "" local method "both"
    if !inlist("`method'", "vif", "sani", "both") {
        di as error "method() must be vif, sani, or both"
        exit 198
    }
    
    * ── Get estimation results ──
    if "`e(cmd)'" == "" {
        di as error "No estimation results found. Run SAR estimation first."
        exit 301
    }
    
    local depvar "`e(depvar)'"
    local n = e(N)
    
    * ── Validate W matrix ──
    confirm matrix `wmatrix'
    local nW = rowsof(`wmatrix')
    if `nW' != `n' {
        di as error "W matrix dimension (`nW') does not match N = `n'"
        exit 503
    }
    
    * ── VIF correction (always computed, pure Mata) ──
    mata: _rho_vif_engine("`wmatrix'", `rho', `n')
    
    local nvars = r(nvars)
    
    * ── SANI correction (if requested, via Python) ──
    local has_sani = 0
    if inlist("`method'", "sani", "both") {
        if c(stata_version) < 16 {
            di as txt ""
            di as txt "  {bf:Note}: SANI requires Stata 16+ for Python integration."
            di as txt "  Reporting VIF only. Upgrade Stata or use the Python/R package."
        }
        else {
            * Check Python availability
            capture python query
            if _rc != 0 {
                di as txt ""
                di as txt "  {bf:Note}: Python not configured."
                di as txt "  Run {cmd:python set exec <path>} to configure."
            }
            else {
                * Check if sarsani Python package is installed
                capture python: exec("import sarsani", {})
                if _rc != 0 {
                    di as txt ""
                    di as txt "  {bf:Note}: Python package 'sarsani' not installed."
                    di as txt "  Install with: {cmd:! pip install sarsani}"
                }
                else {
                    local has_sani = 1
                    * Run SANI via Python
                    python: _stata_run_sani("`wmatrix'", `rho', `n', `sani_draws', `sani_seeds')
                }
            }
        }
    }
    
    * ── Display results ──
    _rho_display_results `nvars' `rho' `n' `has_sani' "`method'" "`wmatrix'"
    
    * ── Store returns ──
    return scalar rho = `rho'
    return scalar n = `n'
    return local method "`method'"
    return scalar has_sani = `has_sani'
end


* ======================================================================
*  Display subroutine
* ======================================================================

program define _rho_display_results
    args nvars rho n has_sani method wmatrix
    
    local depvar "`e(depvar)'"
    local cmd "`e(cmd)'"
    local k = `nvars' + 1
    local nu = `n' - `k'
    
    di ""
    di as txt "{hline 70}"
    di as txt "  SAR SARSANI Correction"
    di as txt "{hline 70}"
    di as txt "  Estimation command: " as res "`cmd'"
    di as txt "  Dependent variable: " as res "`depvar'"
    di as txt "  n = " as res `n' as txt ",  rho_hat = " as res %9.4f `rho'
    di as txt "  Method: " as res upper("`method'")
    di ""
    
    if `has_sani' {
        di as txt %14s "Variable" %12s "SE(naive)" %12s "SE(VIF)" ///
           %12s "SE(SANI)" %10s "VIF +%" %10s "SANI +%"
    }
    else {
        di as txt %14s "Variable" %12s "SE(naive)" %12s "SE(VIF)" ///
           %12s "VIF factor" %10s "Var +%"
    }
    di as txt "  {hline 65}"
    
    forvalues i = 1/`nvars' {
        local vn "`r(varname_`i')'"
        local se0 = r(se_naive_`i')
        local se1 = r(se_vif_`i')
        local fac1 = r(vif_factor_`i')
        local pct1 = (`fac1'^2 - 1) * 100
        local b = r(beta_`i')
        
        if `has_sani' {
            local se2 = r(se_sani_`i')
            local fac2 = r(sani_factor_`i')
            local pct2 = (`fac2'^2 - 1) * 100
            di as txt %14s "`vn'" ///
               as res %12.4f `se0' %12.4f `se1' %12.4f `se2' ///
               %9.2f `pct1' "%" %9.2f `pct2' "%"
            
            * Significance flip warning
            local t0 = `b' / `se0'
            local t2 = `b' / `se2'
            local p0 = 2 * ttail(`nu', abs(`t0'))
            local p2 = 2 * ttail(`nu', abs(`t2'))
            if `p0' < 0.05 & `p2' >= 0.05 {
                di as err %14s "" ///
                   " ** 5% significance lost after SANI correction **"
            }
        }
        else {
            di as txt %14s "`vn'" ///
               as res %12.4f `se0' %12.4f `se1' ///
               %12.4f `fac1' %9.2f `pct1' "%"
        }
    }
    
    di as txt "  {hline 65}"
    
    if !`has_sani' {
        di as txt "  VIF captures ~40-52% of the true correction."
        if c(stata_version) >= 16 {
            di as txt "  For full SANI correction:"
            di as txt "    1. Install Python package: " ///
                as res "{cmd:! pip install sarsani}"
            di as txt "    2. Re-run with: " ///
                as res "{cmd:sarsani, rho(`rho') wmatrix(`wmatrix') method(sani)}"
        }
        else {
            di as txt "  For full correction, use the Python or R package."
        }
    }
    else {
        di as txt "  SANI closes ~93% of the plug-in gap (vs ~40-52% for VIF)."
    }
    di as txt "{hline 70}"
end


* ======================================================================
*  Python bridge for SANI (Stata 16+)
* ======================================================================

version 16.0
python:

def _stata_run_sani(wmatrix_name, rho_hat, n, sani_draws, sani_seeds):
    """
    Bridge: read W/X/y from Stata, run Python SANI, write results back.
    """
    import numpy as np
    from sfi import Matrix, Scalar, Macro, Data
    
    n = int(n)
    rho_hat = float(rho_hat)
    sani_draws = int(sani_draws)
    sani_seeds = int(sani_seeds)
    
    # Import the Python engine
    from sarsani import _SAREngine, _compute_sani
    from scipy import linalg
    
    # ── Get W from Stata matrix ──
    W = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            W[i, j] = Matrix.getAt(wmatrix_name, i + 1, j + 1)
    
    # ── Get y ──
    depvar = Macro.getGlobal("e(depvar)").strip()
    y = np.array(Data.getAsDict(depvar)[depvar])[:n]
    
    # ── Get X (constant + indep vars) ──
    indvars_str = Macro.getGlobal("e(indepvars)").strip()
    if not indvars_str:
        indvars_str = Macro.getGlobal("e(rhsvar)").strip()
    indvars = indvars_str.split()
    
    X_cols = [np.ones(n)]
    for v in indvars:
        col = np.array(Data.getAsDict(v)[v])[:n]
        X_cols.append(col)
    X = np.column_stack(X_cols)
    
    p = X.shape[1]
    nu = n - p
    V0 = nu / (nu - 2)
    
    # ── Engine ──
    engine = _SAREngine(W, X, rho_hat)
    
    # ── Plug-in estimates ──
    A_hat = np.eye(n) - rho_hat * W
    Ay = A_hat @ y
    beta_hat = engine.XtX_inv @ (X.T @ Ay)
    e = Ay - X @ beta_hat
    sigma2 = float(e @ e) / nu
    
    # ── SANI for each non-intercept coefficient ──
    for idx in range(1, p):
        se_naive = np.sqrt(sigma2 * engine.XtX_inv[idx, idx])
        
        sani_val = _compute_sani(engine, y, rho_hat, idx,
                                  ni=sani_draws, n_avg=sani_seeds)
        sani_factor = np.sqrt(max(sani_val / V0, 1.0))
        se_sani = float(se_naive * sani_factor)
        
        # Write back to Stata r() scalars (1-based)
        j = idx
        Scalar.setValue(f"r(se_sani_{j})", se_sani)
        Scalar.setValue(f"r(sani_factor_{j})", float(sani_factor))
        Scalar.setValue(f"r(V_sani_{j})", float(sani_val))
        Scalar.setValue(f"r(beta_{j})", float(beta_hat[idx]))

end


* ======================================================================
*  VIF engine (pure Mata, works on all Stata >= 14)
* ======================================================================

version 14.0
mata:

void _rho_vif_engine(string scalar wname, real scalar rho_hat,
                      real scalar n)
{
    real matrix W, X, MX, XtX_inv, A0inv, G0, Am
    real colvector y, q, c_vec, Ay, beta_hat, e
    real scalar p, nu, V0, d, sigma2, se_naive
    real scalar EA2, E2AB, EB2, EZp2, IP, V_vif
    real scalar trMG, trAm, trAAt, trA2, trG2, trMGGt
    real scalar qGq, vif_factor, se_vif, idx
    string scalar depvar
    string rowvector indvars
    
    // ── Get W ──
    W = st_matrix(wname)
    
    // ── Get variable names ──
    depvar = st_global("e(depvar)")
    indvars = tokens(st_global("e(indepvars)"))
    if (length(indvars) == 0) {
        indvars = tokens(st_global("e(rhsvar)"))
    }
    if (length(indvars) == 0) {
        errprintf("Cannot find independent variables in e().\n")
        exit(error(301))
    }
    
    p = length(indvars) + 1
    nu = n - p
    
    // ── Build X (constant + vars) ──
    X = J(n, 1, 1)
    for (j = 1; j <= length(indvars); j++) {
        X = X, st_data(., indvars[j])
    }
    
    // ── Get y ──
    y = st_data(., depvar)
    
    // ── Core matrices ──
    XtX_inv = invsym(cross(X, X))
    MX = I(n) - X * XtX_inv * X'
    V0 = nu / (nu - 2)
    A0inv = luinv(I(n) - rho_hat * W)
    G0 = W * A0inv
    
    // ── Plug-in ──
    Ay = (I(n) - rho_hat * W) * y
    beta_hat = XtX_inv * X' * Ay
    e = Ay - X * beta_hat
    sigma2 = (e' * e) / nu
    
    // ── Store count ──
    st_numscalar("r(nvars)", length(indvars))
    
    // ── VIF for each coefficient ──
    Am = MX * G0 * MX
    trAm = trace(Am)
    trAAt = trace(Am * Am')
    trA2 = trace(Am * Am)
    trMG = trace(MX * G0)
    trG2 = trace(G0 * G0)
    trMGGt = trace(MX * G0 * G0')
    
    // Profile Fisher info (same for all test directions)
    IP = trG2 + (n / nu) * trMGGt - 
         2 * n / (nu * (nu + 2)) * (trAm^2 + trAAt + trA2)
    EB2 = (trAm^2 + trAAt + trA2) / ((nu - 2) * (nu + 2))
    
    for (idx = 2; idx <= p; idx++) {
        c_vec = J(p, 1, 0)
        c_vec[idx] = 1
        d = c_vec' * XtX_inv * c_vec
        q = X * (XtX_inv * c_vec) / sqrt(d)
        
        qGq = q' * G0 * q
        
        EA2 = (nu / (nu - 2)) * (q' * G0 * G0' * q) - 
              (2 / (nu - 2)) * (q' * G0 * MX * G0' * q)
        E2AB = -2.0 * qGq * trMG / (nu - 2)
        
        EZp2 = EA2 + E2AB + EB2
        V_vif = V0 + EZp2 / max((IP, 1e-10))
        
        se_naive = sqrt(sigma2 * XtX_inv[idx, idx])
        vif_factor = sqrt(max((V_vif / V0, 1)))
        se_vif = se_naive * vif_factor
        
        // Store (1-based variable index)
        string scalar istr
        istr = strofreal(idx - 1)
        st_numscalar("r(se_naive_" + istr + ")", se_naive)
        st_numscalar("r(se_vif_" + istr + ")", se_vif)
        st_numscalar("r(vif_factor_" + istr + ")", vif_factor)
        st_numscalar("r(V_vif_" + istr + ")", V_vif)
        st_numscalar("r(qG0q_" + istr + ")", qGq)
        st_numscalar("r(beta_" + istr + ")", beta_hat[idx])
        st_global("r(varname_" + istr + ")", indvars[idx - 1])
    }
}

end
