{smcl}
{* *! version 0.2.0}{...}
{viewerjumpto "Syntax" "sarsani##syntax"}{...}
{viewerjumpto "Description" "sarsani##description"}{...}
{viewerjumpto "Options" "sarsani##options"}{...}
{viewerjumpto "Examples" "sarsani##examples"}{...}
{viewerjumpto "References" "sarsani##references"}{...}
{title:Title}

{phang}
{bf:sarsani} {hline 2} Correct SAR inference for rho-estimation uncertainty


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:sarsani}
{cmd:,} {opt rho(#)} {opt wmatrix(matname)}
[{opt method(string)} {opt sani_draws(#)} {opt sani_seeds(#)}]

{synoptset 20 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Required}
{synopt:{opt rho(#)}}estimated spatial autoregressive parameter{p_end}
{synopt:{opt wmatrix(matname)}}name of spatial weights matrix in Stata memory{p_end}
{syntab:Optional}
{synopt:{opt method(string)}}vif (instant), sani (~10s, needs Python), or both (default){p_end}
{synopt:{opt sani_draws(#)}}spherical draws for SANI (default 300){p_end}
{synopt:{opt sani_seeds(#)}}independent SANI runs to average (default 3){p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:sarsani} computes corrected standard errors that account 
for the estimation uncertainty in rho in spatial autoregressive (SAR) models.

{pstd}
Two methods are available:

{phang2}{bf:VIF} (default): Instant analytical correction using trace formulas. 
Pure Mata, works on all Stata versions >= 14. Captures approximately 40-52% 
of the true variance inflation.{p_end}

{phang2}{bf:SANI}: Semi-analytical numerical integration, achieving near-exact 
calibration (~93% gap closure). Requires Stata >= 16 with Python configured, 
plus the Python package {cmd:sarsani}. Takes about 10 seconds.{p_end}

{pstd}
To set up SANI:{p_end}

{p 8 12 2}Step 1: Install the Python package:{p_end}
{p 12 16 2}{cmd:! pip install sarsani}{p_end}

{p 8 12 2}Step 2: Verify Python works in Stata:{p_end}
{p 12 16 2}{cmd:python: import sarsani; print("OK")}{p_end}

{p 8 12 2}Step 3: Run with SANI:{p_end}
{p 12 16 2}{cmd:sarsani, rho(e(rho)) wmatrix(W) method(sani)}{p_end}


{marker examples}{...}
{title:Examples}

{pstd}Setup: Estimate SAR model{p_end}

{phang2}{cmd:. spmatrix create contiguity W, replace}{p_end}
{phang2}{cmd:. spregsar crime income hoval, wmfile(W)}{p_end}

{pstd}VIF correction (instant, always available):{p_end}

{phang2}{cmd:. spmatrix matafromsp W_mata = W}{p_end}
{phang2}{cmd:. sarsani, rho(e(rho)) wmatrix(W_mata)}{p_end}

{pstd}SANI correction (requires Python, more accurate):{p_end}

{phang2}{cmd:. sarsani, rho(e(rho)) wmatrix(W_mata) method(sani)}{p_end}

{pstd}VIF only (if Python is not available):{p_end}

{phang2}{cmd:. sarsani, rho(e(rho)) wmatrix(W_mata) method(vif)}{p_end}

{pstd}Using with spatialreg results:{p_end}

{phang2}{cmd:. spxtregress crime income hoval, re dvarlag(W)}{p_end}
{phang2}{cmd:. sarsani, rho(e(rho)) wmatrix(W_mata)}{p_end}


{marker references}{...}
{title:References}

{phang}
[Author] (2026). Finite-sample variance inflation from plug-in 
estimation in spatial autoregressive models. 
{it:Journal of Econometrics}, forthcoming.
{p_end}


{title:Author}

{pstd}
[Author Name], [University]{p_end}
{pstd}
Email: {browse "mailto:author@university.edu":author@university.edu}{p_end}
