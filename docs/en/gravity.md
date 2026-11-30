# Gravity Model (PPML): data and setup

Estimates a gravity equation for bilateral flows (trade, migration, commuting, capital) by Poisson pseudo maximum likelihood, the estimator recommended by Santos Silva and Tenreyro (2006): it keeps zero flows and is consistent under heteroskedasticity. Fixed effects for origin and destination (or origin-by-period and destination-by-period) absorb multilateral resistance.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Gravity: simulated bilateral trade of 20 countries** |
| Flow | trade |
| Covariates | ldist, sameRegion, language |
| Origin | origin |
| Destination | destination |
| Fixed effects | Origin and destination |

Expected (robust standard errors): ldist -0.9207, sameRegion 0.5602, language 0.4731, pseudo log-likelihood -472.34; the data were simulated with -0.9, 0.6 and 0.4. The results agree with fixest::fepois.

## Data layout

One row per origin-destination pair (and period). The flow is a non-negative number in levels (do not take logs); covariates such as log distance enter as ordinary variables. Variables that are constant within an origin or destination (such as GDP) cannot be estimated when origin and destination fixed effects are included; use them only without those fixed effects or interacted with the partner.

## Options

- **Fixed effects**: origin, destination, pair (for panels), origin x period, destination x period, period. A covariate that is absorbed by the fixed effects is reported as an error.
- **Standard errors**: robust, clustered by origin, destination or pair, or two-way clustered (Cameron, Gelbach and Miller, 2011). Clusters with fewer than about 10 groups are unreliable.
- Groups whose flows are all zero (their fixed effect would be minus infinity) are dropped and counted.

# Gravity Model (PPML): method notes

The expected flow is modelled as E[y_{ij}] = exp(x_{ij}β + α_{i} + δ_{j}). The pseudo-likelihood is the Poisson likelihood but only the conditional mean needs to be correct. It is maximised by iteratively reweighted least squares, absorbing the fixed effects by alternating projections (Correia, Guimaraes and Zylkin, 2020), so thousands of fixed effects are no problem.

**Standard errors.** Sandwich estimator with scores x̃_{ij} (y_{ij} - μ_{ij}); clustering sums the scores within clusters (with a G/(G-1) correction) and two-way clustering adds the two one-way matrices and subtracts the intersection. A small-sample correction for the number of fixed effects is not applied.

**Checks.** Coefficients, the pseudo log-likelihood and clustered standard errors agree with fixest::fepois.
