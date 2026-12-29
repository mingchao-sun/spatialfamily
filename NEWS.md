# spatialfamily (development version)

Corrections (results that can change for an existing user are marked **changes results**):

- **Spatial Regression, standard errors** (**changes results**): from the analytic observed information matrix instead of a numerical Hessian with a fixed step; they no longer go missing or wrong when the variables are in large or small units (prices in dollars). OLS and SLX invert X'X with scaled columns. Also in the spatial panel analysis.
- **Above 1,500 units** (**changes results**): exact log-determinant, traces and effects by a sparse LU decomposition instead of a spline and stochastic traces; weights that are not row-standardised are accepted when they are sparse; dense weights (for example inverse distance without a cutoff), which earlier versions fitted when row-standardised, are refused. Also in the spatial panel analysis.
- **SAC** (**changes results**, slightly): several starting values and a final Newton step reach the maximum of the likelihood.
- **Effects of SAR, SDM and SAC with units that have no neighbours** (**changes results**): the general forms instead of 1 / (1 - rho). Also in the spatial panel analysis.
- **Effects of SLX and SDEM** (**changes results**): the indirect effect is c times the coefficient of the lagged covariate, c = the mean row sum of W (1 for row-standardised weights without units that have no neighbours). Also in the spatial panel analysis.
- **Standard errors, limits and p-values of the effects** (**changes results**): delta-method standard errors and z; lower and upper limits and p-values from 50,000 simulations (Cholesky draws), so they no longer depend on the units of the variables. New columns Lower and Upper; the default number of simulations is 50,000 (analyses saved with an earlier version keep their own number, 500 by default). z is estimate / delta-method SE, so near the cutoff it can disagree with the simulated p; the note says to use the limits and p. SLX effects now take their limits and p-values from t with the residual degrees of freedom, as the coefficients table does (normal before); SDEM from the normal. Also in the spatial panel.
- **Remaining spatial dependence** (**changes results**): Moran's I of the residuals is kept after OLS and SLX; after SAR and SEM the table shows a likelihood ratio test against SAC; after SDM, SDEM and SAC no test is shown.
- **Likelihood ratio test against OLS of SDM and SDEM** (**changes results**): it is now against OLS (df = 1 + the lagged covariates); a second row gives the test against SLX. In the spatial panel the SDM and SDEM test is unchanged and is now labelled as what it is, a test against the panel SLX model.
- **Factors among the lagged covariates** (**changes results**): each dummy gets its spatial lag in SLX, SDM and SDEM. The panel analysis says that it does not lag factors.
- **Missing values**: an option in Spatial Weights, Global, Local, Spatial Regression and GWR: drop the rows (the default, as before) or stop the analysis. The notice about dropped rows says that dropping units changes which units are neighbours.
- **Notices about the weights**: coordinate variables named like longitude and latitude (lon, lat, ...) with the option off, or swapped, ties at the k-th nearest neighbour, shared locations, higher orders, the order ignored for inverse distance, rows that cannot be row-standardised, shared locations in GWR (the refusal states its 20% threshold).
- **Local statistics**: a note defines the permutation p-value; a warning when the Bonferroni adjustment cannot flag any unit. Shared permutations make the analysis about 20 times faster (**changes results** within Monte Carlo error: the permutation p-values, and so a few classes; units with the same number of neighbours now share their permuted positions, so their Monte Carlo errors are correlated).
- **Display**: no "NaN" in empty cells (also in the spatial panel and in Industrial Agglomeration); the Moran scatterplot's line runs through the points; GWR maps of one-sign coefficients show their range; no empty maps with a neighbour list; every class in the cluster map's legend has its colour; whole numbers on the histogram's axes; log-likelihood, AIC and BIC with decimals in the comparison of models; the message for several weights files says how the file list works.
- **GWR**: faster; the bandwidth search adds a 10-point grid refined by the same search and, for adaptive bandwidths, every whole number within 5 of the result, and keeps the lowest criterion (**changes results**: the selected bandwidth can change, always to one with a lower criterion); covariates in very large units no longer fail; saves the local coefficients and t values.
- **Long tables** (**changes the tables shown**): the table of units (Local) and of local estimates (GWR) show the first 400 units, with a note; Save to Dataset gives every unit.

# spatialfamily 1.0.1

- Japanese and Chinese: translatable text is now made of whole sentences with named placeholders; the gravity fixed-effect labels and the spatial DID row labels are translated.
- Spatial DID: the note on the degrees of freedom now matches the type of standard errors; the reference to a DiD module was removed from the table note.
- The module icon is declared with `menuIcons`; the stylesheet script was removed.

# spatialfamily 1.0.0

First release. Nine analyses in the jamovi menu Spatial:

- **Spatial Weights**: weights from coordinates (k nearest neighbours, distance band, inverse distance), polygon shapefiles and GeoJSON (queen, rook, centroid based) or neighbour lists (edge list, GAL, GWT); higher orders, symmetrising, styles W, B and C; connectivity map.
- **Global (Moran, Geary, G)** and **Local (LISA, Gi\*)** spatial autocorrelation with analytical and permutation inference, Moran scatterplots, cluster maps, multiple-testing adjustment, results saved to the dataset.
- **Spatial Regression**: OLS, SLX, SAR, SEM, SDM, SDEM and SAC by maximum likelihood, LM diagnostics, direct / indirect / total effects, model comparison.
- **Spatial Panel Regression**: unit, time or two-way fixed effects with SAR, SEM, SDM, SDEM and SLX.
- **Geographically Weighted Regression**: five kernels, adaptive or fixed bandwidth selected by AICc or cross-validation, local coefficients, t values and maps.
- **Industrial Agglomeration**: locational Gini, Herfindahl, Ellison-Glaeser gamma, Krugman specialisation index, location quotients.
- **Gravity Model (PPML)**: Poisson pseudo maximum likelihood with high-dimensional fixed effects and multiway clustering.
- **Spatial DID (Spillovers)**: two-way fixed effects DID with distance rings, spatially lagged treatment and Conley standard errors.

Boundary and neighbour list files are chosen with jamovi's file selector (jamovi 28.4 or later), so the analyses also work in jamovi Cloud; the guides and method notes are in the `docs` folder; the interface is available in Japanese and Chinese.

Example data: Columbus (cross-section and a simulated panel), North Carolina SIDS, simulated region-industry employment, bilateral trade and a spillover DID.
Validated against spdep, spatialreg, splm, GWmodel, sf and fixest in R and against Stata 19 (spregress, spxtregress, ppmlhdfe, reghdfe).
