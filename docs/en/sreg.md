# Spatial Regression: data and setup

Linear regression with spatial dependence, estimated by maximum likelihood: spatial lag (SAR), spatial error (SEM), spatial Durbin (SDM), spatial Durbin error (SDEM), spatial lag with spatial error (SAC) and spatially lagged covariates (SLX), with ordinary least squares as the benchmark.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Columbus, Ohio (49 neighbourhoods)** |
| Dependent | CRIME |
| Covariates | INC, HOVAL |
| Unit ID | id |
| Spatial weights from | Neighbour list file `columbus_edges.csv` (or Boundary file `columbus.geojson`, id field `id`, queen) |
| Model | Spatial lag (SAR) |

Expected for SAR with the neighbour list `columbus_edges.csv` and row-standardised weights: rho = 0.4039, INC = -1.0735, HOVAL = -0.2700, log-likelihood -183.168 (identical to R's spatialreg::lagsarlm). With the polygons (queen contiguity) rho = 0.4233, INC = -1.0487, HOVAL = -0.2663, log-likelihood -182.674.

## Reading the output

- **Diagnostics for OLS**: Lagrange multiplier tests of spatial error and spatial lag dependence in the OLS residuals, and their robust versions. If only one robust test is significant, choose that model; if both are, a Durbin model is the usual next step.
- **Effects**: with a spatial lag, a change in a covariate in unit i spills over to the others, so the coefficient is not the marginal effect. The table gives the average direct, indirect (spillover) and total effects with delta-method standard errors, and lower and upper limits and p-values from simulations. Spatial lagged covariates (SLX, SDEM) have direct = own coefficient and indirect = c times the coefficient of the lagged variable, where c is the mean row sum of W (1 for row-standardised weights).
- **Remaining spatial dependence**: after OLS and SLX, Moran's I of the residuals; after SAR and SEM, a likelihood ratio test against SAC, which asks whether the other kind of dependence remains. After SDM, SDEM and SAC no test is shown, because Moran's I of the residuals of a maximum likelihood model is not a valid test.
- **Compare models**: log-likelihood, AIC and BIC of all models on the same weights.

Regressors listed in *Covariates* are lagged (WX) in the SLX, SDM and SDEM models (a factor through each of its dummies); regressors in *Covariates not to be lagged* enter only as themselves. A constant is always included.

## Where the neighbours come from

- **Coordinates**: two numeric columns (x / longitude and y / latitude). Choose nearest neighbours (k), a distance band, or inverse distance. Tick *Coordinates are longitude / latitude* for degrees (distances are then great-circle kilometres); leave it unticked for projected coordinates.
- **Boundary file**: a polygon shapefile or a GeoJSON file, chosen with the file selector. For a shapefile select the `.shp` and its `.dbf` file together (the attribute table holds the unit ids; `.shx` and `.prj` are not needed). Choose the data column that holds the unit ID, and type the name of the field in the file that holds the same id (for example `fips`). Queen contiguity (shared border or corner) and rook contiguity (shared border) are built from the polygons; k nearest neighbours, a distance band or inverse distance use the polygon centroids.
- **Neighbour list file**: a text file with one link per line, `from,to` or `from,to,weight` (a header line is allowed), or a GeoDa/spdep `.gal` or `.gwt` file. The ids in the file must be the same codes as the unit ID column in the data.

The files are copied into the jamovi session, so the analyses also work in jamovi Cloud and the files are saved inside the .omv file. The example files that come with the module (`columbus.geojson`, `columbus_edges.csv`, `nc.shp` with `nc.dbf`, `nc.geojson`) are in the `data` folder of the GitHub repository (https://github.com/mingchao-sun/spatialfamily); download them to use the examples. The data must have one row per unit. Rows with missing values in the analysis variables are dropped before the weights are built (for file-based weights the unit is removed from the neighbour structure), so dropping units changes which units are neighbours. In Spatial Weights, Global, Local, Spatial Regression and GWR the option *Missing values* can stop the analysis instead.

## Style

*Row-standardised* (W) makes every row sum to 1, so the spatial lag is a weighted mean of the neighbours. *As built* (B) keeps binary links or distance weights. *Globally standardised* (C) rescales the weights so they sum to the number of units. *Order* above 1 links units that are that many steps apart (tick *cumulative* to include the closer neighbours).

# Spatial Regression: method notes

**Models.** y = ρWy + Xβ + WXθ + u, with u = λWu + ε. SAR: only ρ; SEM: only λ; SDM: ρ and θ; SDEM: λ and θ; SAC: ρ and λ; SLX: only θ (estimated by OLS).

**Estimation.** Maximum likelihood (Ord, 1975): the likelihood is concentrated over ρ and λ and the log-determinant ln|I - ρW| is computed from the eigenvalues of W (up to 1500 units) or exactly by a sparse LU decomposition at every evaluation (larger samples; dense weights are refused there). ρ and λ are restricted to the range where I - ρW is invertible. Standard errors come from the analytic observed information matrix of the full log-likelihood, inverted after scaling, so they do not depend on the units of the variables; the estimates and log-likelihoods agree with spatialreg.

**Effects.** In a model with ρ the derivative ∂y/∂x_{k} is the matrix (I - ρW)⁻¹(β_{k}I + θ_{k}W). The average direct effect is the mean of its diagonal, the total effect the mean row sum, the indirect effect their difference (LeSage and Pace, 2009). Standard errors and z come from the delta method; the lower and upper limits are percentiles, and p twice the smaller share on either side of zero, of effects simulated from the joint asymptotic normal distribution of ρ and the coefficients. For SLX and SDEM the indirect effect is cθ_{k} with c = 1'W1/n.

**Diagnostics.** LM tests of Anselin et al. (1996) use the OLS residuals; they test the null of no spatial dependence against error or lag alternatives.
