# Spatial Panel Regression: data and setup

Panel regression with spatial dependence between units: unit and/or time fixed effects with a spatial lag (SAR), spatial error (SEM), spatial Durbin (SDM), spatial Durbin error (SDEM) or lagged covariates (SLX), estimated by maximum likelihood.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Spatial panel: simulated, Columbus layout** |
| Dependent | y |
| Covariates | x1, x2 |
| Unit ID | id |
| Time period | time |
| Spatial weights from | Neighbour list file `columbus_edges.csv` |
| Fixed effects | Unit fixed effects |
| Model | Spatial lag (SAR) |

The data were simulated with rho = 0.4, coefficients 1.5 and -0.8, unit and time effects. Expected: rho and the coefficients close to those values (the estimates agree with R's splm::spml and Stata's spxtregress).

## Data layout

Long format: one row per unit and period, a unit id and a period variable. The spatial weights describe the N units (not the NT rows) and are matched through the unit id; with coordinates the first row of each unit gives its location, so coordinates must not change over time. The panel must be balanced: units that are not observed in every period (after dropping missing values) are removed and counted.

## Options

- **Fixed effects**: unit effects (the usual choice), time effects, both, or none (pooled with a constant). A covariate that does not vary within units cannot be estimated with unit effects.
- **Lagged covariates**: numeric covariates in the first box are lagged in SLX, SDM and SDEM; those in the second box are not.
- **Effects**: average direct, indirect and total effects as in the cross-section (SAR, SDM, SLX, SDEM).

## Where the neighbours come from

- **Coordinates**: two numeric columns (x / longitude and y / latitude). Choose nearest neighbours (k), a distance band, or inverse distance. Tick *Coordinates are longitude / latitude* for degrees (distances are then great-circle kilometres); leave it unticked for projected coordinates.
- **Boundary file**: a polygon shapefile or a GeoJSON file, chosen with the file selector. For a shapefile select the `.shp` and its `.dbf` file together (the attribute table holds the unit ids; `.shx` and `.prj` are not needed). Choose the data column that holds the unit ID, and type the name of the field in the file that holds the same id (for example `fips`). Queen contiguity (shared border or corner) and rook contiguity (shared border) are built from the polygons; k nearest neighbours, a distance band or inverse distance use the polygon centroids.
- **Neighbour list file**: a text file with one link per line, `from,to` or `from,to,weight` (a header line is allowed), or a GeoDa/spdep `.gal` or `.gwt` file. The ids in the file must be the same codes as the unit ID column in the data.

The files are copied into the jamovi session, so the analyses also work in jamovi Cloud and the files are saved inside the .omv file. The example files that come with the module (`columbus.geojson`, `columbus_edges.csv`, `nc.shp` with `nc.dbf`, `nc.geojson`) are in the `data` folder of the GitHub repository (https://github.com/mingchao-sun/spatialfamily); download them to use the examples. The data must have one row per unit. Rows with missing values in the analysis variables are dropped before the weights are built (for file-based weights the unit is removed from the neighbour structure), so dropping units changes which units are neighbours. In Spatial Weights, Global, Local, Spatial Regression and GWR the option *Missing values* can stop the analysis instead.

## Style

*Row-standardised* (W) makes every row sum to 1, so the spatial lag is a weighted mean of the neighbours. *As built* (B) keeps binary links or distance weights. *Globally standardised* (C) rescales the weights so they sum to the number of units. *Order* above 1 links units that are that many steps apart (tick *cumulative* to include the closer neighbours).

# Spatial Panel Regression: method notes

**Model.** y_{it} = ρ ∑_{j} w_{ij} y_{jt} + x_{it}β + ∑_{j} w_{ij} x_{jt}θ + μ_{i} + τ_{t} + ε_{it} (SAR: θ = 0; SEM: spatially autocorrelated errors).

**Estimation.** Fixed effects are removed by the within transformation (unit means, time means or both) after the spatial lags are formed; the concentrated log-likelihood is -(NT/2) ln(σ²) + T ln|I - ρW| (Elhorst, 2003, 2014), maximised over ρ (or λ). Standard errors come from the analytic observed information matrix of the full log-likelihood, multiplied by NT / (NT - number of fixed effects) for the degrees of freedom used by the fixed effects (as Stata's spxtregress does). The bias corrections of Lee and Yu (2010) are not applied.

**Checks.** Results agree with spml in the R package splm for unit and two-way fixed effects (SAR, SEM, SDM) and with spatialreg for the pooled model.
