# Geographically Weighted Regression: data and setup

Estimates a separate regression around every unit, giving more weight to nearby units, so the coefficients can vary over space. Use it to see where a relationship is stronger or weaker or changes sign.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Columbus, Ohio (49 neighbourhoods)** |
| Dependent | CRIME |
| Covariates | INC, HOVAL |
| X / Y | X / Y |
| Kernel | Bi-square, adaptive, bandwidth set manually to 25 |

Expected with a manual adaptive bandwidth of 25 (identical to GWmodel::gwr.basic): AICc 380.22 (OLS 383.66), 16.46 effective parameters, R-squared 0.785 (OLS 0.552); the local coefficient of INC runs from -2.71 to +1.49. With the bandwidth selected by AICc, 24 nearest neighbours are chosen.

## Data layout

One row per location with numeric coordinates (x, y or longitude, latitude; tick the longitude/latitude option for degrees, distances are then great-circle kilometres). Rows with missing values are dropped (or the analysis stops, with *Missing values*). At most 4000 units; the table of local estimates shows the first 400.

## Options

- **Kernel**: how weight declines with distance. Bi-square, tricube and box-car give zero weight beyond the bandwidth, Gaussian and exponential never reach zero.
- **Bandwidth**: adaptive = the number of nearest neighbours that enter each local regression (the same number everywhere, so it adapts to sparse and dense areas), fixed = a distance. Select by AICc (the usual choice) or cross-validation, or set it by hand. The selection runs a golden-section search and also evaluates 10 bandwidths over the whole range, refined by the same search, and keeps the better result, because the criterion can have several local minima.
- **Maps**: the local coefficient (or its t value) at each unit.

# Geographically Weighted Regression: method notes

At each location i the model is fitted by weighted least squares with weights w_{ij} = K(d_{ij} / b_{i}), giving β(i) = (X'W_{i}X)⁻¹X'W_{i}y. The hat matrix S has rows x_{i}'(X'W_{i}X)⁻¹X'W_{i}.

**Diagnostics.** AICc = 2n ln(σ) + n ln(2π) + n (n + tr S) / (n - 2 - tr S) with σ² = RSS / n; standard errors use σ² = RSS / (n - 2 tr S + tr S'S); the effective number of parameters is 2 tr S - tr S'S (GWmodel conventions; the results agree with GWmodel::gwr.basic).

**Cautions.** Local estimates are correlated and the local t tests are many; read the maps as exploratory evidence of non-stationarity, not as separate hypothesis tests. Collinearity between covariates can produce local coefficients with opposite signs that cancel. The local R-squared is 1 - weighted RSS / weighted TSS around the weighted mean.
