# Spatial DID (Spillovers): data and setup

A two-way fixed effects difference-in-differences that also asks whether the policy affected *untreated* units near the treated ones. Distance rings around the treated units (and/or the spatially lagged treatment) measure the spillovers, so that the control group is not contaminated by them.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Spatial DID: simulated policy with spillovers** |
| Outcome | outcome |
| Treatment | treat |
| Covariates | x1 |
| Time period | year |
| Unit ID | unit |
| Spatial weights from | Coordinates: X cx, Y cy |
| Distance rings | 10, 20 |

Expected: treatment effect 2.125 (simulated 2), ring 0-10 effect 0.873 (simulated 1.0), ring 10-20 effect 0.137 (simulated 0.4, not significant with these 75 unit-periods), x1 0.444 (0.5); clustered by unit, 99 degrees of freedom.

## Data layout

Long format with a unit id, a period variable, the outcome, and a treatment indicator that is 1 in every period in which the unit is treated (0 before adoption). Locations come from coordinate columns (constant within a unit) or from a boundary file (polygon centroids). Distances are great-circle kilometres when the longitude/latitude option is ticked, otherwise in the units of the coordinates.

## Options

- **Distance rings**: upper limits, e.g. `10, 20` gives the rings 0-10 and 10-20. In every period an untreated unit is placed in the ring of its nearest treated unit; units farther than the last limit form the control group.
- **Spatially lagged treatment**: the weighted share of a unit's neighbours that are treated (any weights source, including a neighbour list).
- **Standard errors**: clustered by unit (the default), robust, or Conley spatial HAC (distance bandwidth in the same units as the distances, Bartlett kernel, optional serial correlation lag; Conley, 1999; Hsiang, 2010).

## Where the neighbours come from

- **Coordinates**: two numeric columns (x / longitude and y / latitude). Choose nearest neighbours (k), a distance band, or inverse distance. Tick *Coordinates are longitude / latitude* for degrees (distances are then great-circle kilometres); leave it unticked for projected coordinates.
- **Boundary file**: a polygon shapefile or a GeoJSON file, chosen with the file selector. For a shapefile select the `.shp` and its `.dbf` file together (the attribute table holds the unit ids; `.shx` and `.prj` are not needed). Choose the data column that holds the unit ID, and type the name of the field in the file that holds the same id (for example `fips`). Queen contiguity (shared border or corner) and rook contiguity (shared border) are built from the polygons; k nearest neighbours, a distance band or inverse distance use the polygon centroids.
- **Neighbour list file**: a text file with one link per line, `from,to` or `from,to,weight` (a header line is allowed), or a GeoDa/spdep `.gal` or `.gwt` file. The ids in the file must be the same codes as the unit ID column in the data.

The files are copied into the jamovi session, so the analyses also work in jamovi Cloud and the files are saved inside the .omv file. The example files that come with the module (`columbus.geojson`, `columbus_edges.csv`, `nc.shp` with `nc.dbf`, `nc.geojson`) are in the `data` folder of the GitHub repository (https://github.com/mingchao-sun/spatialfamily); download them to use the examples. The data must have one row per unit. Rows with missing values in the analysis variables are dropped before the weights are built (for file-based weights the unit is removed from the neighbour structure), so dropping units changes which units are neighbours. In Spatial Weights, Global, Local, Spatial Regression and GWR the option *Missing values* can stop the analysis instead.

## Style

*Row-standardised* (W) makes every row sum to 1, so the spatial lag is a weighted mean of the neighbours. *As built* (B) keeps binary links or distance weights. *Globally standardised* (C) rescales the weights so they sum to the number of units. *Order* above 1 links units that are that many steps apart (tick *cumulative* to include the closer neighbours).

# Spatial DID (Spillovers): method notes

y_{it} = α_{i} + γ_{t} + τ D_{it} + ∑_{k} δ_{k} R^{k}_{it} + θ (W D)_{it} + x_{it}β + ε_{it}. R^{k}_{it} = 1 when unit i is untreated in period t and its nearest treated unit in t is in ring k. The coefficients are estimated by least squares after the two-way within transformation.

**Interpretation.** τ is the effect on treated units relative to units beyond the last ring; δ_{k} is the spillover on untreated units in ring k relative to the same control group. If the true spillovers reach beyond the last ring, the control group is still contaminated and τ is biased; try larger rings.

**Standard errors.** Clustered: sandwich with the small-sample factor G/(G-1) (N-1)/(N-K) as in fixest and Stata. Conley: sum over periods s, t within the serial lag of Ψ_{t}' K Ψ_{s} with Bartlett weights in distance and time. The coefficients and clustered standard errors agree with fixest::feols; the Conley matrix agrees with its definition computed by explicit loops.

**Caution.** With staggered adoption or heterogeneous effects the two-way estimator mixes already-treated units into the comparison (Goodman-Bacon, 2021). Use it for a single adoption date or check the result with an estimator designed for staggered adoption (for example Callaway and Sant'Anna, 2021).
