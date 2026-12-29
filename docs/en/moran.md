# Global Spatial Autocorrelation: data and setup

Tests whether a variable is spatially clustered (positive autocorrelation) or dispersed (negative): Moran's I, Geary's C and the Getis-Ord general G.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Columbus, Ohio (49 neighbourhoods)** |
| Variables | CRIME |
| Unit ID | id |
| Spatial weights from | Neighbour list file `columbus_edges.csv` (or Boundary file `columbus.geojson`, id field `id`, queen contiguity; or coordinates X, Y) |

Expected with the neighbour list `columbus_edges.csv` (the textbook weights, 230 links) and row-standardised weights: Moran's I = 0.4858 (expected -0.0208), z = 5.34, p < 0.001 (randomisation). With the polygons in `columbus.geojson` (queen contiguity, 236 links) I = 0.5002, z = 5.59.

## Options

- **Inference**: randomisation (the default in most software), normality, or a permutation test (the variable is shuffled over the units; set the number of permutations and a seed).
- **Alternative**: two-sided, or one-sided in the direction of clustering (greater) or dispersion (less).
- **Getis-Ord G** needs a non-negative variable and tests whether high values or low values cluster; use it with binary or distance weights.
- **Moran scatterplot**: each unit's standardised value against the average of its neighbours; the line's slope is Moran's I for row-standardised weights.

## Where the neighbours come from

- **Coordinates**: two numeric columns (x / longitude and y / latitude). Choose nearest neighbours (k), a distance band, or inverse distance. Tick *Coordinates are longitude / latitude* for degrees (distances are then great-circle kilometres); leave it unticked for projected coordinates.
- **Boundary file**: a polygon shapefile or a GeoJSON file, chosen with the file selector. For a shapefile select the `.shp` and its `.dbf` file together (the attribute table holds the unit ids; `.shx` and `.prj` are not needed). Choose the data column that holds the unit ID, and type the name of the field in the file that holds the same id (for example `fips`). Queen contiguity (shared border or corner) and rook contiguity (shared border) are built from the polygons; k nearest neighbours, a distance band or inverse distance use the polygon centroids.
- **Neighbour list file**: a text file with one link per line, `from,to` or `from,to,weight` (a header line is allowed), or a GeoDa/spdep `.gal` or `.gwt` file. The ids in the file must be the same codes as the unit ID column in the data.

The files are copied into the jamovi session, so the analyses also work in jamovi Cloud and the files are saved inside the .omv file. The example files that come with the module (`columbus.geojson`, `columbus_edges.csv`, `nc.shp` with `nc.dbf`, `nc.geojson`) are in the `data` folder of the GitHub repository (https://github.com/mingchao-sun/spatialfamily); download them to use the examples. The data must have one row per unit. Rows with missing values in the analysis variables are dropped before the weights are built (for file-based weights the unit is removed from the neighbour structure), so dropping units changes which units are neighbours. In Spatial Weights, Global, Local, Spatial Regression and GWR the option *Missing values* can stop the analysis instead.

## Style

*Row-standardised* (W) makes every row sum to 1, so the spatial lag is a weighted mean of the neighbours. *As built* (B) keeps binary links or distance weights. *Globally standardised* (C) rescales the weights so they sum to the number of units. *Order* above 1 links units that are that many steps apart (tick *cumulative* to include the closer neighbours).

# Global Spatial Autocorrelation: method notes

**Moran's I** = (n / S0) ∑∑ w_{ij} z_{i} z_{j} / ∑ z_{i}², with z the deviation from the mean and S0 the sum of the weights. Under no spatial pattern E[I] = -1/(n-1). Positive values mean that similar values are near each other.

**Geary's C** compares squared differences between neighbours (E[C] = 1); values below 1 mean positive autocorrelation. The reported z is signed so that positive z means positive autocorrelation for both statistics.

**Getis-Ord G** = ∑∑ w_{ij} x_{i} x_{j} / ∑∑ x_{i} x_{j} (i ≠ j). A value above its expectation means that high values cluster.

**Inference.** Randomisation and normality use the analytical variances of Cliff and Ord (1981); the permutation test reshuffles the values over the units (pseudo p-value). Results agree with spdep's moran.test, geary.test and globalG.test.
