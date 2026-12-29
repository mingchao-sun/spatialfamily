# Local Spatial Autocorrelation: data and setup

Finds where the clusters are: local Moran's I (LISA) classifies each unit as High-High, Low-Low, High-Low or Low-High and Getis-Ord Gi* marks hot and cold spots. Significance comes from conditional permutation.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Columbus, Ohio (49 neighbourhoods)** |
| Variable | CRIME |
| Unit ID | id |
| Spatial weights from | Boundary file `columbus.geojson`, id field `id`, Queen contiguity |
| Statistic | Local Moran's I |

The map needs polygons (boundary file) or coordinates; with a neighbour list file only the table and the Moran scatterplot are available. Tick the Output options to add the cluster class (0 not significant, 1 High-High, 2 Low-Low, 3 Low-High, 4 High-Low), the statistic and the p-value to the dataset.

With many units some will be significant by chance; use the false discovery rate or Bonferroni adjustment for the cluster classes.

## Where the neighbours come from

- **Coordinates**: two numeric columns (x / longitude and y / latitude). Choose nearest neighbours (k), a distance band, or inverse distance. Tick *Coordinates are longitude / latitude* for degrees (distances are then great-circle kilometres); leave it unticked for projected coordinates.
- **Boundary file**: a polygon shapefile or a GeoJSON file, chosen with the file selector. For a shapefile select the `.shp` and its `.dbf` file together (the attribute table holds the unit ids; `.shx` and `.prj` are not needed). Choose the data column that holds the unit ID, and type the name of the field in the file that holds the same id (for example `fips`). Queen contiguity (shared border or corner) and rook contiguity (shared border) are built from the polygons; k nearest neighbours, a distance band or inverse distance use the polygon centroids.
- **Neighbour list file**: a text file with one link per line, `from,to` or `from,to,weight` (a header line is allowed), or a GeoDa/spdep `.gal` or `.gwt` file. The ids in the file must be the same codes as the unit ID column in the data.

The files are copied into the jamovi session, so the analyses also work in jamovi Cloud and the files are saved inside the .omv file. The example files that come with the module (`columbus.geojson`, `columbus_edges.csv`, `nc.shp` with `nc.dbf`, `nc.geojson`) are in the `data` folder of the GitHub repository (https://github.com/mingchao-sun/spatialfamily); download them to use the examples. The data must have one row per unit. Rows with missing values in the analysis variables are dropped before the weights are built (for file-based weights the unit is removed from the neighbour structure), so dropping units changes which units are neighbours. In Spatial Weights, Global, Local, Spatial Regression and GWR the option *Missing values* can stop the analysis instead.

## Style

*Row-standardised* (W) makes every row sum to 1, so the spatial lag is a weighted mean of the neighbours. *As built* (B) keeps binary links or distance weights. *Globally standardised* (C) rescales the weights so they sum to the number of units. *Order* above 1 links units that are that many steps apart (tick *cumulative* to include the closer neighbours).

# Local Spatial Autocorrelation: method notes

**Local Moran's I** (Anselin, 1995): I_{i} = z_{i} ∑_{j} w_{ij} z_{j} / m₂. A unit is High-High when its value and its neighbours' average are both above the mean, Low-Low when both are below, and High-Low / Low-High when they differ (spatial outliers). Only units whose permutation p-value is below the chosen level (after adjustment) are classified.

**Getis-Ord Gi*** (Ord and Getis, 1995) is the z-score of the sum of a unit's value and its neighbours' values (Gi leaves the unit's own value out). Large positive z marks hot spots, large negative z cold spots.

**Permutation inference.** For each unit its own value is held fixed and the other values are randomly assigned to its neighbours (conditional permutation); the two-sided p-value is 2 min(k_{≥} + 1, k_{≤} + 1) / (R + 1), at most 1, where R is the number of permutations and k_{≥} (k_{≤}) counts the permuted statistics at or above (at or below) the observed one; its smallest value is 2 / (R + 1). The analytical z-scores agree with spdep's localmoran (unconditional) and localG.
