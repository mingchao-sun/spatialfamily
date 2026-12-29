# Spatial Weights: data and setup

Builds the spatial weights matrix and describes it: how many neighbours each unit has, whether any unit is isolated, and whether the links form one connected map. Use it to check the weights before any spatial statistic or model.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **North Carolina SIDS (100 counties)** |
| Unit ID | fips |
| Spatial weights from | Coordinates |
| X / Y | lon / lat (tick longitude / latitude) |
| Method | 5 nearest neighbours |

Or use the county polygons: weights from **Boundary file**, file `nc.shp`, id field `fips`, Queen contiguity. Expected: 100 units, 490 links (average 4.9 neighbours, 2 to 9), one connected component.

## Where the neighbours come from

- **Coordinates**: two numeric columns (x / longitude and y / latitude). Choose nearest neighbours (k), a distance band, or inverse distance. Tick *Coordinates are longitude / latitude* for degrees (distances are then great-circle kilometres); leave it unticked for projected coordinates.
- **Boundary file**: a polygon shapefile or a GeoJSON file, chosen with the file selector. For a shapefile select the `.shp` and its `.dbf` file together (the attribute table holds the unit ids; `.shx` and `.prj` are not needed). Choose the data column that holds the unit ID, and type the name of the field in the file that holds the same id (for example `fips`). Queen contiguity (shared border or corner) and rook contiguity (shared border) are built from the polygons; k nearest neighbours, a distance band or inverse distance use the polygon centroids.
- **Neighbour list file**: a text file with one link per line, `from,to` or `from,to,weight` (a header line is allowed), or a GeoDa/spdep `.gal` or `.gwt` file. The ids in the file must be the same codes as the unit ID column in the data.

The files are copied into the jamovi session, so the analyses also work in jamovi Cloud and the files are saved inside the .omv file. The example files that come with the module (`columbus.geojson`, `columbus_edges.csv`, `nc.shp` with `nc.dbf`, `nc.geojson`) are in the `data` folder of the GitHub repository (https://github.com/mingchao-sun/spatialfamily); download them to use the examples. The data must have one row per unit. Rows with missing values in the analysis variables are dropped before the weights are built (for file-based weights the unit is removed from the neighbour structure), so dropping units changes which units are neighbours. In Spatial Weights, Global, Local, Spatial Regression and GWR the option *Missing values* can stop the analysis instead.

## Style

*Row-standardised* (W) makes every row sum to 1, so the spatial lag is a weighted mean of the neighbours. *As built* (B) keeps binary links or distance weights. *Globally standardised* (C) rescales the weights so they sum to the number of units. *Order* above 1 links units that are that many steps apart (tick *cumulative* to include the closer neighbours).

# Spatial Weights: method notes

The weights matrix W has a row and column for each unit; w_{ij} > 0 when j is a neighbour of i. The diagonal is zero. Nearest-neighbour weights are not symmetric (i can be among j's neighbours without the reverse); tick *Make links symmetric* to add the reverse links.

**Distance band.** With the threshold left at 0 the smallest distance is used that leaves no unit without a neighbour. A large threshold in a dense area gives some units very many neighbours.

**Islands.** A unit without neighbours has no spatial lag; statistics ignore it. Spatial regression needs every unit to have at least one neighbour in practice, so add links or use nearest neighbours.

**Connected components.** If the links split the map into several components, spatial statistics describe each component separately; a single large component is usually what you want.
