# Industrial Agglomeration: data and setup

Measures how strongly each industry is concentrated in space (Ellison-Glaeser gamma, locational Gini, Herfindahl) and how specialised each region is (Krugman index, Herfindahl, entropy), from a table of employment by region and industry.

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Industrial agglomeration: simulated regions and industries** |
| Region | region |
| Industry | industry |
| Employment | employment |
| Establishments | establishments |

Expected: the Ellison-Glaeser gamma is highest for Autos (0.0866), then Textiles (0.0766) and Software (0.0727); Mining is 0.0102 because its few large plants explain much of its concentration (H = 0.050); Food (0.0048) and Retail (0.0041) follow total employment.

## Data layout

Long format: one row per region and industry with the employment (or output, or value added) and, optionally, the number of establishments. Region-industry combinations that are missing count as zero; repeated rows are summed. Rows with missing values are dropped.

## Reading the indices

- **Raw concentration G**: sum over regions of (industry share - region share of total employment)².
- **EG gamma** corrects G for the size of plants (Herfindahl H of the plant sizes) so that it is comparable across industries; above 0.05 an industry is highly localised, below 0.02 not very localised. Without establishment counts H is taken as 0.
- **Locational Gini**: 0 when the industry is spread like total employment, close to 1 when it sits in few regions.
- **Krugman index** of a region: how different its industry structure is from the rest of the economy.
- **Save**: the location quotient of each row (industry share in the region divided by the industry's national share) can be added to the dataset.

# Industrial Agglomeration: method notes

**Ellison and Glaeser (1997).** With s_{r} the region's share of the industry and x_{r} its share of total employment, G = ∑(s_{r} - x_{r})² and γ = (G - (1 - ∑x_{r}²) H) / ((1 - ∑x_{r}²)(1 - H)), where H is the Herfindahl index of plant sizes. With establishment counts H is computed as ∑_{r} E_{r}² / (n_{r} E²), which treats plants within a region as equally large; plant-level data give the exact value.

**Locational Gini (Krugman, 1991).** Regions are ordered by location quotient; the Gini is twice the area between the Lorenz curve of the industry's cumulative share and the diagonal.

**Krugman specialisation index.** ∑_{i} |s_{ir} - s_{i,rest}| compares the industry shares of region r with those of all other regions.

The indices do not account for the distances between regions or for the size of the regions' area; the Duranton-Overman distance-based measure needs plant coordinates and is not included.
