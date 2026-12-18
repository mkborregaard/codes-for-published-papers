Analysis codes for the companion papers on mountain biodiversity
================================================================

**Humboldt's enigma: What causes global patterns of mountain biodiversity?**

Carsten Rahbek†, Michael K. Borregaard†, Robert K. Colwell, Bo Dalsgaard, Ben G. Holt, Naia Morueta-Holme, David Nogues-Bravo, Robert J. Whittaker & Jon Fjeldså

Science 365: 1108–1113, 2019. [doi:10.1126/science.aax0149](https://doi.org/10.1126/science.aax0149)

**Building mountain biodiversity: Geological and evolutionary processes**

Carsten Rahbek†, Michael K. Borregaard†, Alexandre Antonelli, Robert K. Colwell, Ben G. Holt, David Nogues-Bravo, Christian M. Ø. Rasmussen, Katherine Richardson, Minik T. Rosing, Robert J. Whittaker & Jon Fjeldså

Science 365: 1114–1119, 2019. [doi:10.1126/science.aax0151](https://doi.org/10.1126/science.aax0151)

† These authors contributed equally to both papers.

The two papers were developed as a single project and later split into two manuscripts, so they share one analytical pipeline. This folder contains the codes for the analyses in both papers. No data files are included.

Figure numbers below refer to the published papers (HE = Humboldt's enigma, BMB = Building mountain biodiversity). Several file names use the figure numbers of the earlier, combined manuscript; the mapping is given in the file list. HE Fig. 5C was produced by Ben G. Holt and is not included. The outlines of the regional climate spaces in HE Fig. 5B were drawn by hand around the point distributions. The maps in BMB Fig. 3A-B are plots of columns in `master.csv` (see below), made with `makefigures` from `Plotting functions.R`; the command for Fig. 3A is given under `Figure 3 - Geology Boxplots.R`, while the code for Fig. 3B was not preserved.

## Additional data
To run the codes, the following data are needed. The scripts expect them in subfolders of the working directory (folder names given in brackets).

### Mountain regions (`Mountain polygons/`)
The 134 mountain regions of the world are defined by the shapefile `CMEC_Mountains_EASE_2705_2016_new`. These polygons are freely available as [Mountain Regions of the World](https://macroecology.ku.dk/resources/Mountain_Regions) (Rahbek, Borregaard, Hermansen, Nogués-Bravo & Fjeldså 2019). The attribute table includes the name of each mountain region and its climate band (`Latitud.Band`: mesic tropical, subtropical and arid tropical, temperate and arctic), which are carried over into `master.csv`.

### Grid and coastline (`Grid shapefile/`)
* `GlobalWorldMapGrid`  : A shapefile of the global 1x1 lat-long grid, with a `WorldMapID` for each cell, matching the grid of the species distribution data.
* `World_coast`         : Coastline shapefile, used to calculate land area in each grid cell.
* `Land15M_dis`         : Land polygons, used as background for the maps.

### Species distributions and phylogenies (`Species in mountains/`, `Species phylogenies/`)
The species analyses use the 1x1 lat-long distributions of all amphibians, birds and mammals from Holt et al. (2013, Science 339: 74–78). These should be saved in `species in mountains.RData` as three objects, `amphibians`, `birds` and `mammals`, each a list with elements `PA` (a grid cell x species presence-absence matrix), `MT` (a mountain region x species presence-absence matrix), `grid` (coordinates of the grid cells) and `total_range_grid` (the number of grid cells occupied by each species). `World richness map.jl` reads the same data as grid cell x species presence-absence tables (`birds_PA_matrix.csv`, `amphibians_PA_matrix.csv`, `mammals_PA_matrix.csv`, with `Long` and `Lat` columns) in `Species grid distributions/`. The phylogenies (`amphibians.tree`, `birds.tree`, `mammals.tree`, in Newick format) are from the same source. **Note:** before running `basal_derived.R`, all branch lengths in the trees were set to 1, so that the distance from the root measures the number of nodes (the ranked node distance used in BMB Fig. 2). This transformation is not part of the code. On the original time-calibrated (ultrametric) trees all species have the same root distance, and the classification into early divergent and recently derived species would be meaningless.

`Calc_species_polygon_on_mountain.R` additionally uses the IUCN range polygons for terrestrial mammals, available from [IUCN](https://www.iucnredlist.org/resources/spatial-data-download).

### Environmental rasters (`Climatic data/`)
* `NPP/MOD17A3_Science_NPP_mean_00_14.tif`  : Mean annual net primary productivity 2000–2014 from MODIS (Zhao & Running 2010, Science 329: 940–943).
* `10MinuteTempPrec/bio1.bil` and `bio12.bil` : Mean annual temperature and annual precipitation at 10 arc-minute resolution from [WorldClim](https://www.worldclim.org).
* GTOPO30 global elevation model (`Altitude.img`), used to calculate topographic complexity as the standard deviation of elevation within each mountain region. Available from [USGS / NCAR](http://rda.ucar.edu/datasets/ds758.0/).
* `human population/gpw-v4-population-count-adjusted-to-2015-unwpp-country-totals_2010.tif` : Human population count from the Gridded Population of the World v4.
* `Land conversion/nonprimary2010.grd` : Proportion of non-primary (converted) land in 2010.
* `Amazonia2` and `Export_Output_5` : Shapefiles delimiting Amazonia and the Cerrado, used for the climate space comparison (HE Fig. 5B).
* `TempPrec.txt`, `NPP/NPP.txt` and `Wallace_regions.txt` : Mean annual temperature, annual precipitation, NPP and Wallace realm/region (Holt et al. 2013) for each 1x1 lat-long grid cell, used by `World richness map.jl` (HE Fig. 2).

### Geological classification
The geological data for each mountain region were compiled from sources at [OneGeology](http://onegeology.com) and added to `master.csv` by hand; they are not generated by these codes. The relevant columns are the area of each rock class (`Silica_km2`, `Carbon_km2`, `IgneousKm2`, `MaficKm2`, `MetamorKm2`) and the geological diversity, `N_Geol_Classes`: the number of rock classes covering at least 5% of the region, with "Oc" marking the presence of oceanic lithosphere, i.e. mafic and ultramafic rocks (e.g. "3+Oc"). BMB Fig. 3A maps the number of classes, and Fig. 3B the area proportion of mafic and ultramafic rocks.


## Code files
The analytical codes are written in two languages. Most of the data extraction, analyses and plotting were done in `R`, using the packages `rgdal`, `rgeos`, `sp`, `raster`, `ape`, `phytools`, `ggplot2`, `gridExtra`, `Cairo`, `RColorBrewer` and `nodiv` (for color palettes and plotting). Note that `rgdal` and `rgeos` have since been retired from CRAN; their functionality is now in `sf` and `terra`. The global richness map and the climate space figure were made in `julia`, using `RCall`, `Plots`, `StatsPlots`, `DataFrames`, `CSV`, `QHull`, `JLD2`, `GLM`, `SpatialEcology` and `Shapefile`. The julia scripts were written for julia 0.6/1.0 and use some syntax (e.g. `find`, `isna`, `join`) that needs updating to run on current versions.

All mountain-level variables are collected in a single table, `master.csv`, with one row per mountain region. It is created by `Calc_mountain_area_on_grid.R`, and the following scripts add columns to it. The codes were written for the authors' own folder structure, so some file paths need adjusting before use.

### R source files (in expected order of use)
* `Calculate grid cell area.R`        : Functions to calculate the true surface area of 1x1 lat-long grid cells, by slicing the globe into thin latitudinal bands.
* `Calc_mountain_area_on_grid.R`      : Reads the mountain polygons, grid and coastline, and calculates the land area and the area of each mountain region in each grid cell. Generates the polygon objects used for analysis and plotting, and creates `master.csv`. Also calculates the total land and mountain area (HE Fig. 1) and the size of Amazonia relative to the Northern Andes.
* `Plotting functions.R`              : Functions for mapping values onto the mountain regions, two-variable color maps, legends, color palettes and trend lines. Sourced by most of the following scripts.
* `Summarize climatic variables.R`    : Extracts the mean, sum and standard deviation of each environmental raster within each mountain region (NPP, temperature, precipitation, elevation, human population and land conversion) and adds them to `master.csv`. Also saves the raster values inside and outside mountains, used for the climate space plot.
* `Species basic analyses.R`          : Overlays the species distributions with the mountain regions. A grid cell counts as mountain if at least 5% of its area is in a mountain region. Calculates species richness, mountain endemics (species with at least 90% of their occupied grid cells in mountains) and small-ranged species (the 25% of species with the smallest ranges) for each class and mountain region, and adds them to `master.csv`. Produces the bar chart of species' range proportions in mountains and lowlands (HE Fig. 1) and the maps of richness, proportion of mountain endemics and small-ranged richness (HE Fig. 3A-C).
* `Calc_species_polygon_on_mountain.R`: Repeats the mountain overlap for mammals using the IUCN range polygons instead of the gridded data, as a check of the grid-based proportions. Needs `summarized species.RData`, saved midway through `Species basic analyses.R`.
* `Figure 2 - Residuals Scatterplots.R` : Plots species richness and small-ranged richness against area, total NPP and topographic complexity, with Poisson trend lines per climate band, and maps the deviance residuals of the corresponding Poisson regressions (HE Fig. 4).
* `Figure 4 - Climate space.R`        : A first plot of temperature-precipitation climate space inside and outside mountains, and a map of the location of the Northern Andes, the Andean Yungas, Amazonia and the Cerrado (used for HE Fig. 5B).
* `basal_derived.R`                   : Uses the phylogenies to classify species as early divergent (the 25% with the shortest distance to the root) or recently derived (the 25% with the longest), separately for each class. Maps the richness of each group and their overlap with a two-dimensional color scale (BMB Fig. 2).
* `Figure 3 - Geology Boxplots.R`     : Converts the geological classification into the number of rock classes and presence of oceanic lithosphere, and plots richness, proportion of mountain endemics and small-ranged richness against geological diversity, by climate band (boxplot version of BMB Fig. 3C). Includes a GLM of richness on geological diversity. The map in BMB Fig. 3A was made after this script with `makefigures(master$N_Geol, "Number of geological classes", RColorBrewer::brewer.pal(4, "YlOrBr"))`.
* `Figure 5 – Proportions – Human population.R` : Plots human population against land conversion across mountain regions, and calculates the proportion of the world's population living in mountains. This draft figure did not go into the published papers.
* `Polygon geography.R`               : Work in progress: calculates the shape and latitudinal/longitudinal extent of the mountain polygons. Not used in the published papers.

### Julia source files
* `World richness map.jl`             : Calculates total vertebrate richness in each 1x1 lat-long grid cell, fits an ordinary least-squares regression of richness on mean annual temperature, annual precipitation and Wallace realm, and maps the residuals (HE Fig. 2B).
* `Climate data.jl`                   : Extracts the temperature and precipitation values of all mountain regions, Amazonia and the Cerrado (using `RCall`), and plots the climate space (temperature-precipitation values) of these regions on top of the global climate space. These point distributions are the basis of HE Fig. 5B, where the outlines were then drawn by hand. Also contains exploratory plots of convex hulls of the climate space of all mountain regions. Needs the files saved by `Summarize climatic variables.R`.


## Analytical workflow:
The analytical workflow followed this procedure:

The first steps occur before using the codes presented here.

1. Delineate the mountain regions of the world (see Rahbek et al. 2019, Mountain Regions of the World).

2. Generate 1x1 lat-long presence-absence matrices of amphibians, birds and mammals, and overlay them with the mountain regions to get the mountain x species matrices.

3. Classify the bedrock geology of each mountain region and add it to `master.csv`.

The remaining steps use the codes presented here:

4. Calculate mountain and land area on the grid
  * Run `Calc_mountain_area_on_grid.R` (sources `Calculate grid cell area.R`)

5. Summarize the environmental variables for each mountain region
  * Run `Summarize climatic variables.R`

6. Species analyses and HE Figs 1 and 3
  * Run `Species basic analyses.R` up to saving `summarized species.RData`
  * Run `Calc_species_polygon_on_mountain.R`
  * Run the remainder of `Species basic analyses.R`

7. Plot HE Fig. 2B
  * Run `World richness map.jl`

8. Plot HE Fig. 4
  * Run `Figure 2 - Residuals Scatterplots.R`

9. Plot HE Fig. 5B
  * Run `Figure 4 - Climate space.R`
  * Run `Climate data.jl`
  * Draw the outlines of the regional point distributions by hand

10. Plot BMB Fig. 2
  * Set all branch lengths of the phylogenies to 1
  * Run `basal_derived.R`

11. Plot BMB Fig. 3
  * Run `Figure 3 - Geology Boxplots.R`
  * Map the geological variables in `master.csv` with `makefigures` (Fig. 3A-B)
