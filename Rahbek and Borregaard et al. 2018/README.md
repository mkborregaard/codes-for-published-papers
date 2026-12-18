Analysis codes for the companion papers on mountain biodiversity
================================================================

**Humboldt's enigma: What causes global patterns of mountain biodiversity?**

Carsten Rahbek†, Michael K. Borregaard†, Robert K. Colwell, Bo Dalsgaard, Ben G. Holt, Naia Morueta-Holme, David Nogues-Bravo, Robert J. Whittaker & Jon Fjeldså

Science 365: 1108–1113, 2019. [doi:10.1126/science.aax0149](https://doi.org/10.1126/science.aax0149)

**Building mountain biodiversity: Geological and evolutionary processes**

Carsten Rahbek†, Michael K. Borregaard†, Alexandre Antonelli, Robert K. Colwell, Ben G. Holt, David Nogues-Bravo, Christian M. Ø. Rasmussen, Katherine Richardson, Minik T. Rosing, Robert J. Whittaker & Jon Fjeldså

Science 365: 1114–1119, 2019. [doi:10.1126/science.aax0151](https://doi.org/10.1126/science.aax0151)

† These authors contributed equally.

The two papers started as one project and share one analytical pipeline. This folder contains the codes for the analyses in both papers (HE = Humboldt's enigma, BMB = Building mountain biodiversity). No data files are included. Some file names use the figure numbers of the original combined manuscript; the published figure is given in the list below.

## Additional data
To run the codes, additional data is needed:

* Mountain regions : The shapefile of the 134 mountain regions, freely available at [Mountain Regions of the World](https://macroecology.ku.dk/resources/Mountain_Regions).
* Species data     : 1x1 lat-long distributions and phylogenies of amphibians, birds and mammals from Holt et al. (2013, Science 339: 74–78). **Note:** All branch lengths of the phylogenies were set to 1 before running `basal_derived.R`, so root distance is the number of nodes.
* Environmental data : NPP (MODIS MOD17A3), mean annual temperature and precipitation (WorldClim), elevation (GTOPO30), human population (GPW v4) and land conversion, as rasters.
* Geology          : The rock classes of each mountain region, compiled from [OneGeology](http://onegeology.com) and added by hand to `master.csv`.

## Code files
Most analyses and plotting were done in `R`; the global richness map and the climate space plot were made in `julia` (written for julia 0.6/1.0). All mountain-level variables are collected in `master.csv`, which is created by `Calc_mountain_area_on_grid.R` and extended by the following scripts.

### R source files (in expected order of use)
* `Calculate grid cell area.R`        : Functions for the true area of 1x1 lat-long grid cells.
* `Calc_mountain_area_on_grid.R`      : Calculates land and mountain area in each grid cell and creates `master.csv`.
* `Plotting functions.R`              : Functions for mapping values onto the mountain regions, and other plotting functions.
* `Summarize climatic variables.R`    : Summarizes the environmental rasters for each mountain region.
* `Species basic analyses.R`          : Calculates richness, mountain endemics and small-ranged species for each mountain region. Plots HE Fig. 1 and HE Fig. 3.
* `Calc_species_polygon_on_mountain.R`: Repeats the overlap for mammals with IUCN range polygons, as a check of the gridded data.
* `Figure 2 - Residuals Scatterplots.R` : Richness against area, NPP and topography, and maps of residuals (HE Fig. 4).
* `Figure 4 - Climate space.R`        : Climate space inside and outside mountains, and map of the regions in HE Fig. 5B.
* `basal_derived.R`                   : Richness of early divergent and recently derived species (BMB Fig. 2).
* `Figure 3 - Geology Boxplots.R`     : Richness against geological diversity (BMB Fig. 3C, boxplot version).
* `Figure 5 – Proportions – Human population.R` : Draft figure on human population, not in the published papers.
* `Polygon geography.R`               : Work in progress on the shape of mountain polygons, not used in the papers.

### Julia source files
* `World richness map.jl`             : Global richness and residuals from a climate model (HE Fig. 2B).
* `Climate data.jl`                   : Climate space of the mountain and lowland regions in HE Fig. 5B. The outlines in the figure were drawn by hand.

HE Fig. 5C was made by Ben G. Holt and is not included. BMB Fig. 3A-B are maps of the geology columns in `master.csv`, made with `makefigures` in `Plotting functions.R`.

## Analytical workflow:
1. Run `Calc_mountain_area_on_grid.R`
2. Run `Summarize climatic variables.R`
3. Run `Species basic analyses.R` (and `Calc_species_polygon_on_mountain.R`) for HE Figs 1 and 3
4. Run `World richness map.jl` for HE Fig. 2B
5. Run `Figure 2 - Residuals Scatterplots.R` for HE Fig. 4
6. Run `Figure 4 - Climate space.R` and `Climate data.jl` for HE Fig. 5B
7. Set phylogeny branch lengths to 1 and run `basal_derived.R` for BMB Fig. 2
8. Run `Figure 3 - Geology Boxplots.R` for BMB Fig. 3
