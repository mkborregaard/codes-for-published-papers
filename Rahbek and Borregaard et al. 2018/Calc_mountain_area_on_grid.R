##################################################
# Data extraction
#
# Code to generate the polygons for the mountains, 
# coastline and grid, and to cross the mountains 
# with the grid
#
###################################################


library(rgeos)    # for gIntersection(...), etc.
library(rgdal)    # for readOGR(...)
library(raster)

# FUNCTIONS FOR CALCULATING AREA
get.ar <- function(gr,mtp){
  int <- gIntersection(mtp,grid[grid$WorldMapID == gr,],byid = TRUE)
  if (length(int) == 0) return(0)
  gArea(int)
}

get.area <- function(mt){
  cat(paste("mountain range", mt, "\n", sep = "\t"))
  mtpol <- mount[mount$Name == mt,]
  res <- numeric(length(wm.ids))
  bb <- bbox(mtpol) + rbind(c(-180000,180000), c(-180000, 180000))
  cd <- coordinates(grid)
  rels <- which(cd[,1] > bb[1,1] & cd[,1] < bb[1,2] & cd[,2] > bb[2,1] & cd[,2] < bb[2,2])
  tmp <- sapply(wm.ids[rels], get.ar, mtp = mtpol)
  res[rels] <- tmp
  res
}

# READ THE DATASETS

# mountains
mount <- readOGR("Mountain polygons", "CMEC_Mountains_EASE_2705_2016_new")
mount <- gBuffer(mount, byid = T, width = 0) #This is a hack to ensure that polygons are valid, taken from here: http://gis.stackexchange.com/questions/163445/r-solution-for-topologyexception-input-geom-1-is-invalid-self-intersection-er
mt.ids <- unique(mount@data$Name) 

# shapefile grid
grid_org <- readOGR("Grid shapefile", "GlobalWorldMapGrid")
grid <- spTransform(grid_org,CRS(proj4string(mount)))
grid <- grid[!is.na(grid@data$WorldMapID),]
wm.ids <- grid@data$WorldMapID

# world coast
coast_org <- readOGR("Grid shapefile", "World_coast")
cext <- extent(coast_org)
cext[3] <- -60
coast_org <- crop(coast_org, cext)
coast <- spTransform(coast_org,CRS(proj4string(mount)))

save(mount, grid, coast, file = "Mountain polygons/analysis_polygons.RData")

# Also create the objects for plotting
coastplot <- readOGR("Grid shapefile", "Land15M_dis")
cext <- extent(coastplot)
cext[3] <- -60
coastplot <- crop(coastplot, cext)
mountplot <- spTransform(mount, CRS("+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0 "))
gridplot <- spTransform(grid_org, CRS("+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0 "))
coastplot <- spTransform(coastplot, CRS("+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0 "))

save(mountplot, gridplot, coastplot, file = "Mountain polygons/plotting_polygons.RData")

# DO CALCULATIONS

# Area of each grid cell in this projection
allareas <- sapply(wm.ids, function(gr) {cat(paste(gr, "\n"));gArea(grid[grid$WorldMapID == gr,])})

# Area of landmass in each grid cell in this projection
landareas <- sapply(wm.ids, function(gr) {cat(paste(gr, "\n"));get.ar(gr, coast)}) #this takes several hours to run

# Area of each mountain in each grid cell
mountareas <- sapply(mt.ids, get.area) #This here needs to be divided with the total area (allareas) - and then we will recalculater areas based on the full global area function.

landprop <- landareas / allareas

# Proportion of each mountain in each grid cell
mountprop <- mountareas / allareas   # This file is key - it is the one that we will use to extract the distributions.
hist(mountprop[mountprop > 0])

colnames(mountprop) <- mt.ids
rownames(mountprop)  <- wm.ids

cell_mountainarea <- rowSums(mountareas)
mountain_size <- colSums(mountareas)

mtcoords <- data.frame(WorldMapID = wm.ids, X = coordinates(grid)[,1], Y = coordinates(grid)[,2])
save(allareas, mountprop, landprop, cell_mountainarea, mountain_size, mtcoords, file = "../Mountain geography/mountain_area.RData")



#NOTE: I can use rgeos::gSimplify to simplify the polygons prior to calculating areas.


# ALTERNATIVE (more exact?) AREA CALCULATION
# Real areas of grid cells based on globe
source("Calculate grid cell area.R")
actualareas <- latareas(0.0001)
actualareas <- as.vector(actualareas[match(abs(gridplot@data$Centroid_Y), names(actualareas))])

landareas <- landprop * actualareas
mountareas <- mountprop * actualareas
cell_mountainarea <- rowSums(mountareas)
mountain_size <- colSums(mountareas)
save(mountprop, landprop, actualareas, landareas, mountareas, cell_mountainarea, mountain_size, mtcoords, file = "../Mountain geography/mountain_alternative_area.RData")

master <- mount@data
master$NewArea <- mountain_size
write.csv(master, "../master.csv", row.names = F)

# Total Earth Area
sum(landareas)
# 133,087,771 km2   # check this - the official number is 148,940,000 km2 - is there a mistake somewhere?

# Total Mountain Area
sum(mountareas)
# 33,043,607 km2

# Total mountain proportion
sum(mountareas) / sum(landareas)
# 0.2483

# Total land grid cells
sum(landareas > 0)
# 17549 - we have 17819 grid cells in the data set, but according to our GIS map they have no land

# Total mountain grid cells
ismtcell <- ifelse(mountprop > 0.05, 1, 0)  # The 0.05 is a magic number, that can be changed
mountcells <- apply(ismtcell, 1, max)
sum(mountcells)
# 6042
# this equals 34.43% of our grid cells with land in them


#Size difference of the Amazon
ama <- readOGR("Climatic Data","Amazonia2")
load("~/Dropbox/Mountain project/New Polygons/Mountain polygons/analysis_polygons.RData")
amaproj <- spTransform(ama, proj4string(mount))
gArea(amaproj) / gArea(mount[86,])
names(summarized_birds)

