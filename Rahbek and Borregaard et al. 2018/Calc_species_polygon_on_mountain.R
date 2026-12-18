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
get.ar <- function(sn,mtp){
 # print(sn)
  int <- gIntersection(mtp,spdata[spdata$binomial==sn,],byid=TRUE)
  if (length(int)==0) return(0)
  gArea(int)
}

get.area <- function(mt){
  cat(paste("mountain range", mt, "\n", sep = "\t"))
  mtpol <- mount[mount$Name == mt,]
  sapply(spnames, get.ar, mtp = mtpol)
}

# READ THE DATASETS

# mountains
mount <- readOGR("Mountain polygons", "CMEC_Mountains_EASE_2705_2016_new")
mount <- gBuffer(mount, byid = T, width = 0) #This is a hack to ensure that polygons are valid, taken from here: http://gis.stackexchange.com/questions/163445/r-solution-for-topologyexception-input-geom-1-is-invalid-self-intersection-er
mt.ids <- as.character(unique(mount$Name)) 

# shapefile grid
spdata_org <- readOGR("/Users/michael/Google Drev/Genetic diversity/Resubmission/Data/TERRESTRIAL_MAMMALS", "TERRESTRIAL_MAMMALS")
permitted <- which(spdata_org$origin %in% c(1, 2, 5) & spdata_org$presence %in% c(1, 2, 4, 5))
spdata <- spTransform(spdata_org,CRS(proj4string(mount)))
spdata <- spdata[permitted,]
spdata <- gBuffer(spdata, byid = T, width = 0)
# spdata <- gUnaryUnion(spdata, id = spdata$binomial) #at the moment this errors
spnames <- as.character(unique(spdata$binomial))

# DO CALCULATIONS

# Range area of species in this projection
total_mammal_range <- sapply(spnames, function(sn) {cat(paste(sn, "\n"));gArea(spdata[spdata$binomial == sn,])})

# Area of each species in each mountain
mountain_mammal_overlap <- sapply(mt.ids, get.area) #This here needs to be divided with the total area (allareas) - and then we will recalculater areas based on the full global area function.
colnames(mountain_mammal_overlap) <- mt.ids
rownames(mountain_mammal_overlap)  <- spnames

load("~/Google Drev/Mountain project/New Polygons/Species in mountains/summarized species.RData")
ournames <- names(summarized_mammals$mountain_range)
mountain_mammal_overlap <- mountain_mammal_overlap[match(gsub("[.]", " ", ournames), spnames),]

mountain_mammal_range <- rowSums(mountain_mammal_overlap)
mammal_prop_range <- mountain_mammal_range / total_mammal_range

polygonPA_mammal <- mountain_mammal_overlap > 0.01
mammal_polyrichness <- colSums(polygonPA_mammal)

save(total_mammal_range, mountain_mammal_overlap, mountain_mammal_range, mammal_prop_range, polygonPA_mammal, mammal_polyrichness, file = "mammals in mountains polygons.RData")

plot_mount_color(mammal_polyrichness, col = "jet")
