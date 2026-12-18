#################################################
# Data analysis
#
# Work in progress: code to calculate the 
# shape and such of mountain polygons
#################################################

# Still needing the code to add this to the master table

library(rgeos)
library(rgdal)
library(sp)

load("../Mountains polygons/analysis_polygons.RData")

getedge <- function(shape){ #shape is one 'row' from mount
  
  sk <- shape@polygons[[1]]@Polygons
  ll <- lapply(sk, function(i) i@coords)
  pt <- do.call(rbind, ll)
  pt
}
 

# Not working yet for all polygons

polygonshape <- sapply(1:nrow(mount), function(mt) {
  edge <- getedge(mount[mt,]) #get the edge
  dists <- gDistance(SpatialPoints(edge, CRS(proj4string(mount))), gCentroid(mount[mt,], byid = T), byid = T) # get the distances between points
  circarea <- pi*(dists[which.max(dists)]^2) # calculate the area of the smallest circle intersecting those points
  gArea(mount[mt,], byid = T)/circarea # relate to the actual area
})

latlong <- sapply(1:nrow(mountplot), function (mt){
  edge <- getedge(mountplot[mt,])
  minlat = min(edge[,2])
  maxlat = max(edge[,2])
  minlon <- min(edge[,1])
  maxlon <- max(edge[,1])
  latextent <- maxlat - minlat
  lonextent <- maxlon - minlon
  longlat_ratio <- lonextent - latextent
  c(minlat, maxlat, minlon, maxlon, latextent, lonextent, longlat_ratio)
})                          

latlong <- data.frame(t(latlong))
rownames(latlong) <- mountplot$Name
names(latlong) <- c("minLat", "maxLat", "minLon", "maxLon", "extentLat", "extentLon", "longlat_ratio")


gc <- gCentroid(mountplot, byid = T)
latlong$centroidLat <- coordinates(gc)[,2]
latlong$centroidLon <- coordinates(gc)[,1]

latlong$shape <- polygonshape
