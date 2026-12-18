
#Put the introduction here, and a reminder to put the code to add to the master table


# This is a general format and method to extract data for the mountain workshop
library(rgdal)
library(raster)

mountain_layer <- function(rast, mountain){

  primary_list <- lapply(1:nrow(mountain), function(mt){
    cat(paste("mountain number", mt, "\n"))
    tmp <- crop(rast, extent(mountain[mt,]))
    tmp <- mask(tmp, mountain[mt,])
    tmp
  })

  meanvar = sapply(primary_list, function(rst) mean(getValues(rst), na.rm = T))
  names(meanvar) <- mountplot$Name
  
  sumvar = sapply(primary_list, function(rst) sum(getValues(rst), na.rm = T))
  names(sumvar) <- mountplot$Name
  
  sdvar = sapply(primary_list, function(rst) sd(getValues(rst), na.rm = T))
  names(sdvar) <- mountplot$Name
  
  #total_map = stackApply(stck, 1, sum, na.rm = T)
  
  list(zoomed = primary_list, meanvar = meanvar, sumvar = sumvar, sdvar = sdvar) #,stacked = stck, total_map = total_map)
}

showvar <- function(mount_layer){
  par(mfrow = c(1,2))
  mt <- sample(seq_along(mount_layer$zoomed),1)
  mtval <- mount_layer$zoomed[[mt]]
  hist(getValues(mtval), main = master$Name[mt])
  abline(v = mount_layer$meanvar[mt], col = "blue", lty = 2)  
  plot(mtval, col = nodiv:::custom_palette("redblue"))
  par(mfrow = c(1,1))
  mt
}



load("Mountain polygons/plotting_polygons.RData")
load("Mountain polygons/analysis_polygons.RData")
source('R code/Plotting functions.R')

# Get the mean conversion values
nonprimary <- raster("Climatic data/Land conversion/nonprimary2010.grd")
nonprimary[getValues(nonprimary) == 0] <- NA
proj4string(nonprimary) <- CRS("+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0")
nonprimary <- projectRaster(nonprimary, crs = CRS(proj4string(mount)))

nonprim <- mountain_layer(nonprimary, mount) #in this case I use the plotting polygons, which are in the right projection already

## I can also do the conversion in the projected data - in this case Cyprus seems to look like it gets the wrong value
#nonprimary_alber <- projectRaster(nonprimary, crs = CRS(proj4string(mount)))
#nonprim_alber <- mountain_layer(nonprimary_alber, mount) #in this case I use the plotting polygons, which are in the right projection already

write.csv(nonprim$meanvar, "Climatic data/mean_conversion.csv")

save(nonprim, file = "Climatic data/landuse conversion from primary.RData")

#plot the results

plot_mount_color(nonprim$meanvar, col = "jet")



# Mean NPP
NPP <- raster("Climatic data/NPP/MOD17A3_Science_NPP_mean_00_14.tif")
NAvalue(NPP) = 65535
NPP <- projectRaster(NPP, crs = CRS(proj4string(mount)))
NetPrim = mountain_layer(NPP, mount)
plot_mount_color(NetPrim$meanvar, col = "jet")

# Plot NPP for comparison
pdf("Figures/TotalNPP.pdf", width = 16, height = 7)
plot(NPP, col = nodiv:::custom_palette("jet"))
dev.off()

save(NetPrim, file = "Climatic data/NetPrim.RData")

  
Pop <- raster("Climatic data/human population/gpw-v4-population-count-adjusted-to-2015-unwpp-country-totals_2010.tif")
Pop <- projectRaster(Pop, crs = CRS(proj4string(mount)))
inmP <- mask(Pop, mount)
outmP <- mask(Pop, mount, inverse = T)
Population = mountain_layer(Pop, mount)
gr <- aggregate(Pop, 120, sum)
cd = coordinates(gr)
cd <- data.frame(cd)
cd$pop <- getValues(gr)
cd <- cd[!is.na(cd$pop),]
cd$site <- paste(cd$x, cd$y)

save(Population, file = "Climatic data/Population.RData")
save(inmP, outmP, file = "inoutPopulation.RData") # the Population inside and outside mountaint
save(gr, cd, file = "population_1deg.RData")

temp <- raster("Climatic data/10MinuteTempPrec/bio1.bil")
temp <- projectRaster(temp, crs = CRS(proj4string(mount)))
inmt <- mask(temp, mount)
outmt <- mask(temp, mount, inverse = T)
tempmount <- mountain_layer(temp, mount)

prec <- raster("Climatic data/10MinuteTempPrec/bio12.bil")
prec <- projectRaster(prec, crs = CRS(proj4string(mount)))
inmpr <- mask(prec, mount)
outmpr <- mask(prec, mount, inverse = T)
precmount <- mountain_layer(prec, mount)

save(tempmount, precmount, file = "Climatic data/tempprec.RData")
save(inmt, outmt, inmpr, outmpr, file = "inouttempprec.RData")


DEM1 <- raster("I:/SCIENCE-SNM-CMEC-CMEDISK/Digital Maps/DEM/GTOPO30/Altitude.img")

DEM <- projectRaster(DEM1, crs = CRS(proj4string(mount)))
TOPO = mountain_layer(DEM, mount) # changed to mountplot, as there were issues with projecting
plot_mount_color(TOPO$sdvar, col = "jet")

save(TOPO, file = "Climatic data/TOPO.RData")

topo_old = TOPO
minelev <- sapply(TOPO$zoomed, function(x)  min(getValues(x), na.rm = T))
maxelev <- sapply(TOPO$zoomed, function(x)  max(getValues(x), na.rm = T))
elevrange <- maxelev - minelev


master <- read.csv("master.csv", stringsAsFactors = F)
master$NPPmean <- NetPrim$meanvar
master$NPPsum <- NetPrim$sumvar
master$Population <- Population$sumvar
master$meantemp <- tempmount$meanvar
master$meanprec <- precmount$meanvar
master$nonprimaryland <- nonprim$meanvar
master$TopographicComplexity <- TOPO$sdvar
master$TopoRange <- elevrange
write.csv(master, "master.csv", row.names = F)



makefigures(Population$meanvar, "Population")
makefigures(log(Population$meanvar+0.0001), "log Population")
makefigures(NetPrim$meanvar, "NPP")
makefigures(nonprim$meanvar, "landuse")



###### Some further experiments

# The NPP in 2005, for comparison
NPP5 <- raster("Climatic data/NPP/MOD17A3_Science_NPP_2005.tif")
plot(NPP5, col = "rainbow")
plot(NPP5, col = rainbow(64))
max(NPP5)
NAvalue(NPP5) <- 65535
plot(NPP5, col = rainbow(64))

