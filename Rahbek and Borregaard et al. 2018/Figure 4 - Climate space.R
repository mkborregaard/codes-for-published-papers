# Plot the climate space figure
plot(getValues(outmt)/10, getValues(outmpr), pch = ".", col = "red", xlab = "Mean Annual Temperature", ylab = "Annual Precipitation")
points(getValues(inmt)/10, getValues(inmpr), pch = ".", col = "blue")
points(tempmount$meanvar/10, precmount$meanvar, pch = 21, bg = "green")

library(raster)
library(rgdal)
library(Cairo)
load("mountain polygons/mountplot.rdata")
cerr <- readOGR("Climatic Data","Export_Output_5")
ama <- readOGR("Climatic Data","Amazonia2")

Cairo("Location of Biomes.pdf", type = "pdf", width = 6, height = 7, units = "in")
plot(cerr, col = "grey82", border = NA)
plot(cerr[7,], add = T, col = "yellow2", border = NA)
plot(ama, add = T, col = "yellowgreen", border = NA)
plot(mountplot[86,], col = "mediumpurple", border = NA, add = T)
plot(mountplot[41,], add = T, col = "purple1", border = NA)
dev.off()


