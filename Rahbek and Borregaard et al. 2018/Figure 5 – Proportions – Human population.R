
source("R code/Plotting functions.R")
master <- read.csv("master.csv", stringsAsFactors = FALSE)

colorscale <- latitude.colors()[as.numeric(as.factor(master$Latitud.Band))]
sizes <- sqrt(master$NewArea)/350
sizes[sizes < 0.9] <- 0.9

sizes2 <- sqrt(master$totrich)/15

Cairo("Figures/Figure 5.3_1 LandConversion Population.pdf", type = "pdf", units = "in", width = 7.5, height = 7.5) # height was 6
with(master, plot(nonprimaryland, Population, cex = sizes, log = "y", bg = colorscale, col = "white", pch = 21, ylim = c(500, 120000000), xlab = "Land Conversion"))
dev.off()

Cairo("Figures/Figure 5.3_test LandConversion Population.pdf", type = "pdf", units = "in", width = 7.5, height = 7.5)
with(master, plot(nonprimaryland, Population, cex = sizes2, log = "y", bg = colorscale, col = "white", pch = 21, ylim = c(500, 120000000), xlab = "Land Conversion"))
points(2:4/10, rep(1000,3), cex = )
dev.off()



## Population
load("inoutPopulation.RData")
print(sum(getValues(outmP), na.rm = T))
# 4797657058
print(sum(getValues(inmP), na.rm = T))
# 1398533457      
# 22.57086 % of the world's population lives in mountains.    
      
