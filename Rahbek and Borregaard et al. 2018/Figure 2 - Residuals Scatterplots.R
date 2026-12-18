
source("R code/Plotting functions.R")
master <- read.csv("master.csv", stringsAsFactors = FALSE)

colorscale <- latitude.colors()[as.numeric(as.factor(master$Latitud.Band))]
sizes <- sqrt(master$NewArea)/400
sizes[sizes < 0.7] <- 0.7

library(Cairo)

residualplot <- function(xval, yval, title, family = gaussian, type = "response", zlim = NULL, topdf = TRUE, ...)
{
  mod <- glm(yval ~ xval, data = master, family = family)
  res <- residuals(mod, type = type)
  if(is.null(zlim))
    zlim = c(-max(abs(res), na.rm = T), max(abs(res), na.rm = T))
  if(topdf)
    pdf(paste(title, ".pdf", sep = ""), width = 16, height = 7)
  plot_mount_color(res, col = "redblue", n = 18, zlim = zlim, background = "darkgrey", bordercolor = NA, ...)
  
  if(topdf) dev.off()
  invisible(res)
}


Cairo("Figures/Figure 2.G Richness Area.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(NewArea, totrich, xlab = "Area of mountain range", log = "x", ylab = "Vertebrate richness", pch = 16, col = colorscale, cex.axis = 1.1, cex.lab = 1.3))
trendlines(master$NewArea, master$totrich, master$Latitud.Band, family = poisson(), cols = latitude.colors(), logx = T)
trendline(master$NewArea, master$totrich, family = poisson(), col = "black", logx = T)
dev.off()   


Cairo("Figures/Figure 2.H Richness NPP.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(NPPsum, totrich, cex = sizes, xlab = "Total NPP in mountain range", log = "x", ylab = "Vertebrate richness", pch = 16, col = colorscale, cex.axis = 1.1, cex.lab = 1.3))
trendlines(master$NPPsum, master$totrich, master$Latitud.Band, family = poisson(), cols = latitude.colors(), logx = T)
trendline(master$NPPsum, master$totrich, family = poisson(), col = "black", logx = T)
dev.off()   

Cairo("Figures/Figure 2.I Richness Topography.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(master$TopographicComplexity, totrich, log = "x", cex = sizes, xlab = expression("Topographic complexity ("*sigma["Elevation"]*")"), ylab = "Vertebrate richness", pch = 16, col = colorscale, cex.axis = 1.1, cex.lab = 1.3))
trendlines(master$TopographicComplexity, master$totrich, master$Latitud.Band, family = poisson(), cols = latitude.colors(), logx = T)
trendline(master$TopographicComplexity, master$totrich, family = poisson(), col = "black", logx = T)
dev.off()   



Cairo("Figures/Figure 2.K SmallRanged Area.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(NewArea, totsmall, xlab = "Area of mountain range", log = "x", ylab = "Richness of small-ranged species", pch = 16, col = colorscale, cex.axis = 1.1, cex.lab = 1.3))
trendlines(master$NewArea, master$totsmall, master$Latitud.Band, family = poisson(), cols = latitude.colors(), logx = T)
trendline(master$NewArea, master$totsmall, family = poisson(), col = "black", logx = T)
dev.off()   


Cairo("Figures/Figure 2.L SmallRanged NPP.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(NPPsum, totsmall, cex = sizes, xlab = "Total NPP in mountain range", log = "x", ylab = "Richness of small-ranged species", pch = 16, col = colorscale, cex.axis = 1.1, cex.lab = 1.3))
trendlines(master$NPPsum, master$totsmall, master$Latitud.Band, family = poisson(), cols = latitude.colors(), logx = T)
trendline(master$NPPsum, master$totsmall, family = poisson(), col = "black", logx = T)
dev.off()   

Cairo("Figures/Figure 2.M SmallRanged Topography.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(master$TopographicComplexity, totsmall, log = "x", cex = sizes, xlab = expression("Topographic complexity ("*sigma["Elevation"]*")"), ylab = "Richness of small-ranged species", pch = 16, col = colorscale, cex.axis = 1.1, cex.lab = 1.3))
trendlines(master$TopographicComplexity, master$totsmall, master$Latitud.Band, family = poisson(), cols = latitude.colors(), logx = T)
trendline(master$TopographicComplexity, master$totsmall, family = poisson(), col = "black", logx = T)
dev.off()   





residualplot(log10(master$NewArea), master$totrich, "Deviance residuals of richness on log area", poisson, "deviance", zlim = c(-60, 60))
residualplot(log10(master$NPPsum), master$totrich, "Deviance residuals of richness on log total NPP", poisson, "deviance", zlim = c(-60, 60))
residualplot(log10(master$TopographicComplexity), master$totrich, "Deviance residuals of richness on log topography", poisson, "deviance", zlim = c(-60, 60))
residualplot(log10(master$NewArea), master$totsmall, "Deviance residuals of smallranged on log area", poisson, "deviance", zlim = c(-46, 46))
residualplot(log10(master$NPPsum), master$totsmall, "Deviance residuals of smallranged on log total NPP", poisson, "deviance", zlim = c(-46, 46))
residualplot(log10(master$TopographicComplexity), master$totsmall, "Deviance residuals of smallranged on log topography", poisson, "deviance", zlim = c(-46, 46))








