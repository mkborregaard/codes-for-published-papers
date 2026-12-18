
source("R code/Plotting functions.R")
master <- read.csv("master.csv", stringsAsFactors = FALSE)


colorscale <- latitude.colors()[as.numeric(as.factor(master$Latitud.Band))]
sizes <- sqrt(master$NewArea)/400
sizes[sizes < 0.7] <- 0.7

islspch <- c(16,17)[master$Island + 1]

library(Cairo)

Cairo("Figures/Figure 1.6 Richness NPP3.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(NPPsum, totrich, log = "xy", cex = sizes, xlab = "total NPP in mountain range", ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(master$NPPsum, master$totrich, master$Latitud.Band, family = gaussian, cols = latitude.colors(), logx = T, logy = T)
dev.off()   

Cairo("Figures/Figure 1.7 Richness Topography3.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(master$TopographicComplexity, totrich, log = "xy", cex = sizes, xlab = expression("Topographic complexity ("*sigma["Elevation"]*")"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(master$TopographicComplexity, master$totrich, master$Latitud.Band, family = gaussian, cols = latitude.colors(), logx = T, logy = T)
dev.off()   




# Figures with statistics for the depicted relationships

#########################################################################
# PANEL 1.5 - SPECIES_AREA_CURVE
# we use gls as there appears to be different variances in the different climate bands
library(nlme)

fig1mod <- gls(log10(totrich) ~ log10(NewArea) * factor(Latitud.Band), data = master)
fig1modvar <- gls(log10(totrich) ~ log10(NewArea) * factor(Latitud.Band), data = master, weights = varIdent(form = ~1|Latitud.Band))

anova(fig1mod, fig1modvar) #it is clear that the model with the varying variance is best.
summary(fig1modvar)
anova(fig1modvar) # The final ANOVA table

# Denom. DF: 128 
# numDF   F-value p-value
# (Intercept)                             1 14585.680  <.0001
# log10(NewArea)                          1    78.380  <.0001
# factor(Latitud.Band)                    2    59.354  <.0001
# log10(NewArea):factor(Latitud.Band)     2     3.534  0.0321

# The figure uses the prediction from this model for the trendlines

Cairo("Figures/Figure 1.5 Richness Area4.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(NewArea, totrich, log="xy", yaxp = c(1,5,2), xaxp = c(1,5,2), xlab = "Area", ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines_fs(master$NewArea, 10^predict(fig1modvar), master$Latitud.Band, cols = latitude.colors())
dev.off()    

#########################################################################

# PANEL 1.6 - SPECIES_PRODUCTIVITY
# Inspect the distribution of topographic complexity
par(mfrow = c(1,2))
hist(master$NPPsum)
hist(log10(master$NPPsum))
par(mfrow = c(1,1))
# TC should be log-transformed

# Intercorrelation is quite high
cor(log10(master$NewArea), log10(master$NPPsum))
# 0.640278 #
# But lower for mean NPP
cor(log10(master$NewArea), log10(master$NPPmean))
# -0.2978113

# The original model for NPPsum
fig2mod <- gls(log10(totrich) ~ log10(NewArea) * factor(Latitud.Band) + log10(NPPsum), data = master, method = 'ML')
fig2modbig <- gls(log10(totrich) ~ log10(NewArea) * factor(Latitud.Band) + log10(NPPsum) + log10(NPPsum):log10(NewArea), data = master, method = 'ML')
anova(fig2mod, fig2modbig) # it prefers the smaller


# I prefer the model for NPPmean
fig2modalt1<- gls(log10(totrich) ~ log10(NewArea) * factor(Latitud.Band) + NPPmean, data = master, method = 'ML')
fig2modalt2 <- gls(log10(totrich) ~ log10(NewArea) + factor(Latitud.Band) + NPPmean + log10(NewArea):NPPmean , data = master, method = 'ML')
fig2modaltvar <- gls(log10(totrich) ~ log10(NewArea) + factor(Latitud.Band) + NPPmean + log10(NewArea):NPPmean , data = master, method = 'ML', weights = varIdent(form = ~1|Latitud.Band) )

# For plotting, I use a simplified version that gives 3 straigth colored lines
fig2modplot <- gls(log10(totrich) ~ factor(Latitud.Band) * NPPmean, data = master, method = 'ML', weights = varIdent(form = ~1|Latitud.Band) )

anova(fig2modalt1, fig2modalt2, fig2modaltvar) # The big model with the varying variance is preferred
# Model df      AIC      BIC    logLik   Test  L.Ratio p-value
# fig2modalt1       1  8 35.99957 59.18229 -9.999783                        
# fig2modalt2       2  7 31.89597 52.18084 -8.947983 1 vs 2 2.103601  0.1470
# fig2modaltvar     3  9 27.39769 53.47825 -4.698845 2 vs 3 8.498276  0.0143

plot(fig2mod)  # the model looks sensible

summary(fig2modaltvar)
anova(fig2modaltvar)  #There is a slight effect of NPP as an interaction with area
# Denom. DF: 128 
# numDF   F-value p-value
# (Intercept)                1 15658.156  <.0001
# log10(NewArea)             1    84.176  <.0001
# factor(Latitud.Band)       2    63.518  <.0001
# NPPmean                    1     1.834  0.1781
# log10(NewArea):NPPmean     1    13.037  0.0004

# Doing the simpler plot
Cairo("Figures/Figure 1.6 Richness NPP4.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(NPPmean, totrich, log = "y", cex = sizes, xlab = "Mean NPP across mountain range", ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines_fs(master$NPPmean, 10^predict(fig2modplot), master$Latitud.Band, cols = latitude.colors())
dev.off()   

#############################################################################


# PANEL 1.7 - SPECIES_TOPOGRAPHY

par(mfrow = c(1,2))
hist(master$TopographicComplexity)
hist(log10(master$TopographicComplexity))
# TC should be log-transformed

# Intercorrelation is quite high
cor(log10(master$NewArea), log10(master$TopographicComplexity))
# 0.422984

fig3mod <- gls(log10(totrich) ~ log10(NewArea) * factor(Latitud.Band) + log10(TopographicComplexity), data = master, method = 'ML')
fig3modvar <- gls(log10(totrich) ~ log10(NewArea) * factor(Latitud.Band)  + log10(TopographicComplexity), data = master, weights = varIdent(form = ~1|Latitud.Band), method = 'ML')
fig3modvarbig <- gls(log10(totrich) ~ log10(NewArea) * factor(Latitud.Band) + log10(TopographicComplexity) + log10(TopographicComplexity):log10(NewArea), data = master, weights = varIdent(form = ~1|Latitud.Band), method = 'ML')
anova(fig3mod, fig3modvar, fig3modvarbig) #the big model is best, and cannot be reduced further

summary(fig3modvarbig)
anova(fig3modvarbig) 

plot(fig3modvarbig)
# If I include an interaction between topography and area, everything becomes significant, but without it, topograph loses its impact

Cairo("Figures/Figure 1.7 Richness Topography4.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(master$TopographicComplexity, totrich, log = "xy", cex = sizes, xlab = expression("Topographic complexity ("*sigma["Elevation"]*")"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(master$TopographicComplexity, master$totrich, master$Latitud.Band, family = gaussian, cols = latitude.colors(), logx = T, logy = T)
dev.off()   






# Figures in semilog and other experiments



Cairo("Figures/Figure 1.5 Richness Area3.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(NewArea, totrich, log="xy", yaxp = c(1,5,2), xaxp = c(1,5,2), xlab = "Area", ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(master$NewArea, master$totrich, master$Latitud.Band, family = gaussian, cols = latitude.colors(), logx = T, logy = T)
dev.off()     


Cairo("Figures/Figure 1.5 Richness Area.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(log10(NewArea), totrich, xlab = expression("log"[10]*" Area"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(log10(master$NewArea), master$totrich, master$Latitud.Band, family = poisson, cols = latitude.colors())
dev.off()     


Cairo("Figures/Figure 1.6 Richness NPP.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(log10(NPPsum), totrich, cex = sizes, xlab = expression("log"[10]*" total NPP in mountain range"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(log10(master$NPPsum), master$totrich, master$Latitud.Band, family = poisson, cols = latitude.colors())
dev.off()   

Cairo("Figures/Figure 1.7 Richness Topography.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(master$TopographicComplexity, totrich, cex = sizes, xlab = expression("Topographic complexity ("*sigma["Elevation"]*")"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(master$TopographicComplexity, master$totrich, master$Latitud.Band, family = poisson, cols = latitude.colors())
dev.off()   


Cairo("Figures/Figure 1.6 Richness NPP2.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(log10(NPPsum), totrich, xlab = expression("log"[10]*" total NPP in mountain range"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(log10(master$NPPsum), master$totrich, master$Latitud.Band, family = poisson, cols = latitude.colors())
dev.off()   

Cairo("Figures/Figure 1.7 Richness Topography2.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(master$TopographicComplexity, totrich, xlab = expression("Topographic complexity ("*sigma["Elevation"]*")"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(master$TopographicComplexity, master$totrich, master$Latitud.Band, family = poisson, cols = latitude.colors())
dev.off()   

Cairo("Figures/Figure 1.6 Richness NPP3.pdf", type = "pdf", units = "in", width = 7.5, height = 6)
with(master, plot(log10(NPPmean), totrich, cex = sizes, xlab = expression("log"[10]*" mean NPP in mountain range"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(log10(master$NPPmean), master$totrich, master$Latitud.Band, family = poisson, cols = latitude.colors())
dev.off()  



#Further NPP experiments


# NPP richness on logged scales
with(master, plot(log10(NPPsum), log10(totrich), cex = sizes, xlab = expression("log"[10]*" total NPP in mountain range"), ylab = "Vertebrate richness", pch = 16, col = colorscale))
trendlines(log10(master$NPPsum), log10(master$totrich), master$Latitud.Band, family = gaussian, cols = latitude.colors())

# Area NPP names
with(master, plot(log10(NewArea), log10(NPPsum), col = "white", bg = colorscale, pch = 21, cex = 1.4))
with(master, text(log10(NewArea), log10(NPPsum), Name, cex = 0.5, pos = 1))


