##################################################
# Data analysis
#
# Code to summarise metrics such as species
# richness and endemism, apply it to the 
# mountains and do the plots
#
###################################################

#requires the species_in_mountains
ismtcell <- ifelse(mountprop > 0.05, 1, 0)  # The 0.05 is a magic number, that can be changed
mountcells <- apply(ismtcell, 1, max)



source("Plotting functions.R")

polygon_endemics <- function(specs){
  mtocc <- t(specs$PA) %*% ismtcell
  prop_in_polygon <- mtocc / specs$total_range_grid
  numendemics <- colSums(prop_in_polygon > 0.9, na.rm = T)
  numendemics
}


summarize_species <- function(speciesdata)
{
  ret <- list()

  # Total species
  ret$total_species <- sum(apply(speciesdata$PA, 2, max))
  # 5162 mammals
  cat(paste("Total species number: ", ret$total_species, "\n", sep = ""))
  # Mountain species
  ret$mountain_species <- sum(apply(speciesdata$MT, 2, max))
  # 4648 mammals
  cat(paste("Mountain species number: ", ret$mountain_species, "\n", sep = ""))
  
  ret$total_range <- colSums(speciesdata$PA)
  ret$mountain_range <- colSums(speciesdata$PA * mountcells)
  
  ret$area_range <- colSums(speciesdata$PA * landareas)
  ret$mountain_area <- colSums(speciesdata$PA * cell_mountainarea) 
  
  is_mountain_endemic <- ifelse(ret$mountain_range / ret$total_range > 0.9, 1, 0) # The 0.9 is a magic number 
  is_mountain_endemic_area <- ifelse(ret$mountain_area / ret$area_range > 0.9, 1, 0) # The 0.9 is a magic number 

  ret$species_richness <- rowSums(speciesdata$MT)
  ret$endemics_richness <- rowSums(t(t(speciesdata$MT) * is_mountain_endemic), na.rm = T)  #I can also do all those that are endemic to a single mountain, instead of to mountains as such

  rangequarts <- quantile(ret$total_range, 0:4/4)
  is_smallranged <- ret$total_range <= rangequarts[2]
  ret$smallrange_richness <- rowSums(t(t(speciesdata$MT) * is_smallranged))

  ret$polygon_endemics <- polygon_endemics(speciesdata)

  ret
}

area_probs <- function(areavec){
  cat(deparse(substitute(areavec))); cat("\n") 
  ar <- na.omit(areavec)
  areaprobs = c(sum(ar <= 0.1), sum(ar <= 0.25 & ar > 0.1), sum(ar > 0.25 & ar < 0.75), sum(ar >= 0.75 & ar < 0.9), sum(ar >= 0.9))
  
  cat("Species with:\n")  
  cat(paste("\t> 90% area in lowlands:", areaprobs[1], "\n"))
  cat(paste("\t> 75% area in lowlands:",areaprobs[2], "\n"))
  cat(paste("\t> 75% area in highlands:", areaprobs[4], "\n"))
  cat(paste("\t> 90% area in highlands:", areaprobs[5], "\n"))
  cat(paste("\t the rest", areaprobs[3], "\n"))
  
  areaprobs
}

getcellarea <- function(summarized_speciesdata) area_probs(summarized_speciesdata$mountain_range / summarized_speciesdata$total_range)
getlandarea <- function(summarized_speciesdata) area_probs(summarized_speciesdata$mountain_area / summarized_speciesdata$area_range)

illustrate_species <- function(summarized_speciesdata){
  name <- deparse(substitute(summarized_speciesdata))
  name <- substr(name, 11, nchar(name))
  
  pdf(paste(name, "_mountain_proportion_area.pdf", sep = ""), width = 8, height = 5)
  hist(summarized_speciesdata$mountain_area / summarized_speciesdata$area_range, main = "", xlab = "proportion of range area in mountain") #it appears that some of our mountain grid cells are not in our 'land area' map, since some values > 1.
  dev.off()
  
  pdf(paste(name, "_mntn_prop_grid_cells.pdf", sep = ""), width = 8, height = 5)
  hist(summarized_speciesdata$mountain_range / summarized_speciesdata$total_range, main = "", xlab = "proportion of range in mountain grid cells")
  dev.off()
  
  makefigures(summarized_speciesdata$species_richness, paste(name," species richness"))
  makefigures(summarized_speciesdata$smallrange_richness, paste(name, "richness of smallest range quartile"))
  makefigures(summarized_speciesdata$polygon_endemics, paste(name, "richness of polygon_endemics"))
  
  polen <- summarized_speciesdata$polygon_endemics / summarized_speciesdata$species_richness
  polen[is.na(polen)] <- 0
  makefigures(polen, paste(name, "proportion of polygon_endemics"))
  
  makefigures(summarized_speciesdata$endemics_richness, paste(name, "mountain endemics"))
  makefigures(summarized_speciesdata$endemics_richness / summarized_speciesdata$species_richness, paste(name, " proportion endemics"))
  
  plot(summarized_speciesdata$endemics_richness ~ summarized_speciesdata$species_richness)
  abline(0,1)
}


summarized_mammals <- summarize_species(mammals)
# Total species number: 5162
# Mountain species number: 4649
# 1295 species have >90% of their grid cells in mountain regions
# 420 species have >90% of their land area in mountain regions

summarized_birds <- summarize_species(birds)
# Total species number: 10053
# Mountain species number: 9261
# 2119 species have >90% of their grid cells in mountain regions
# 579 species have >90% of their land area in mountain regions

summarized_amphibians <- summarize_species(amphibians)
# Total species number: 6110
# Mountain species number: 5488
# 3303 species have >90% of their grid cells in mountain regions
# 1443 species have >90% of their land area in mountain regions


save(summarized_mammals, summarized_birds, summarized_amphibians, file = "summarized species.RData")

illustrate_species(summarized_mammals)
illustrate_species(summarized_birds)
illustrate_species(summarized_amphibians)

# Summary figure - Figure 4

bar_figure <- function(...){
  dat <- rbind(...)
  dat <- apply(dat, 1, function(f) f/sum(f))
  barplot(dat, horiz = T, col = RColorBrewer::brewer.pal(5, "Greens"), border = NA)
}

#humans
load("population_1deg.RData")
mamgr <- mammals$grid
mamgr$site <- paste(mamgr$Long, mamgr$Lat)
population_grid <- cd[match(mamgr$site, cd$site),]
popmt<-sum(population_grid$pop[mountcells == 1], na.rm = T)
poplw<-sum(population_grid$pop[mountcells == 0], na.rm = T)
humanarea <- c(poplw, 0, 0, 0, popmt)

# on grid cells

birdcells <- getcellarea(summarized_birds)
mammalcells <- getcellarea(summarized_mammals)
amphcells <- getcellarea(summarized_amphbians)
cellarea <- c(sum(!mountcells)/length(mountcells), 0, 0, 0, sum(mountcells)/length(mountcells))

bar_figure(humanarea, amphcells, birdcells, mammalcells, cellarea)

# this number goes into the text
1 - (1170 + 752 + 809) / (summarized_birds$total_species + summarized_amphbians$total_species + summarized_mammals$total_species)

# on land area

birdarea <- getlandarea(summarized_birds)
mammalarea <- getlandarea(summarized_mammals)
ampharea <- getlandarea(summarized_amphbians)
landarea <- c((sum(landareas) - sum(mountareas))/sum(landareas), 0, 0, 0, sum(mountareas)/sum(landareas))

bar_figure(ampharea, birdarea, mammalarea)

#compare with polygons
load("mammals in mountains polygons.RData")
polygonarea <- area_probs(mammal_prop_range)
bar_figure(polygonarea, mammalarea, mammalcells)





## Summarize everything and add into the master sheet



summarize_total <- function(mam, bir, amph)
{
  ret <- lapply(list(mam, bir, amph), function(dat) data.frame(dat$species_richness, dat$endemics_richness, dat$endemics_richness / dat$species_richness, dat$smallrange_richness, dat$polygon_endemics, dat$polygon_endemics / dat$species_richness))
  name <- c("mammals", "birds", "amphibians")
  
  for(i in 1:3)
    names(ret[[i]]) <- paste(name[i], c("richness", "mont_endemics", "prop_mont_endemics","first_quartile", "poly_endemics", "prop_poly_endemics"), sep = "_")
  
  names(ret) <- name
  ret
}

summ <- summarize_total(summarized_mammals, summarized_birds, summarized_amphibians)
save(summ, file = "summarised_total.RData")



totrich <- summarized_mammals$species_richness + summarized_amphibians$species_richness + summarized_birds$species_richness
totend <- summarized_mammals$endemics_richness + summarized_amphibians$endemics_richness + summarized_birds$endemics_richness
meanpropend <- (summarized_mammals$endemics_richness/summarized_mammals$species_richness + summarized_amphibians$endemics_richness / summarized_amphibians$species_richness + summarized_birds$endemics_richness / summarized_birds$species_richness)/3
totsmall <- summarized_mammals$smallrange_richness + summarized_amphibians$smallrange_richness + summarized_birds$smallrange_richness
totpol <- summarized_mammals$polygon_endemics + summarized_amphibians$polygon_endemics + summarized_birds$polygon_endemics
meanproppol <- (summarized_mammals$polygon_endemics/summarized_mammals$species_richness + summarized_amphibians$polygon_endemics / summarized_amphibians$species_richness + summarized_birds$polygon_endemics / summarized_birds$species_richness)/3

makefigures(totrich, "Total richness")
makefigures(totend, "Total montane endemics")
makefigures(meanpropend, "Mean proportion of montane endemics")
makefigures(totsmall, "Total richness of first quartile in each class")
makefigures(totpol, "Total polygon endemics")
makefigures(meanproppol, "Mean proportion of polygon endemics")


#proportions in mountains
quart <- function(ra) ceiling(4*rank(ra)/length(ra))
smallones <- function(dat) (dat$mountain_range / dat$total_range)[quart(dat$total_range) == 1]
restricted_proportion <- function(small) sum(small == 1, na.rm = T) / length(small)
smallbirds <- smallones(summarized_birds)
smallmamms <- smallones(summarized_mammals)
smallamphs <- smallones(summarized_amphbians)
restricted_proportion(smallbirds)
restricted_proportion(smallmamms)
restricted_proportion(smallamphs)
restricted_proportion(c(smallbirds, smallmamms, smallamphs))

hist(smallmamms)

master <- read.csv("master.csv", stringsAsFactors = F)
for(i in 1:3)
  master <- data.frame(master, summ[[i]])

master$totrich <- totrich
master$totend <- totend
master$meanpropend <- meanpropend
master$totsmall <- totsmall
master$totpol <- totpol
master$meanproppol <- meanproppol

write.csv(master, "master.csv", row.names = F)
