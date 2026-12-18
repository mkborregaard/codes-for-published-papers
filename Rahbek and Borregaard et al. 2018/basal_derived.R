library(ape)
library(phytools)


getrootdistance <- function(tree, MT){
  m <- data.frame(Node = tree$edge[,2], Height = nodeHeights(tree)[,2])
  m <- subset(m, Node <= Ntip(tree))
  m <- m[order(m$Node),]
  root_distance <- m$Height
  root_small <- root_distance < quantile(root_distance, 0.25)
  root_large <- root_distance > quantile(root_distance, 0.75)

  colnames(MT) <- gsub("\\.", "_", colnames(MT))
  MT <- MT[, match(tree$tip.label, colnames(MT))]
  richness <- rowSums(MT, na.rm = T)
  newb <- list(
    basal = rowSums(MT[,root_small], na.rm = T),#/richness, 
    derived = rowSums(MT[,root_large], na.rm = T)#/richness
  )
}

load("Mountain polygons/plotting_polygons.RData")
load("Mountain polygons/analysis_polygons.RData")
source('R code/Plotting functions.R')

bd <- read.tree("Species phylogenies/birds.tree")
am <- read.tree("Species phylogenies/amphibians.tree")
ma <- read.tree("Species phylogenies/mammals.tree")
load("Species in mountains/species in mountains.RData")

bird <- getrootdistance(bd, birds$MT)
amphib <- getrootdistance(am, amphibians$MT)
mamm <- getrootdistance(ma, mammals$MT)
der <- (bird$derived + mamm$derived + amphib$derived)
bas <- (bird$basal + mamm$basal + amphib$basal)

makefigures(bird$basal, "Bird_basal_richness")
makefigures(bird$derived, "Bird_derived_richness")
makefigures(mamm$basal, "Mammal_basal_richness")
makefigures(mamm$derived, "Mammal_derived_richness")
makefigures(amphib$basal, "Amphibian_basal_richness")
makefigures(amphib$derived, "Amphibian_derived_richness")
makefigures(bas, "Mean_basal_richness", zlim = c(1,559))
makefigures(der, "Mean_derived_richness", zlim = c(1,559))
figtwocolor(bas, der, "Basal_derived_two", c = "green_red_purple_cyan_2", samelims = T)
