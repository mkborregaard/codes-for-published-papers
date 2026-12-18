## Put the analyses into master


# add results for the phylogenetic analysis
pd <- read.csv("Phylogenetic analyses/all phylometrics.csv")
master <- read.csv("master.csv", stringsAsFactors = F)
pd <- pd[match(master$Name, pd$X),]
master <- cbind(master, pd[,-1])
write.csv(master, "master.csv", row.names = F)


# panels

makefigures(-master$PD_SES, "Relatedness")


## To calculate the young species, we can work with the phylogeny.
## First let us load the bird tree:

library(ape)

birdtree <- read.tree("Species phylogenies/birds.tree")
# the chronos function will not work (too slow) - try the Grafen transform