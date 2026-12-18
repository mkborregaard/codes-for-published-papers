
master <- read.csv("master.csv", stringsAsFactors = F)
master$Oceanic <- "Non-Oceanic"
master$Oceanic[grep("Oc", master$N_Geol_Classes)] <- "Oceanic"
master$N_Geol <- gsub("[+]", "", master$N_Geol_Classes)
master$N_Geol <- gsub("Oc", "", master$N_Geol)
master$N_Geol <- as.numeric(master$N_Geol)
write.csv(master, "master.csv", row.names = F)

library(ggplot2)

master$Latitud.Band <- gsub("mesic ", "", master$Latitud.Band)

base <- ggplot(subset(master, !is.na(N_Geol)), aes(factor(N_Geol), totrich)) +
  geom_boxplot() +
  xlab("Geological diversity") +
  ylab("Species richness") + 
  theme_bw() + theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank()
  )
rich <- base + facet_grid(Latitud.Band ~ Oceanic, scales = "fixed") 

base <- ggplot(subset(master, !is.na(N_Geol)), aes(factor(N_Geol), totsmall)) +
  geom_boxplot() +
  xlab("Geological diversity") +
  ylab("Montane endemism") + 
  theme_bw() + theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank()
  )
small <- base + facet_grid(Latitud.Band ~ Oceanic, scales = "fixed") 

base <- ggplot(subset(master, !is.na(N_Geol)), aes(factor(N_Geol), meanpropend)) +
  geom_boxplot() +
  xlab("Geological diversity") +
  ylab("Small-ranged species") + 
  theme_bw() + theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank()
  )
end <- base + facet_grid(Latitud.Band ~ Oceanic, scales = "fixed") 

library(Cairo)
library(gridExtra)
Cairo("Boxs", type = "pdf", width = 20, height = 9, units = "in")
grid.arrange(rich, end, small, nrow = 1)
dev.off()

geol_rich_modg <- glm(totrich ~ log10(NewArea) + N_Geol * Latitud.Band * Oceanic, data = master, family = gaussian)


geol_rich_mod <- glm(totrich ~ log10(NewArea) + N_Geol * Latitud.Band * Oceanic, data = master, family = poisson)
anova(geol_rich_modg, geol_rich_mod)
summary(geol_rich_mod)


