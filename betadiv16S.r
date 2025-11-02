#DIVERSIDAD BETA 16S
#PERMANOVA
#Victoria Glilea MIranda Luna

library(vegan)
library(phyloseq)
library(MicrobiotaProcess)
readRDS("/home/gonzalocontreras/vic/analisisnuevos/16S_raices.rds") -> data16S
data16S
head(sample_data(data16S))
distme <- get_dist(data16S, distmethod ="bray")
distme <- as.matrix(distme)
sampleda <- data.frame(sample_data(data16S), check.names=FALSE)
head(sampleda)
sampleda <- sampleda[match(colnames(as.matrix(distme)),rownames(sampleda)),,drop=FALSE]
sampleda$Species <- factor(sampleda$Species)
sampleda$Status <- factor(sampleda$Status)
set.seed(1024)
permanova <- adonis2(distme ~ Species * Status * Compartment, data=sampleda,by = "term", permutation=9999)
permanova <-as.data.frame(permanova)
write.table(permanova, "PERMANOVA_16S.txt")
sink("PERMANOVA_16S.txt")
summary(permanova)
sink()

###NMDS
library(vegan)
library(factoextra)  # para get_dist si lo estás usando

get_dist(data16S) 
dist_16S <- (vegdist(data16S, method = "bray"))
set.seed(123)
nmds <- metaMDS(dist_16S, k = 2, trymax = 100)  # k=2 para 2 dimensiones

# Ver resultados
nmds
plot(nmds)

#PCoA
ibrary(phyloseq)
library(vegan)
library(ggplot)
library(microViz)
library(microbiome)
setwd("/home/goncho/Documentos/Agaves_species_2024/ITS_files/Completo_ITS/Objetos_phyloseq")

readRDS("/home/gonzalocontreras/vic/analisisnuevos/ps_css_16S.rds")-> ps

victoria <-subset_samples(ps, Compartimento %in% c("Rhiz", "ER"))

#############
victoria  %>%
  tax_transform("identity", rank = "Genus") %>% # don't transform!
  dist_calc("bray") %>%
  ord_calc("PCoA") %>%
  ord_plot(color = "Compartimento", shape = "Especie", size = 2) +
  scale_colour_manual(values= c("red","darkgreen","blue") )

#PCOA NUEVO AYUDA
#16S rizosfera y endosfera de raiz
#Victoria Galilea Miranda Luna
library(phyloseq)
library(ggplot2)

# Cargar datos y procesar (como ya lo hiciste)
raiz <- subset_samples(data16S, Compartimento == "ER") ### Cambiar el compartimento
raizG <- tax_glom(raiz, taxrank = "Genus")
ordu <- ordinate(raizG, "PCoA", "bray")

# Gráfico con puntos y elipses
plot_ordination(raizG, ordu, shape = "Estatus", color = "Especie") +
  geom_point(size = 3) +  
  stat_ellipse(
    aes(group = Especie),  # Elipses por "Estatus"
    level = 0.95,
    linetype = 2,
    linewidth = 0.5
  ) +
  labs(
    title = "PCoA ER de 16S",
    color = "Estatus",    # Renombrar leyenda de color
    shape = "Especie"     # Renombrar leyenda de forma
  ) +
  theme_bw()



####ANALISIS LEFSE
library(tidyverse)
library(phyloseq)
library(microbiomeMarker)
library(ggplot2)


# Cargar datos y seleccionar grupos
sample_data(data16S)
phy_high <- subset_samples(data16S, Status %in% c("Silvestre", "Cultivada")) 
phy_high <- prune_taxa(taxa_sums(phy_high) > 0, phy_high) # Filtrado

colnames(tax_table(phy_high))
colnames(tax_table(phy_high))[1] <- "Kingdom"
# Verificar tamaño de grupos
table(sample_data(phy_high)$Status)

# Ejecutar LEFSE con más parámetros
lef_out <- run_lefse(
  phy_high, 
  group = "Status", 
  norm = "CPM",  # Alternativa: "TSS"
  kw_cutoff = 0.05, 
  lda_cutoff = 2,
  wilcoxon_cutoff = 0.05
)


# Extraer y mostrar resultados
dat <- marker_table(lef_out) %>% 
  data.frame() %>% 
  select(1:4)
head(dat)
# Visualización
plot_ef_bar(lef_out) + 
  theme_minimal() +
  scale_fill_manual(
    values = c("Silvestre" = "#f5bd60", "Cultivada" = "#84a59e"),  # Asigna colores por grupo
    name = "Status"  
  )

plot_cladogram(lef_out, 
               color = c("red", "blue"), 
               clade_label_level = 4,
               branch_size = 0.5)

# Guardar resultados
write.csv(dat, "/home/gonzalocontreras/vic/analisisfinales/Lefse_silvvscult.csv", row.names = FALSE)



