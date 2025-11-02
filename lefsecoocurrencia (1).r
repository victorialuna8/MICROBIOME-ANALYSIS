
####ANALISIS LEFSE
library(tidyverse)
library(phyloseq)
library(microbiomeMarker)
library(ggplot2)

# Cargar datos y seleccionar grupos
sample_data(dataITS)
phy_high <- subset_samples(dataITS, Status %in% c("Conventional", "Traditional")) 
phy_high <- prune_taxa(taxa_sums(phy_high) > 0, phy_high) # Filtrado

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
    values = c("Conventional" = "#80b0AA", "Traditional" = "#FDB3CA"),  # Asigna colores por grupo
    name = "Status"  
  )

plot_cladogram(lef_out, 
               color = c("red", "blue"), 
               clade_label_level = 4,
               branch_size = 0.5)

# Guardar resultados
write.csv(dat, "/home/gonzalocontreras/vic/analisisfinales/Lefse_convstrad.csv", row.names = FALSE)


