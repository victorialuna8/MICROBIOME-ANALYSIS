##############DIVERSIDAD BETA 
#PERMANOVA
###Victoria Galilea Miranda Luna

#####cambiar los valores a ITS
library(vegan)
library(phyloseq)
library(MicrobiotaProcess)
readRDS("/home/gonzalocontreras/vic/analisisnuevos/ps_css_1500_taxa.rds") -> dataITS
dataITS
head(sample_data(dataITS))
distme <- get_dist(dataITS, distmethod ="bray")
distme <- as.matrix(distme)
sampleda <- data.frame(sample_data(dataITS), check.names=FALSE)
head(sampleda)
sampleda <- sampleda[match(colnames(as.matrix(distme)),rownames(sampleda)),,drop=FALSE]
sampleda$Species <- factor(sampleda$Species)
sampleda$Status <- factor(sampleda$Status)
set.seed(1024)
permanova <- adonis2(distme ~ Species * Status * Compartment, data=sampleda,by = "term", permutation=9999)
permanova <-as.data.frame(permanova)
write.table(permanova, "/home/gonzalocontreras/vic/analisisfinales/PERMANOVA_ITS.txt")
sink("PERMANOVA_ITS.txt")
summary(permanova)
sink()



#############PCOA 
#ITS rizosfera y endosfera de raiz
#Victoria Galilea Miranda Luna
library(phyloseq)
library(ggplot2)

readRDS("/home/gonzalocontreras/vic/analisisnuevos/ps_css_1500_taxa.rds") -> dataITS
head(sample_data(dataITS))

# Cargar datos y procesar (como ya lo hiciste)
raizITS <- subset_samples(dataITS, Compartment == "Rhiz") ### Cambiar el compartimento
raizV <- tax_glom(raizITS, taxrank = "Genus")
ordu2 <- ordinate(raizV, "PCoA", "bray")
head(sample_data(raizV))
# Gráfico con puntos y elipses
plot_ordination(raizV, ordu2, shape = "Status", color = "Species") +
  geom_point(size = 3) +  
  stat_ellipse(
    aes(group = Species),  # Elipses por "Estatus"
    level = 0.95,
    linetype = 2,
    linewidth = 0.5
  ) +
  labs(
    title = "PCoA Rhiz de ITS",
    color = "Status",    # Renombrar leyenda de color
    shape = "Species"     # Renombrar leyenda de forma
  ) +
  theme_bw()


#ANALISI DE ABUNDANCIA DIFERENCIAL CON ANCOM
###TAMPOCO ME SALIO AYUDA
library(ANCOMBC)
library(phyloseq)
library(pheatmap)

# 1. Ejecutar ANCOMBC 
library(ANCOMBC)
library(phyloseq)
library(pheatmap)

# 1. Ejecutar ANCOMBC
abundifITS <- ancombc(
  data = dataITS,  
  formula = "Status",
  p_adj_method = "fdr",
  group = "Status",
  tax_level = "Genus",
  neg_lb = TRUE,
  alpha = 0.05
)

# 2. Extraer resultados
res <- abundifITS$res
str(abundifITS$res, max.level = 2)
##pvals <- res$p_val$Status  # o res$p$Status
###sig_taxa_p <- rownames(pvals)[pvals < 0.05 & !is.na(pvals)]
pvals <- res$p_val$Status
sig_taxa_p <- rownames(pvals)[pvals < 0.05 & !is.na(pvals)]
pvals
#qvals <- res$q_val$Status
#sig_taxa <- rownames(qvals)[qvals < 0.05 & !is.na(qvals)]

# 3. Heatmap solo si hay taxones significativos
if (length(sig_taxa) > 0) {
  heatmap_data <- as.data.frame(otu_table(dataITS))[sig_taxa, ]
  
  annotation_df <- data.frame(
    Status = sample_data(dataITS)$Status,
    row.names = sample_names(dataITS)
  )
  
  pheatmap(
    mat = as.matrix(heatmap_data),
    annotation_col = annotation_df,
    scale = "row",
    show_rownames = TRUE,
    fontsize_row = 8,
    main = "Taxones diferencialmente abundantes (q < 0.05)"
  )
} else {
  print("No se encontraron taxones significativos (q < 0.05).")
}




