###Diversidad alfa ITS
##Victoria Galilea Miranda Luna

library(phyloseq)
library(microbiome)
library(vegan)
library(ggplot2)
library(devtools)
library(ggpubr)
readRDS("/home/gonzalocontreras/vic/analisisnuevos/ITS_raices.rds") -> datosITSS
datosITS
meta2 <-meta (datosITS)
head(sample_data(datosITS))
meta2 <-as.data.frame(meta2)
# 1. Calcular las métmeta# 1. Calcular las métricas de diversidad alpha
alpha_metrics <- microbiome::alpha(datosITS, index = c("shannon", "simpson", "invsimpson", "Chao1"))
head(alpha_metrics)
alpha_metrics<-as.data.frame(alpha_metrics)
# 2. Extraer los datos del objeto
meta2$Shannon <- alpha_metrics$diversity_shannon
meta2$Simpson1 <- alpha_metrics$evenness_simpson
meta2$Chao1 <- alpha_metrics$chao1
meta2$Simpson2 <- alpha_metrics$dominance_simpson

head(meta2)

# 3. Crear el gráfico con ggplot2
library(ggplot2)

##BOXPLOT
p2 <- ggboxplot(meta2, x = "Species", y = "Shannon", add="mean_se",
                fill = "Compartment", palette = c("#3b5110", "#96ac30")) +
  theme(axis.text.x = element_text(face = "italic")) + theme(legend.position="left")
print(p2)


#####Lineplot

#######
###kruskal-wallis
global_sp <-kruskal.test(Shannon ~Species, data = meta)
print(global_sp)
global_st <-kruskal.test(Shannon ~Status, data = meta)
print(global_st)
global_comp <-kruskal.test(Shannon ~Compartment, data = meta)
print(global_comp)
#####por 


