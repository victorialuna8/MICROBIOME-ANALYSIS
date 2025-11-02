#DIVERSIDAD ALFA
#Victoria Galilea Miranda Luna

library(phyloseq)
library(microbiome)
library(vegan)
library(ggplot2)
library(devtools)
library(ggpubr)
readRDS("/home/gonzalocontreras/vic/analisisnuevos/16S_raices.rds") -> datos16S
datos16S
meta <-meta (datos16S)
head(sample_data(datos16S))
meta <-as.data.frame(meta)
# 1. Calcular las métmeta# 1. Calcular las métricas de diversidad alpha
alpha_metrics <- microbiome::alpha(datos16S, index = c("shannon", "simpson", "invsimpson", "Chao1"))
head(alpha_metrics)
alpha_metrics<-as.data.frame(alpha_metrics)
# 2. Extraer los datos del objeto
meta$Shannon <- alpha_metrics$diversity_shannon
meta$Simpson1 <- alpha_metrics$evenness_simpson
meta$Chao1 <- alpha_metrics$chao1
meta$Simpson2 <- alpha_metrics$dominance_simpson

head(meta)

# 3. Crear el gráfico con ggplot2
library(ggplot2)

##BOXPLOT
p1 <- ggboxplot(meta, x = "Species", y = "Shannon", add="mean_se",
                fill = "Compartment", palette = c("#31470b", "#b7cd71")) +
  theme(axis.text.x = element_text(face = "italic")) + theme(legend.position="left") 

print(p1)


#####Lineplot

#######
###kruskal-wallis
global_sp <-kruskal.test(Shannon ~Species, data = meta)
print(global_sp)
global_st <-kruskal.test(Shannon ~Status, data = meta)
print(global_st)
global_comp <-kruskal.test(Shannon ~Compartment, data = meta)
print(global_comp)


