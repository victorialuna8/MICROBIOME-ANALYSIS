#Victoria Galilea MIranda Luna
###Objeto phyloseq
library(phyloseq)

readRDS("/home/gonzalocontreras/vic/archivos_16S/ARBOL16Svic.rds") -> arbolVic
readRDS("/home/gonzalocontreras/vic/archivos_16S/taxatableVic.rds") -> taxaVic
read.csv("/home/gonzalocontreras/vic/archivos_16S/metatablaVic.csv", row.names = 1, header=TRUE) -> metaVic
metaVic <- as.data.frame(metaVic)
head(metaVic)
readRDS("/home/gonzalocontreras/vic/archivos_16S/tablanoquim.rds") -> OTUtableVic
dim(OTUtableVic) 
dim(arbolVic)
str(seqtab.nochimFULL)

####extraer arbol optimizados
tree <-fitGTR$tree
class(tree)

objeto1 <- phyloseq(
  otu_table(seqtab.nochim, taxa_are_rows = F),
  tax_table(taxaVic),
  sample_data(metaVic),
  phy_tree(tree))

head(seqtab.nochim)
saveRDS(objeto1, "/home/gonzalocontreras/vic/archivos_16S/Objeto1Vic.rds")

