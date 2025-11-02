library(dada2)
library(phyloseq)
library(phangorn)
library(DECIPHER)


####PREPARACCION DE ARCHIVOS 

path <-"/home/gcontreras/real_its_myseq_junio"

list.files(path)
#Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
#muchas veces hay que poner un guin para separara las etiquetas, GUION, NO guion bajo

fnFs <- sort(list.files(path, pattern="-R1.001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="-R2.001.fastq.gz", full.names = TRUE))

# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "-R"), `[`, 1)

sample.names
# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "-F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "-R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

#plotQualityProfile(fnFs[1:3])
#plotQualityProfile(fnRs[1:3])

#We’ll use standard filtering parameters: maxN=0 (DADA2 requires no Ns), truncQ=2, 
#rm.phix=TRUE and maxEE=2. The maxEE parameter sets the maximum number of 
#“expected errors” allowed in a read, which is a better filter than simply 
#av)
#hay que tener cuidado con los parametros, si el corte "truncLen" es muy agresivo
#se pierden secuencias y por ende diversidad!!!!!!
#para las cicadas se estableció en truncLen=c(280,240)

#################
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, maxN = 0, maxEE = c(2, 5), truncQ = 2,
                     rm.phix = TRUE, compress = TRUE, multithread = TRUE, matchIDs = T )


head(out)

#The DADA2 algorithm makes use of a parametric error model (err) and every 
#amplicon dataset has a different set of error rates. The learnErrors method 
#learns this error model from the data, by alternating estimation of the error 
#rates and inference of sample composition until they converge on a jointly consistent solution.
#As in many machine-learning problems, the algorithm must begin with an initial guess, for which t
#he maximum possible error rates in this data are used (the error rates if only the most abundant 
#sequence is correct and all the rest are errors).

errF <- learnErrors(filtFs, multithread=TRUE)

errR <- learnErrors(filtRs, multithread=TRUE)

####PLOt eRRORS


#We are now ready to apply the core sample inference algorithm
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)

#to the filtered and trimmed sequence data.
# Name the derep-class objects by the sample names

names(derepFs) <- sample.names
names(derepRs) <- sample.names

dadaFs <- dada(derepFs, err=errF, multithread=TRUE)
dadaRs <- dada(derepRs, err=errF, multithread=TRUE)

#Merge paired reads
#We now merge the forward and reverse reads together to obtain the full denoised sequences. 
#Merging is performed by aligning the denoised forward reads with the reverse-complement of 
#the corresponding denoised reverse reads, and then constructing the merged “contig” sequences.
#By default, merged sequences are only output if the forward and reverse reads overlap by at least
#12 bases, and are identical to each other in the overlap region (but these conditions can be changed
#                                                               via function arguments).


mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE)
# Inspect the merger data.frame from the first sample
head(mergers[[2]])


#Construct sequence table
#We can now construct an amplicon sequence variant table (ASV) table, a higher-resolution 
#version of the OTU table produced by traditional methods.

seqtab <- makeSequenceTable(mergers)
dim(seqtab)

saveRDS(seqtab,"/home/gcontreras/real_its_myseq_junio/seqtab_ITS_my_jun.rds")


#Guardar seqtab: lo guardamos en el servisdor para despues mandarlo a la computadora
#Es el primer archivo con el que construiremos el fitGTR_tree, para despues armar el phy_object final

table(nchar(getSequences(seqtab)))


#remove_bimera de novo

seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)

saveRDS(seqtab.nochim,"/home/gcontreras/real_its_myseq_junio/seqtab.nochim_ITS_my_jun.rds")

readRDS("/home/gcontreras/real_its_myseq_junio/seqtab.nochim_ITS_my_jun.rds")->seqtab.nochim

###tracking the trimm and filtering

getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)

#Assign Taxonomy

taxa <- assignTaxonomy(seqtab.nochim, 
      "/home/gcontreras/real_its_myseq_junio/sh_general_release_dynamic_29.11.2022_dev.fasta", multithread=TRUE, tryRC=TRUE)

saveRDS(taxa,"/home/gcontreras/real_its_myseq_junio/taxa_ITS_my_jun.rds")

#####revisar

taxa.printITS <- taxa# Removing sequence rownames for display only
rownames(taxa.printITS) <- NULL
head(taxa.printITS)
taxa.printITS
write.table(taxa.printITS, "/home/gcontreras/real_its_myseq_junio/taxa.print_ITS_junio.txt")


seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)


dim(seqtab.nochim)

###guardas seqtab.nochim

readRDS("/home/goncho/Documentos/seqtab.nochim_ITS_my_jun13_s.rds")-> seqtab.nochim

#Taxa con UNITE
taxaITS <- assignTaxonomy(seqtab.nochim,"/home/goncho/Descargas/sh_general_release_dynamic_s_all_25.07.2023_dev.fasta", multithread=TRUE, tryRC=TRUE)




