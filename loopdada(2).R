####Victoria Galilea Miranda Luna

library(dada2)

path <-"/home/gonzalocontreras/vic/16S_angustifolia/seqs" # CHANGE ME to the directory containing the fastq files after unzipping.
list.files(path)

# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="-R1_001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="-R2_001.fastq.gz", full.names = TRUE))

# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "-R"), `[`, 1)


filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names


plotQualityProfile(fnFs[3:6])
plotQualityProfile(fnRs[3:6])
# Set a little function
getN <- function(x) sum(getUniques(x))

# Set summary_tab dataset
summary_tab<- data.frame()

# Set my lengths
MyTruncF <- c(250)
MyTruncR <- c(180)
MyTruncF
MyTruncR
# Benchmarking loops
for (Fwr in MyTruncF) {
  for (Rev in MyTruncR) {
    print("==============================================")
    print(paste0("--->  Testing TruncF:", Fwr, " TruncR:", Rev))
    print("==============================================")
    
    # Filtering and Trimming
    out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                         truncLen=c(180, 250),
                         minLen=200, 
                         maxN=0, truncQ=2, maxEE=c(2,6),
                         rm.phix=TRUE, compress=TRUE, verbose=TRUE, multithread=TRUE, matchIDs =T)
    
    # Learn errors
    set.seed(101)
    print("Starting learnErrors")
    errF <- learnErrors(filtFs, multithread=TRUE, verbose = TRUE)
    errR <- learnErrors(filtRs, multithread=TRUE, verbose = TRUE, errorEstimationFunction=noqualErrfun)
    
    # Dereplecating
    print("Starting derepFastq")
    derepFs <- derepFastq(filtFs, verbose=TRUE)
    derepRs <- derepFastq(filtRs, verbose=TRUE)
    names(derepFs) <- sample.names    # Name the derep-class objects by the sample names
    names(derepRs) <- sample.names    # Name the derep-class objects by the sample names
    
    # DADA step
    print("Starting dada")
    dadaFs <- dada(derepFs, err=errF, multithread=TRUE)
    dadaRs <- dada(derepRs, err=errR, multithread=TRUE)
    
    # Merging F/R
    print("Starting mergePairs")
    mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE) 
    
    # Sequences 
    seqtab <- makeSequenceTable(mergers)
    
    # Removing kimeras
    print("Starting removeBimeraDenovo")
    seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
    
    # Making a little table
    foo <- data.frame(row.names=sample.names, dada2_input=out[,1],
                      filtered=out[,2], dada_f=sapply(dadaFs, getN),
                      dada_r=sapply(dadaRs, getN), merged=sapply(mergers, getN),
                      nonchim=rowSums(seqtab.nochim),
                      ratioNonChimericChimeric = sum(seqtab.nochim)/sum(seqtab),
                      final_perc_reads_retained=round(rowSums(seqtab.nochim)/out[,1]*100, 1),
                      TruncL = Fwr,
                      TruncR = Rev)
    
    # Storing results
    summary_tab <- rbind(summary_tab, foo)
    
   }
}
summary_tab
write.table (summary_tab, file = "/home/gonzalocontreras/vic/16s_loop1_VIC/loop_unoV.txt") 
# Turn off the instance when done
ifelse(file.exists("/home/gonzalocontreras/vic/16S_angustifolia/uno"),  # Is the summary_tab saved?
       system("sudo shutdown now"),        # Yes --> Turn off the instance
       print("SummaryStat NOT saved!") )      # No  --> Leave it on

