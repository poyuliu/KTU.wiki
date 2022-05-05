Many thanks for [@csmiguel](https://github.com/csmiguel) providing codes for a workflow of KTU integration with dada2.  

Following codes directly run `klustering` from a `phyloseq` or the so called `seqtab` from the `dada2` R workflow.  

create the following 2 functions:  
```
# 1. create data frame from phyloseq otu_table
otu_table2df <- function(ps = NULL) {
  require(phyloseq)
  # Extract abundance matrix from the phyloseq object
  otu1 <- as(otu_table(ps), "matrix")
  # transpose if necessary
  if(!taxa_are_rows(ps)){otu1 <- t(otu1)}
  # Coerce to data.frame
  as.data.frame(otu1)
}
#2. run `klustering` using as input a `phyloseq` object or a `seqtab`-like data frame
dada2KTU <- function(data = NULL, subset = NULL, path2fasta = NULL, ncores = 1) {
   # data, phyloseq or seqtab
  # subset, a numberic for debugging. Limit klustering to first n ASVs in subset.
  # path2fasta, path to store temporary fasta with all seqs, previous to clustering.
  # ncores, number of cores to be used by klustering
  require(Biostrings); require(dplyr); require(phyloseq)
  #feature table (ie OTU table) from phyloseq
  ft <-
    if(class(data) == "phyloseq") {
      otu_table2df(data)
  } else if(class(data)[1] =="matrix") {
    data.frame(t(data))
    }
  ft <- tibble::rownames_to_column(ft, "asv")
  # write fasta from data
  seqs <-
    if(is.null(refseq(data, errorIfNULL = F))) {
      hh <- Biostrings::DNAStringSet(dimnames(data)[[2]])
      names(hh) <- ft$asv
      hh
  } else if(!is.null(refseq(data, errorIfNULL = F))) {
    phyloseq::refseq(data)
    }
  if(is.numeric(subset)){
    seqs <- seqs[1:subset]
    ft <- ft[1:subset, ]
  }
  # check seqs is a DNA string set
  stopifnot(class(seqs) == "DNAStringSet")
  # write seqs to fasta. Alternatively, the "KTU::klustering" function could be edited to accept directly the DNAStringSet to the "scaffold" object inside the function instead of having to write it. 
  Biostrings::writeXStringSet(seqs,
                              format = "fasta",
                              filepath = path2fasta,
                              width = max(seqs@ranges@width))
  # run clustering
  KTU::klustering(repseq = path2fasta,
                  feature.table = ft,
                  write.fasta = TRUE,
                  cores = ncores)
}
```

Then, run `dada2KTU`:  
```
library(KTU)
library(phyloseq)
library(Biostrings)
library(dplyr)
# load test data
# ps <- xxx # phyloseq object with DNA sequences stored in rownames from the otu_table or in refseq slot.
# seqtab <- xxx # see https://benjjneb.github.io/dada2/tutorial_1_8.html
#source("code/functions/otu_table2df.r")
#source("code/functions/dada2KTU.R")
# run klustering
dada2KTU(data = seqtab, subset = 100, path2fasta = "test.fna", ncores = 1)
dada2KTU(data = ps, subset = 100, path2fasta = "test.fna", ncores = 1)
```