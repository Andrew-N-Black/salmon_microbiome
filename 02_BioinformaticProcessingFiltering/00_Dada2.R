# =============================================================================
# 00_Dada2.R  (redo3_dada2_ALab_0006; Emma Little, 2026-07-28)
# Purpose:  Primer and poly-G trimming with Cutadapt, DADA2 filtering
#           (truncLen = c(240, 175), maxN = 0, maxEE = c(2, 2), truncQ = 2),
#           denoising, merging, consensus chimera removal and SILVA 138.2
#           taxonomy for every library on the co-multiplexed run (Methods).
# Inputs:   raw paired-end fastq.gz files in input_path (CQLS server)
# Outputs:  per-step read-tracking tables and phyloseq objects in output_path;
#           the consensus-chimera object (ps_ALab_0006_consensus_raw_240175.rds)
#           is the input to 01_decontamination.R
# Paths are absolute on the CQLS servers; edit input_path/output_path to rerun.
# =============================================================================

library(dada2);packageVersion("dada2") #1.30.0
library(ShortRead);packageVersion("ShortRead") #1.60.0
library(Biostrings);packageVersion("Biostrings") #2.70.3
library(phyloseq);packageVersion("phyloseq") #1.46.0
library(vegan);packageVersion("vegan") #2.6.8
library(stringr);packageVersion("stringr") #1.5.1

input_path  <- "/nfs4/BIOMED/Arnold_Lab/projects/ALab_0006/"
output_path <- "/nfs4/BIOMED/Arnold_Lab/projects/Emma/dada2_ALab_0006/redo3_dada2_ALab_0006/"
list.files(input_path) #246

dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

fnFs <- sort(list.files(input_path, pattern = "_R1_001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(input_path, pattern = "_R2_001.fastq.gz", full.names = TRUE))

stopifnot(length(fnFs) == length(fnRs))

# extract full sample ID including _S#
sample.names <- sub(
  ".*index-[^-]+-(.*_S[0-9]+)_R1_001.fastq.gz",
  "\\1",
  basename(fnFs)
)

# standardize format with mapping file
sample.names <- gsub("-", "_", sample.names)

head(sample.names)

get_nreads <- function(f) length(readFastq(f))

reads_F <- sapply(fnFs, get_nreads)
reads_R <- sapply(fnRs, get_nreads)

# identify empty samples
empty <- reads_F == 0 | reads_R == 0

if (any(empty)) {
  cat("Removing empty samples:\n")
  print(sample.names[empty])
} # removing empty samples:[1] "PCR_Blank_S13"

# remove empty PCR_Blank_S13
fnFs <- fnFs[!empty]
fnRs <- fnRs[!empty]
sample.names <- sample.names[!empty]

length(fnFs)  # 122 -- no PCR_Blank_S13

stopifnot(length(fnFs) == length(sample.names))
stopifnot(length(fnRs) == length(sample.names))

# primer sequences
FWD <- "GTGYCAGCMGCCGCGGTAA"
REV <- "GGACTACNVGGGTWTCTAAT"

# --- Poly-G check: sample ChS_MC_F23_1_S1 (Methods: excluded, ~95% poly-G tails) ---
#  Sample 1 - ChS_MC_F23_1_S1 (forward)
fq_1 <- readFastq(fnFs[1])
seqs_1 <- sread(fq_1)
polyG <- grepl("G{10,}$", as.character(seqs_1)) # count reads ending with >=10 Gs
sum(polyG) #547470
mean(polyG) #0.95519

# Sample 1 - ChS_MC_F23_1_S1 (reverse)
fq_r1 <- readFastq(fnRs[1])
seqs_r1 <- sread(fq_r1)
polyG_r1 <- grepl("G{10,}$", as.character(seqs_r1))
sum(polyG_r1) #542511
mean(polyG_r1) #0.9465378


# Sample 1 showed ~95% poly-G tails in both forward and reverse reads, and was therefore excluded from processing.

# remove Sample 1
bad_sample1 <- sample.names == "ChS_MC_F23_1_S1"

fnFs <- fnFs[!bad_sample1]
fnRs <- fnRs[!bad_sample1]
sample.names <- sample.names[!bad_sample1]

length(sample.names) #121

cutadapt <- "/local/cqls/opt/x86_64/bin/cutadapt"

path.cut <- file.path(output_path, "cutadapt")
dir.create(path.cut, showWarnings = FALSE)

fnFs.cut <- file.path(path.cut, basename(fnFs))
fnRs.cut <- file.path(path.cut, basename(fnRs))

FWD.RC <- dada2:::rc(FWD)
REV.RC <- dada2:::rc(REV)

# function to calculate fraction of reads ending in 10+ poly G tail
polyG_fraction <- function(f) { #
  seqs <- sread(readFastq(f))
  mean(grepl("G{10,}$", as.character(seqs)))
}

# summary table
summary.df <- data.frame(
  sample = sample.names,
  reads_before = integer(length(sample.names)),
  reads_after = integer(length(sample.names)),
  retained_pct = NA_real_, 
  polyG_before = numeric(length(sample.names)),
  polyG_after = numeric(length(sample.names)),
  stringsAsFactors = FALSE
)

head(summary.df)
for(i in seq_along(fnFs)) {

  cat("Processing:", sample.names[i], "\n")

  # before trimming
  summary.df$reads_before[i] <- length(readFastq(fnFs[i]))
  summary.df$polyG_before[i] <- polyG_fraction(fnFs[i])

  logfile <- file.path(
    path.cut,
    paste0(sample.names[i], "_cutadapt.log")
  )

  out <- system2(
    cutadapt,
    args = c(

      "--cores=1",

      # remove NextSeq low quality tails (including poly-G tails)
      "--nextseq-trim=20",

      ## anchored 5' primers
      "-g", paste0("^", FWD), # remove forward primer only if it occurs at the 5' end of R1
      "-G", paste0("^", REV), # remove reverse primer only if it occurs at the start of R2

      ## remove 3' primers if present
      "-a", REV.RC, # remove reverse-complement reverse primer from R1
      "-A", FWD.RC, # remove reverse-complement forward primer from R2

      ## search twice (5' then 3')
      "-n", "2",

      ## discard reads shorter than 50 bp
      "-m", "50",

      "-o", fnFs.cut[i],
      "-p", fnRs.cut[i],

      fnFs[i],
      fnRs[i]
    ),
    stdout = TRUE,
    stderr = TRUE
  )

  writeLines(out, logfile)

  ## after trimming
summary.df$reads_after[i] <- length(readFastq(fnFs.cut[i]))
summary.df$retained_pct[i] <- 100 * summary.df$reads_after[i] / summary.df$reads_before[i]
summary.df$polyG_after[i] <- polyG_fraction(fnFs.cut[i])

  cat("Reads before :", summary.df$reads_before[i], "\n")
  cat("Reads after  :", summary.df$reads_after[i], "\n")
  cat("Retained (%) :", round(summary.df$retained_pct[i], 2), "\n")
  cat("PolyG before :", round(summary.df$polyG_before[i], 3), "\n")
  cat("PolyG after  :", round(summary.df$polyG_after[i], 3), "\n")
}

write.csv(
  summary.df,
  file.path(output_path, "cutadapt_summary.csv"),
  row.names = FALSE
)


# quality profiles for all 121 samples
pdf(
  "/nfs4/BIOMED/Arnold_Lab/projects/Emma/dada2_ALab_0006/redo3_dada2_ALab_0006/Forward_Quality_Profiles_AllSamples.pdf",
  width = 12,
  height = 8
)

for (i in seq(1, length(fnFs.cut), by = 12)) {
  print(
    plotQualityProfile(
      fnFs.cut[i:min(i + 11, length(fnFs.cut))]
    )
  )
}

dev.off()

pdf(
  "/nfs4/BIOMED/Arnold_Lab/projects/Emma/dada2_ALab_0006/redo3_dada2_ALab_0006/Reverse_Quality_Profiles_AllSamples.pdf",
  width = 12,
  height = 8
)

for (i in seq(1, length(fnRs.cut), by = 12)) {
  print(
    plotQualityProfile(
      fnRs.cut[i:min(i + 11, length(fnRs.cut))]
    )
  )
}

dev.off()

filt_path <- file.path(output_path, "filtered")
dir.create(filt_path, showWarnings = FALSE)

filtFs <- file.path(filt_path, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_path, paste0(sample.names, "_R_filt.fastq.gz"))

out <- filterAndTrim(
  fnFs.cut, filtFs,
  fnRs.cut, filtRs,
  truncLen = c(240, 175),
  maxN = 0,
  maxEE = c(2, 2),
  truncQ = 2,
  rm.phix = TRUE,
  compress = TRUE,
  multithread = 1,
  verbose = TRUE
)

filtFs_shuffled <- sample(filtFs)
filtRs_shuffled <- filtRs[match(basename(filtFs_shuffled), basename(filtFs))]

# 7 mouse, 7-11 salmon, 1 human
errF_multi <- learnErrors(
  filtFs_shuffled,
  nbases = 2e9,
  randomize = TRUE,
  multithread = 10,
  MAX_CONSIST = 20,
  verbose = TRUE
) #2108096880 total bases in 8783737 reads from 14 samples will be used for learning the error rates.

errR_multi <- learnErrors(
  filtRs_shuffled,
  nbases = 2e9,
  randomize = TRUE,
  multithread = 10,
  MAX_CONSIST = 20, #to avoid: "Self-consistency loop terminated before convergence."

  verbose = TRUE
) #2083285225 total bases in 11904487 reads from 19 samples will be used for learning the error rates.

plotErrors(errF_multi, nominalQ = TRUE)
plotErrors(errR_multi, nominalQ = TRUE)

#dada inference
dada_F <- dada(filtFs, err = errF_multi, multithread = 10)
dada_R <- dada(filtRs, err = errR_multi, multithread = 10)
#warning in rval[, 1:ncol(tt)] + tt : NAs produced by integer overflow -- large counts can exceed R's 32 bit integer limit, from large intermediate count matrices during inference -- did not affect downstream merging/track

dada_F[[1]] #256 sequence variants were inferred from 28098 input unique sequences.
dada_R[[1]] #237 sequence variants were inferred from 21793 input unique sequences.

# merge pairs
mergers <- mergePairs(dada_F, filtFs, dada_R, filtRs, verbose = TRUE)

head(mergers[[1]])

seqtable <- makeSequenceTable(mergers)

dim(seqtable) # 121 39081

table(nchar(getSequences(seqtable))) 

# remove sequences outside 250:255 lengths
seqtab2 <- seqtable[, nchar(colnames(seqtable)) %in% 250:255]

dim(seqtab2) # 121 38129

table(nchar(getSequences(seqtab2)))

# remove chimeras: consensus
seqtable.nochim.consensus <- removeBimeraDenovo(
  seqtab2,
  method = "consensus",
  multithread = 1,
  verbose = TRUE
)

dim(seqtable.nochim.consensus) #121 8857
sum(seqtable.nochim.consensus)/sum(seqtab2) #0.9339945

# track reads 
getN <- function(x) sum(getUniques(x))

track <- data.frame(
  input = out[, "reads.in"],
  filtered = out[, "reads.out"],
  denoisedF = sapply(dada_F, getN),
  denoisedR = sapply(dada_R, getN),
  merged = sapply(mergers, getN),
  nonchim = rowSums(seqtable.nochim.consensus)
)

rownames(track) <- sample.names
head(track)

# https://zenodo.org/records/14169026

taxa_consensus <- assignTaxonomy(seqtable.nochim.consensus, "/nfs4/BIOMED/Arnold_Lab/projects/Emma/dada2_ALab_0006/redo2_dada2_ALab_0006/silva_nr99_v138.2_toGenus_trainset.fa", multithread = 1)

# species level assignments based on exact matching between ASVs and reference strains
taxa_consensus <- addSpecies(taxa_consensus, "/nfs4/BIOMED/Arnold_Lab/projects/Emma/dada2_ALab_0006/redo2_dada2_ALab_0006/silva_v138.2_assignSpecies.fa")

# inspect taxonomic assignments
taxa.consensus.print <- taxa_consensus #remove sequence rownames for display only
rownames(taxa.consensus.print) <- NULL
head(taxa.consensus.print)

dim(taxa_consensus) #8857 7
table(taxa_consensus[, "Kingdom"], useNA = "ifany")
table(taxa_consensus[, "Phylum"], useNA = "ifany")[1:20]
table(!is.na(taxa_consensus[, "Species"])) #FALSE 8391 TRUE 466 ; 461/8857 ASVs received species-level assignments
mean(!is.na(taxa_consensus[, "Species"])) # 5.2% of ASVs have species calls, while 94.8% are unresolved at species level

# --- Build and save the phyloseq object (input to 01_decontamination.R) ---

# import metadata
meta_df <- read.delim("/nfs4/BIOMED/Arnold_Lab/projects/Emma/dada2_ALab_0006/redo2_dada2_ALab_0006/mapping_file.tsv",
                 header = TRUE,
                 sep = "\t",
                 comment.char = "",
                 stringsAsFactors = FALSE)

# clean sample names in sequence table
rownames(seqtable.nochim.consensus) <- gsub(
  "_F_filt.fastq.gz$",
  "",
  rownames(seqtable.nochim.consensus))

# check
head(rownames(seqtable.nochim.consensus))

# match metadata to the consensus sequence table and verify every sample matched
meta_df <- meta_df[match(rownames(seqtable.nochim.consensus), meta_df$ID), ]
rownames(meta_df) <- meta_df$ID
stopifnot(all(rownames(seqtable.nochim.consensus) == meta_df$ID))
stopifnot(all(colnames(seqtable.nochim.consensus) %in% rownames(taxa_consensus)))
stopifnot(all(colnames(seqtable.nochim.consensus) == rownames(taxa_consensus)))

# build phyloseq object
ps_consensus_raw_240175 <- phyloseq(
  otu_table(seqtable.nochim.consensus, taxa_are_rows = FALSE),
  tax_table(taxa_consensus),
  sample_data(meta_df)) 

ntaxa(ps_consensus_raw_240175) #8857
nsamples(ps_consensus_raw_240175) #121

# export raw ps 
saveRDS(ps_consensus_raw_240175, "/nfs4/BIOMED/Arnold_Lab/projects/Emma/dada2_ALab_0006/redo3_dada2_ALab_0006/ps_ALab_0006_consensus_raw_240175.rds")
