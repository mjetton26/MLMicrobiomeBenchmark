# This file contains all of the ways I changed the data sets to be in the correct formats for each tool
# otularge is a colorectal cancer dataset that comes from mikropml
# cirrhosis is a liver cirrhosis dataset that comes from deepmicro
# Parkinson is a parkinson dataset that comes from MicrobiomeHD: https://zenodo.org/records/840333
# its under the par_scheperjans dataset
# If a dataset came from a tool i would put it into the data subdirectory for that specific tool
# for the MicrobiomeHD dataset I used the directory Data that has the path ~/MLMicrobiomeBenchmark/MLMicrobiome/Data

# starting with dataset from mikropml

otu <- read.csv("~/MLMicrobiomeBenchmmark/MLMicrobiome/mikropml/data/otu-large.csv")
table(otu$dx)

sample_id <- sprintf("S%03d", seq_len(nrow(otu))) # creates a sample id for each row since the csv does not have an id column
features <- otu[, names(otu) != "dx"] # makes a copy of the table without the label column
# this was done since deepmicro and qiime expect abundances and labels in different files

# deepmicro formatting
labels <- as.integer(otu$dx == "cancer")
write.table(features, "UserDataOTU.csv",  sep = ",", row.names = FALSE, col.names = FALSE)
write.table(labels,   "UserLabelOTU.csv", sep = ",", row.names = FALSE, col.names = FALSE)

# QIIME2 Formatting
meta <- data.frame(`sample-id` = sample_id, dx = otu$dx, check.names = FALSE)
write.table(meta, "~/MLMicrobiomeBenchmark/MLMicrobiome/qiime2/data/qiime2_metadata.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
tab <- t(features)
colnames(tab) <- sample_id
storage.mode(tab) <- "integer"                 

out <- data.frame(`#OTU ID` = rownames(tab), tab, check.names = FALSE)

con <- file("~/MLMicrobiomeBenchmark/MLMicrobiome/qiime2/data/qiime2_feature_table.tsv", "w")
writeLines("# Constructed from biom file", con)
write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
# Proceed into command line to finish the rest of the reformatting

# starting with DeepMicro data
# First you must unzip the abundance folder and marker folder 
raw <- read.delim("~/MLMicrobiomeBenchmark/MLMicrobiome/Data/abundance_Cirrhosis.txt", header = FALSE,
                  quote = "", stringsAsFactors = FALSE, check.names = FALSE)

get_row <- function(name) unlist(raw[raw[[1]] == name, -1], use.names = FALSE)
sample_id <- get_row("sampleID")
dx        <- ifelse(get_row("disease") == "cirrhosis", "cirrhosis", "normal")
table(dx)                                    # expect cirrhosis 118, normal 114

feat  <- raw[212:nrow(raw), ]
X     <- t(sapply(feat[, -1], as.numeric))   # samples x features
short <- make.names(sub(".*\\|", "", feat[[1]]), unique = TRUE)   # e.g. s__Methanobrevibacter_smithii
colnames(X) <- short; rownames(X) <- sample_id
dim(X)    

# to mikropml
dat <- data.frame(dx = dx, X, check.names = FALSE)
write.csv(dat, "~/MLMicrobiomeBenchmark/MLMicrobiome/mikropml/data/cirrhosis_mikropml.csv", row.names = FALSE)

# to qiime2
counts <- round(t(X) * 10000)                # features x samples; 100% becomes 1,000,000 pseudo-counts
out <- data.frame(`#OTU ID` = rownames(counts), counts, check.names = FALSE)
colnames(out)[-1] <- sample_id

con <- file("~/MLMicrobiomeBenchmark/MLMicrobiome/Data/cirrhosis_qiime2_table.tsv", "w")
writeLines("# Constructed from biom file", con)
writeLines(paste(colnames(out), collapse = "\t"), con)
write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
close(con)

write.table(data.frame(`sample-id` = sample_id, dx = dx, check.names = FALSE),
            "~/MLMicrobiomeBenchmark/MLMicrobiome/Data/cirrhosis_qiime2_metadata.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# starting with parkinsons data
tab  <- read.delim("~/MLMicrobiomeBenchmark/MLMicrobiome/Data/par_scheperjans.otu_table.100.denovo", row.names = 1, check.names = FALSE)
meta <- read.delim("~/MLMicrobiomeBenchmark/MLMicrobiome/Data/par_scheperjans.metadata.txt", row.names = 1,
                   check.names = FALSE, stringsAsFactors = FALSE)

stopifnot(identical(rownames(meta), colnames(tab)))    # IDs match, same order
dim(tab)      

sample_id <- colnames(tab)
dx <- ifelse(meta$DiseaseState == "PAR", "parkinson", "healthy")
table(dx)    

rel <- sweep(tab, 2, colSums(tab), "/")                # relative abundance per sample
X   <- t(rel)   

#mikropml
dat <- data.frame(dx = dx, X, check.names = FALSE)
write.csv(dat, "~/MLMicrobiomeBenchmark/MLMicrobiome/mikropml/data/parkinson_mikropml.csv", row.names = FALSE)

#deepmicro
dm <- "~/MLMicrobiomeBenchmark/MLMicrobiome/DeepMicro/data/"
write.table(X, paste0(dm, "parkinson_features.csv"), sep = ",",
            row.names = FALSE, col.names = FALSE)
write.table(as.integer(dx == "parkinson"), paste0(dm, "parkinson_labels.csv"),
            row.names = FALSE, col.names = FALSE)

#qiime
out <- data.frame(`#OTU ID` = rownames(rel), rel, check.names = FALSE)
con <- file("~/MLMicrobiomeBenchmark/MLMicrobiome/qiime2/data/parkinson_qiime2_table.tsv", "w")
writeLines("# Constructed from biom file", con)
writeLines(paste(colnames(out), collapse = "\t"), con)
write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
close(con)

write.table(data.frame(`sample-id` = sample_id, dx = dx, check.names = FALSE),
            "~/MLMicrobiomeBenchmark/MLMicrobiome/qiime2/data/parkinson_qiime2_metadata.tsv", sep = "\t", quote = FALSE, row.names = FALSE)


