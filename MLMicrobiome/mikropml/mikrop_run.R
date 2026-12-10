# an r script to run mikropml in the terminal 
# Usage: Rscript mikrop_run.R <seed> <data_file> <positive_class>
# Example: Rscript mikrop_run.R 1 data/cirrhosis_mikropml.csv cirrhosis
# Output: results/<data file name>_seed<seed>.csv

library(mikropml) # load mikrop package
args <- commandArgs(trailingOnly = TRUE) # argument parser tool
seed <- as.integer(args[1]); data_file <- args[2]; pos <- args[3] # setting arguments to run 1 is the seed, 2 is the data file, 3 is the class

dat <- read.csv(data_file) # reading the data file
dat$dx <- factor(dat$dx) # turn the label column into a category
rownames(dat) <- sprintf("S%03d", seq_len(nrow(dat))) # give each sample an id

# training a random forest, 80% of data set used as training, 20% for testing 
# 5 fold cross validation run 10 times inside the training data
res <- run_ml(dat, method = "rf", outcome_colname = "dx",
              training_frac = 0.8, kfold = 5, cv_times = 10, seed = seed)
# predicted probability of positive class
prob <- predict(res$trained_model, res$test_data, type = "prob")[, pos]
# name output dataset based on the input data file 
name <- tools::file_path_sans_ext(basename(data_file))   # e.g. cirrhosis_mikropml
# create a directory to write the results too if you dont already have one 
dir.create("results", showWarnings = FALSE)
# output file containing id, seed, true label, and predicted probability
write.csv(data.frame(sample_id = rownames(res$test_data), seed = seed,
                     true_label = as.integer(res$test_data$dx == pos),
                     pred_prob = prob),
          sprintf("results/%s_seed%d.csv", name, seed), row.names = FALSE)