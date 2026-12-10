# This file is to analyze the three datasets for time, memory, precision, and accuracy
# The file is organized by reading in each data file, loading the results, and calculating each metric with statistical significance
# and then it finishes with making graphs for each 

library(ggplot2)

Base <- "~/MLMicrobiomeBenchmark/MLMicrobiome" # project folder 
out <- file.path(Base, "analysis") # figures/tables go here
seeds <- 1:5 # the five repeats i ran for each tool
cutoff <- 0.5 # probability cutoff for precision and accuracy, if a sample is called disease its predicted probability is at least this 
dm_method <- "AE[20]_rf" # method used for deepmicro, 20 for autoencoder step i used in my original analysis

# create directories to store the tavbles and figures made during analysis
dir.create(file.path(out, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "tables"),  recursive = TRUE, showWarnings = FALSE)

# One block per dataset. %d is the seed number in every path. 
datasets <- list(
  colorectal = list(
    label    = "Colorectal (n=490)",              # name to be shown on graphs
    positive = "cancer",
    q_positive = "cancer",                         # name of the disease class
    # mikropml's predictions file + the /usr/bin/time -v report
    mik_pred = file.path(Base, "mikropml/results/otu-large_seed%d.csv"),
    mik_time = file.path(Base, "mikropml/timing/otu-large_seed%d.txt"),
    # DeepMicro's results file + the time report
    dm_result = file.path(Base, "DeepMicro/results/UserDataOTU_result_ae20.txt"),
    dm_time   = file.path(Base, "DeepMicro/timing/deepmicro_seed%d.txt"),
    # QIIME2's run folder (with exported files) + the time report
    q_run  = file.path(Base, "qiime2/results/qiime2_run_seed%d"),
    q_time = file.path(Base, "qiime2/timing/qiime2_seed%d.txt")),
  # repeated for the next two datasets
  cirrhosis = list(
    label    = "Cirrhosis (n=232)",
    positive = "cirrhosis",
    q_positive = "cirrhosis",
    mik_pred = file.path(Base, "mikropml/results/cirrhosis_mikropml_seed%d.csv"),
    mik_time = file.path(Base, "mikropml/timing/cirrhosis_mikropml_seed%d.txt"),
    dm_result = file.path(Base, "DeepMicro/results/abundance_Cirrhosis_result_ae20.txt"),
    dm_time   = file.path(Base, "DeepMicro/timing/deepmicro_cirrhosis_seed%d.txt"),
    q_run  = file.path(Base, "qiime2/results/qiime2_cirrhosis_seed%d"),
    q_time = file.path(Base, "qiime2/timing/qiime2_cirrhosis_seed%d.txt")),
  
  parkinson = list(
    label    = "Parkinson's (n=148)",
    positive = "parkinson",
    q_positive = "Parkinson",
    mik_pred = file.path(Base, "mikropml/results/parkinson_mikropml_seed%d.csv"),
    mik_time = file.path(Base, "mikropml/timing/parkinson_mikropml_seed%d.txt"),
    dm_result = file.path(Base, "DeepMicro/results/parkinson_features_result_ae20.txt"),
    dm_time   = file.path(Base, "DeepMicro/timing/deepmicro_parkinson_seed%d.txt"),
    q_run  = file.path(Base, "qiime2/results/qiime2_parkinson_seed%d"),
    q_time = file.path(Base, "qiime2/timing/qiime2_parkinson_seed%d.txt")))
  
Tools  <- c("mikropml", "DeepMicro", "QIIME2")

colors <- c(mikropml = "#0072B2", DeepMicro = "#D55E00", QIIME2 = "#009E73")


# Reading the Files

# This reads on time file at a time and outputs run time in seconds and peak memory in MiB
read_time_file <- function(file) {
  if (!file.exists(file)) return(NULL)
  lines <- readLines(file, warn = FALSE)
  get <- function(key) sub(".*: ", "", grep(key, lines, value = TRUE)[1])  # text after the colon
  if (get("Exit status") != "0") return(NULL)                               # skip failed runs
  parts <- as.numeric(strsplit(get("Elapsed"), ":")[[1]])                   # "1:11.45" or "2:24:12"
  seconds <- if (length(parts) == 3) parts[1] * 3600 + parts[2] * 60 + parts[3]
  else parts[1] * 60 + parts[2]
  list(runtime = seconds,
       memory  = as.numeric(get("Maximum resident")) / 1024)                # KB -> MiB
}


# Collects runtime or memory from one tool across datasets and seeds
collect_time <- function(tool, path_name, what) {
  rows <- list() # empty list to add to
  for (d in names(datasets)) { # loop over the three datasets
    for (s in seeds) { # loop over the 5 seeds (1,2,3,4,5)
      t <- read_time_file(sprintf(datasets[[d]][[path_name]], s))
      if (is.null(t)) next
      rows[[length(rows) + 1]] <- data.frame(dataset = d, tool = tool, seed = s, value = t[[what]])
    }
  }
  if (length(rows) == 0) NULL else do.call(rbind, rows)
}

# Read a QIIME2 export (.tsv) from a folder. Returns NULL if the folder is empty.
read_qiime_tsv <- function(folder) {
  f <- list.files(folder, pattern = "\\.tsv$", full.names = TRUE)
  if (length(f) == 0) return(NULL)
  read.delim(f[1], check.names = FALSE, stringsAsFactors = FALSE)
}

# Calculating the metrics (accuracy, precision, auroc) from one singular run

# g is a table with two columns: true label (0 = healthy, 1 = disease)
# and predicted probability of disease  
# accuracy calculated as fraction of test samples called correctly 
get_accuracy <- function(g) {
  predicted <- as.integer(g$pred_prob >= cutoff)          # 1 if probability is above the cutoff, 0 if not 
  mean(predicted == g$true_label)                         # fraction called correctly
}
# Calculates precision / how many samples were called disease / how many really were disease
get_precision <- function(g) {
  predicted <- g$pred_prob >= cutoff
  tp <- sum(predicted & g$true_label == 1)                # true positives
  fp <- sum(predicted & g$true_label == 0)                # false positives
  if (tp + fp == 0) NA else tp / (tp + fp)                # of those called disease, how many were
}

# AUROC = The chance that a random diseased sample gets a higher score than a random healthy one
get_auroc <- function(g) {
  n_pos <- sum(g$true_label == 1)
  n_neg <- sum(g$true_label == 0)
  (sum(rank(g$pred_prob)[g$true_label == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

# Calculate the metric functions to every dataset and seed of one tool
# `preds` has columns: dataset, seed, true_label, pred_prob.
score_runs <- function(preds, tool, metric_fn) {
  if (is.null(preds)) return(NULL)
  rows <- list()
  for (d in unique(preds$dataset)) { # each dataset there are predictions for
    for (s in unique(preds$seed[preds$dataset == d])) { # each seed in that dataset
      one_run <- preds[preds$dataset == d & preds$seed == s, ]
      # compute metric for one run and store it 
      rows[[length(rows) + 1]] <- data.frame(dataset = d, tool = tool, seed = s,
                                             value = metric_fn(one_run))
    }
  }
  do.call(rbind, rows) # build a table for all of the metrics 
}

# Combining and testing all of these results now 

# Here we stack the tools' tables and turn the dataset/tool into factors
combine <- function(...) {
  df <- do.call(rbind, list(...))                          # NULLs (missing tools) are skipped
  df$dataset <- factor(df$dataset, levels = names(datasets),
                       labels = sapply(datasets, function(x) x$label))
  df$tool <- factor(df$tool, levels = Tools)
  df
}
  
# Calculate the mean and SD for each tool in each dataset
make_summary <- function(df) {
  rows <- list()
  for (d in levels(df$dataset)) for (t in Tools) {
    v <- df$value[df$dataset == d & df$tool == t] # the specific tools value in the dataset
    v <- v[!is.na(v)]                             # drop missing values
    if (length(v) == 0) next                      
    rows[[length(rows) + 1]] <- data.frame(dataset = d, tool = t, n_runs = length(v),
                                           mean = mean(v),
                                           sd = if (length(v) > 1) sd(v) else NA)
  }
  do.call(rbind, rows)
}

# Using a wilcoxon rank-sum test to find statistical differences between metrics for each pair of tools within a dataset

make_tests <- function(df) {
  rows <- list()
  for (d in levels(df$dataset)) {
    for (pair in combn(Tools, 2, simplify = FALSE)) { # all pairs (1,2) (1,3) (2,3)
      x <- df$value[df$dataset == d & df$tool == pair[1]] # tool A's runs 
      y <- df$value[df$dataset == d & df$tool == pair[2]] # tool B's runs
      # perform the wilcoxon test on the two tools 
      p <- if (length(x) >= 3 && length(y) >= 3) suppressWarnings(wilcox.test(x, y)$p.value) else NA
      rows[[length(rows) + 1]] <- data.frame(dataset = d, tool1 = pair[1], tool2 = pair[2], p_raw = p)
    }
  }
  tests <- do.call(rbind, rows)
  tests$p_adj <- NA # column for adjusted p values
  for (d in unique(tests$dataset)) {                       # Holm adjustment within each dataset
    i <- tests$dataset == d
    tests$p_adj[i] <- p.adjust(tests$p_raw[i], method = "holm")
  }
  # turns p-values into stars based on level for graphing 
  tests$stars <- as.character(cut(tests$p_adj, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                  labels = c("***", "**", "*", "ns")))
  tests
}

# Graphing each metric with SD bars and statistical significance brackets 

make_plot <- function(df, tests, ylab, log_scale = FALSE, free_y = FALSE, chance_line = NULL) {
  p <- ggplot(df, aes(x = tool, y = value, colour = tool)) + # x = tool and y = metric 
    geom_jitter(width = 0.12, height = 0, size = 3, alpha = 0.6) +        # one dot per run
    stat_summary(fun = mean,                                              # mean +/- SD
                 fun.min = function(x) mean(x) - ifelse(length(x) > 1, sd(x), 0),
                 fun.max = function(x) mean(x) + ifelse(length(x) > 1, sd(x), 0),
                 geom = "pointrange", size = 1, colour = "black") +
    facet_wrap(~ dataset, scales = if (free_y) "free_y" else "fixed") +   # one panel per dataset
    scale_colour_manual(values = colors) +
    labs(x = NULL, y = ylab) +
    theme_minimal(base_size = 22) +
    theme(legend.position = "none",
          strip.text  = element_text(face = "bold", size = 18),               # panel titles a bit smaller
          axis.text.x = element_text(angle = 30, hjust = 1, size = 16))       # tilt the tool names
  
  if (log_scale)  p <- p + scale_y_log10(labels = scales::comma)
  if (!log_scale) p <- p + expand_limits(y = 0)
  if (!is.null(chance_line)) p <- p + geom_hline(yintercept = chance_line, linetype = "dashed")
  
  # Add significance brackets for every pair that has a p-value.
  tests <- tests[!is.na(tests$p_adj), ] # only pairs that actually have tests
  if (nrow(tests) > 0) {
    tests$dataset <- factor(tests$dataset, levels = levels(df$dataset))
    tests$x1 <- match(tests$tool1, levels(df$tool))                       # bracket left end
    tests$x2 <- match(tests$tool2, levels(df$tool))                       # bracket right end
    tests$level <- ave(seq_len(nrow(tests)), tests$dataset, FUN = seq_along)  # stack brackets
    top <- tapply(df$value, df$dataset, max, na.rm = TRUE)                # tallest dot per panel
    base <- as.numeric(top[as.character(tests$dataset)])
    tests$y <- if (log_scale) base * 1.5^tests$level else base * (1 + 0.12 * tests$level)
    p <- p +
      geom_segment(data = tests, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE) +
      geom_text(data = tests, aes(x = (x1 + x2) / 2, y = y, label = stars),
                inherit.aes = FALSE, vjust = -0.3, size = 7)
  }
  p
}

# Here is a function to call once that does the summary, tests, and graphing all at once 
report <- function(df, name, ylab, digits = 3, ...) {
  summary_tbl <- make_summary(df) # mean and SD table
  tests_tbl   <- make_tests(df) # significance table
  
  # print both tables to the console to read
  cat("\n=====", name, "=====\n")
  show <- summary_tbl; show$mean <- round(show$mean, digits); show$sd <- round(show$sd, digits) # round for display
  print(show, row.names = FALSE)
  cat("\nSignificance tests (Holm-adjusted Wilcoxon; NA = fewer than 3 runs for a tool):\n")
  print(tests_tbl, row.names = FALSE)
  
  # save both files as CSV Files to open in excel 
  write.csv(summary_tbl, file.path(out, "tables", paste0(name, "_summary.csv")), row.names = FALSE)
  write.csv(tests_tbl,   file.path(out, "tables", paste0(name, "_tests.csv")),   row.names = FALSE)
  
  # draw the graph and save it as a PNG 
  p <- make_plot(df, tests_tbl, ylab, ...)
  ggsave(file.path(out, "figures", paste0(name, ".png")), p,
         width = 15, height = 7, dpi = 300, bg = "white")
  invisible(summary_tbl)
}

# Loading the results of each tool:

# 1. Mikropml's Results - one CSV per run that holds true label and predicted prob
mik_preds <- NULL                                          # start with an empty table
for (d in names(datasets)) for (s in seeds) {              # every dataset x seed
  f <- sprintf(datasets[[d]]$mik_pred, s)                  
  if (!file.exists(f)) { message("missing mikropml file: ", f); next }
  p <- read.csv(f)                                         # read the CSV
  # Add this run's rows to the big table, tagged with its dataset and seed.
  mik_preds <- rbind(mik_preds, data.frame(dataset = d, seed = s,
                                           true_label = p$true_label, pred_prob = p$pred_prob))
}

# 2. QIIME2 - Two exported files per run: probability columns per class and true class of each sample, matched by sample id 
qiime_preds <- NULL
for (d in names(datasets)) for (s in seeds) {
  run   <- sprintf(datasets[[d]]$q_run, s)                           # this run's folder
  probs <- read_qiime_tsv(file.path(run, "export_probabilities"))    # probabilities
  truth <- read_qiime_tsv(file.path(run, "export_test_targets"))     # true labels
  if (is.null(probs) || is.null(truth)) { message("missing QIIME2 export: ", run); next }
  pos <- datasets[[d]]$q_positive                                     # name of the disease class
  # merge() joins the two tables by sample ID (the first column of each).
  # probs[[pos]] is the probability column for the disease class.
  m <- merge(data.frame(id = probs[[1]], pred_prob = probs[[pos]]),
             data.frame(id = truth[[1]], label = truth[[2]]), by = "id")
  # Convert the text label to 1 (disease) / 0 (healthy) to match the other tools.
  qiime_preds <- rbind(qiime_preds, data.frame(dataset = d, seed = s,
                                               true_label = as.integer(m$label == pos),
                                               pred_prob = m$pred_prob))
}

# 3. DeepMicro - no per-sample predictions, results have one row per file per run
# contains method, auc, accuracy, recall, precision

dm_results <- NULL
for (d in names(datasets)) {
  f <- datasets[[d]]$dm_result
  if (!file.exists(f)) { message("missing DeepMicro file: ", f); next }
  r <- read.csv(f, header = FALSE, stringsAsFactors = FALSE)         
  names(r)[1:6] <- c("method", "auroc", "accuracy", "recall", "precision", "f1")   # name first 6 columns
  # Keep only the chosen setting (DM_METHOD) and the LAST 5 rows = your 5 real runs.
  # (This drops an earlier manual test row if one is at the top of the file.)
  r <- tail(r[r$method == dm_method, ], length(seeds))
  dm_results <- rbind(dm_results, data.frame(dataset = d, seed = seq_len(nrow(r)),
                                             r[, c("auroc", "accuracy", "precision")]))
}

# take one DeepMicro column (e.g. "accuracy") and reshape it to the
# same layout as the other tools' tables (dataset, tool, seed, value).
dm_column <- function(col) {
  if (is.null(dm_results)) return(NULL)
  data.frame(dataset = dm_results$dataset, tool = "DeepMicro",
             seed = dm_results$seed, value = dm_results[[col]])
}

# Now find runtime for all of the tools\

runtime <- combine(
  collect_time("mikropml",  "mik_time", "runtime"),    # (A) mikropml
  collect_time("DeepMicro", "dm_time",  "runtime"),    # (B) DeepMicro
  collect_time("QIIME2",    "q_time",   "runtime"))    # (C) QIIME2

# Log scale since mikropml takes thousands of seconds and DeepMicro tens of seconds,
# so a normal axis would squash DeepMicro to nothing.
report(runtime, "1_runtime", "Runtime per run (seconds, log scale)",
       digits = 1, log_scale = TRUE, free_y = TRUE)

# Now find peak memory of each tool 

memory <- combine(
  collect_time("mikropml",  "mik_time", "memory"),     # (A) mikropml
  collect_time("DeepMicro", "dm_time",  "memory"),     # (B) DeepMicro
  collect_time("QIIME2",    "q_time",   "memory"))     # (C) QIIME2

report(memory, "2_memory", "Peak memory per run (MiB)", digits = 0, free_y = TRUE)

# find precision for each tool 

precision <- combine(
  score_runs(mik_preds,   "mikropml", get_precision),  # (A) computed from mikropml's predictions
  dm_column("precision"),                              # (B) DeepMicro reports precision itself
  score_runs(qiime_preds, "QIIME2",   get_precision))  # (C) computed from QIIME2's predictions

report(precision, "3_precision", "Precision")

# now find accuracy for each tool

accuracy <- combine(
  score_runs(mik_preds,   "mikropml", get_accuracy),   # (A) mikropml
  dm_column("accuracy"),                               # (B) DeepMicro (from its file)
  score_runs(qiime_preds, "QIIME2",   get_accuracy))   # (C) QIIME2

report(accuracy, "4_accuracy", "Accuracy")

# now find auroc for each tool

auroc <- combine(
  score_runs(mik_preds,   "mikropml", get_auroc),      # (A) mikropml
  dm_column("auroc"),                                  # (B) DeepMicro's own AUC value
  score_runs(qiime_preds, "QIIME2",   get_auroc))      # (C) QIIME2

report(auroc, "5_auroc", "AUROC (dashed line = chance)", chance_line = 0.5)

# Comparing Autoencoders
# I did this separate analysis where I noticed that DeepMicro performed the worst so I wanted to see if adjusting this could 
# improve its metrics
# I only did AUC since thats the main metric used in this analysis, memory and runtime was about the same for each autoencoder #
dm_base    <- c(colorectal = "UserDataOTU", cirrhosis = "abundance_Cirrhosis", parkinson = "parkinson_features")
dm_configs <- c("AE-8" = "ae8", "AE-20" = "ae20", "AE-64" = "ae64", "No AE" = "noae")

# Read every file and keep only the AUROC (column 2) of the last 5 rows (your 5 seeds).
ae <- NULL
for (d in names(dm_base)) for (cfg in names(dm_configs)) {
  f <- file.path(Base, "DeepMicro/results", paste0(dm_base[[d]], "_result_", dm_configs[[cfg]], ".txt"))
  r <- tail(read.csv(f, header = FALSE), length(seeds))
  ae <- rbind(ae, data.frame(dataset = d, config = cfg, auroc = r[[2]]))
}
ae$config  <- factor(ae$config, levels = names(dm_configs))   # keep the left-to-right order
ae$dataset <- factor(ae$dataset, levels = names(datasets), labels = sapply(datasets, function(x) x$label))

# Graph: dots = runs, black = mean +/- SD, one panel per dataset.
p_ae <- ggplot(ae, aes(config, auroc)) +
  geom_hline(yintercept = 0.5, linetype = "dashed") +                 # coin-flip line
  geom_jitter(width = 0.12, height = 0, size = 3, alpha = 0.6) +      # one dot per run
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1),        # mean +/- 1 SD
               geom = "pointrange", colour = "black") +
  facet_wrap(~ dataset) +
  labs(x = NULL, y = "AUROC", title = "DeepMicro: effect of the autoencoder") +
  theme_minimal(base_size = 20)
ggsave(file.path(out, "figures", "6_deepmicro_autoencoder.png"), p_ae, width = 12, height = 6, dpi = 300, bg = "white")



