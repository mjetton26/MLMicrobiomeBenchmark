# MLMicrobiomeBenchmark
A project benchmarking three ML tools using the random forest classifier to classify disease from microbiome data.
The three tools are mikropml, DeepMicro, and QIIME2 q2-sample-classifier. Each tool was run on three publicly available datasets, using 5 random seeds and 80/20 test/train splits. The metrics compared were runtime, memory, precision, accuracy, and AUROC.

## Repository Layout
```
MLMicrobiomeBenchmark/
├── README.md
└── MLMicrobiome/
    ├── Data/                  # Datasets not downloaded from the tools
    ├── mikropml/              # data/, results/, timing/, mikrop_run.R
    ├── DeepMicro/             # data/, results/, timing/
    ├── qiime2/                # data/, results/, timing/
    ├── analysis/              # figures/ and tables/ made by the R analysis
    ├── prep_data.R            # converts the data tables from one format to the formats for other tools
    └── analysis_simple.R      # analysis pipeline for statistics and figures
```

## 1. Installation
To install the tools, you need a Linux or macOS terminal; everything needed will be included in this README.

### Install Miniconda (Used for DeepMicro and QIIME2)
```
# Linux (x86_64)
~$ wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
~$ bash Miniconda3-latest-Linux-x86_64.sh      # press Enter, type "yes" to accept, accept the default location
~$ source ~/.bashrc                            # or close and reopen the terminal
~$ conda --version                             # should print a version number                     # should print a version number
```

### Installing mikropml
Install R if you do not already have it, then run:
```
install.packages("mikropml")
library(mikropml)
packageVersion("mikropml")
```

### Installing DeepMicro
DeepMicro requires an older version of Python, so give it its own conda environment.
```
~$ conda create -n deep_env python=3.6 -y      
~$ conda activate deep_env
~$ pip install tensorflow==1.13.1 keras==2.2.4 scikit-learn==0.20.3 numpy==1.16.2 h5py==2.10.0 pandas matplotlib

~$ git clone https://github.com/minoh0201/DeepMicro MLMicrobiome/DeepMicro
~% cd MLMicrobiome/DeepMicro
~% git checkout b0502a0
~$ python DM.py --help   # prints a list of options
```

### Installing QIIME2 / q2-sample-classifier
QIIME2 is another Python package, but it recommends using Miniconda to install it. The steps to do that are as follows:
```
~$ conda env create \
     --name qiime2 \
     --file
~$ https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.1/amplicon/released/qiime2-amplicon-ubuntu-latest-conda.yml

~$ conda activate qiime2
~$ qiime sample-classifier --help
```

## 2. Preparing the Data
The three tools all want the data in three different formats. I would begin with the otu-small.csv whose path is:
/MLMicrobiome/mikropml/data/otu-small.csv
From here, you can follow along with the steps in the R script data_prep.R, but the data should be formatted for each tool like:

### 2.1 mikropml
Mikropml needs one table with one row per sample, with the first column holding the label dx and every other column holding the OTU. 
It should look like this:
```
dx,Otu00001,Otu00002,Otu00003,Otu00004
normal,350,0,12,5
cancer,12,40,0,201
normal,98,7,33,0
```

### 2.2 DeepMicro
DeepMicro requires two files, the first one being a features file with one row per sample and one column per OTU, with no header and no sample ID:
```
350,0,12,5
12,40,0,201
98,7,33,0
```

The other file should be a labels file with a 0 or 1 per line, in the same row order:
```
0
1
0
```

### 2.3 QIIME2

QIIME needs a file with OTUs as rows and samples as columns: 
```
#OTU ID	S1	S2	S3
Otu00001	350	12	98
Otu00002	0	40	7
Otu00003	12	0	33
Otu00004	5	201	0
```

It also requires a metadata file with sample IDs matching the columns from the first table:
```
sample-id	dx
S1	normal
S2	cancer
S3	normal
```

After running the conversion in the R script, the QIIME2 table has to be turned into a .qza file through the command line
by following these commands:

```
~$ conda activate qiime2
~$ biom convert \
     -i /MLMicrobiome/qiime2/data/qiime2_feature_table.tsv \
     -o colo_feature_table.biom \
     --table-type="OTU table" \
     --to-hdf5

~$ qiime tools import \
     --input-path colo_feature_table.biom \
     --type 'FeatureTable[Frequency]' \
     --input-format BIOMV210Format \
     --output-path feature_table.qza
```

## 3. Running each Tool
Now that the small-otu table is in the right format, we can run our analysis. /usr/bin/time is wrapped into each run to track runtime and peak memory.

### 3.1 Mikropml
The code to run an analysis with mikropml is in the file mikrop_run.R, but different inputs can be parsed in, for example: 
```
~$ cd ~/MLMicrobiomeBenchmark/MLMicrobiome/mikropml
~$ mkdir -p timing results

~$ /usr/bin/time -v -o timing/otu-small.csv \
     Rscript mikrop_run.R 1 data/otu-large.csv cancer 2> timing/colorectal_seed1.txt
```

### 3.2 DeepMicro
The code to run the analysis is here: 

```
~$ conda activate deep_env
~$ cd MLMicrobiome/DeepMicro

~$ /usr/bin/time -v python DM.py \
    -r 1 \
    -cd ../DeepMicro/data/colorectal_features.csv \
    -cl ../DeepMicro/data/colorectal_labels.csv \
    --ae -dm 20 \
    -m rf \
    2> ../DeepMicro/timing/colorectal_seed1.txt
```

-r 5 runs 5 repetitions of the analysis. --ae -dm 20 implements the autoencoders, using the default autoencoders and reducing the dimensions to 20 learned dimensions before random forest classification.

### 3.3 QIIME2
The code for a QIIME2 run is as follows: 

```
~$ conda activate qiime2

~$ /usr/bin/time -v qiime sample-classifier classify-samples \
    --i-table MLMicrobiome/qiime2/data/qiime2_feature_table.qza \
    --m-metadata-file MLMicrobiome/qiime2/data/qiime2_metadata.tsv \
    --m-metadata-column dx \
    --p-estimator RandomForestClassifier \
    --p-n-estimators 500 \
    --p-test-size 0.2 \
    --p-random-state 1 \
    --p-parameter-tuning \
    --p-n-jobs 4 \
    --output-dir MLMicrobiome/qiime2/results/colorectal_seed1 \
    2> MLMicrobiome/qiime2/timing/colorectal_seed1.txt

```

### 3.4 Analysis and Graphs

All analysis was done in R using the R script data_analysis_work.R

## 4. Understanding the output

### 4.1 mikropml output

The output will be found in the file path /mikropml/results/<data_file_name>_seed<seed>.csv

This CSV file will have one row per tested sample with sample ID, seed, true label, and predicted probability.

### 4.2 DeepMicro output

Outputs will be found in /DeepMicro/results/<file_name>.txt

This will have one row per run, which will have the columns: accuracy, precision, recall, F1, and AUC.

### 4.3 QIIME2

Outputs for QIIME2 will be found in /qiime2/results/<file_name>.

The two main files will be a predictions.qza file and a probabilities.qza file, which can be unpacked using the designated script in commandline_scripts.txt
