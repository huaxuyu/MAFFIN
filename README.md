# MAFFIN

Current release: **1.0.1**. See the [release notes](NEWS.md) for changes.

## Overview

MAFFIN is an integrated R package for metabolomics sample normalization. MAFFIN main algorithm consists of three modules, **high-quality feature selection, MS signal intensity correction, and maximal density fold change normalization**. This package also implements commonly used normalization methods and normalization evaluation functions.

<img src='man/figures/PkgStructure.png' align="mid" height="600"/>  

## Installation

Install MAFFIN 1.0.1 and its dependencies:

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("preprocessCore")
remotes::install_github("huaxuyu/MAFFIN", ref = "v1.0.1")
library(MAFFIN)
```

If you have downloaded the source package `MAFFIN_1.0.1.tar.gz`, install its
dependencies first, then install the local file:

```r
install.packages(c("polynom", "stringr"))
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("preprocessCore")
install.packages("MAFFIN_1.0.1.tar.gz", repos = NULL, type = "source")
library(MAFFIN)
```

## Usage

### Input

MAFFIN takes feature intensity table (dataframe) as input, with features in row and samples in column by default. 

Specifically, the column names are sample names. The first row includes sample group names. The input feature intensity table can be prepared in .csv format. Your input data table should be similar to this:

<img src='man/figures/ExampleDataTable.PNG' align="mid" height="200"/>  

An example input data table can also be viewed in R:
```
# View the example input data table
View(TestingData)
```

In the first row, you need to label samples by their group names. In particular,
- use **blank** for blank samples
- use **RT** for retention time
- use **QC** for normal QC samples
- use **SQC_###** for serial QC samples, where **"###"** means their relative loading amounts. For example, "SQC_1", "SQC_2" and "SQC_3" mean serial QC samples with loading amounts of 1, 2 and 3 uL, respectively.

Note, the group names of real biological samples cannot be any above.

After preparing the input feature intensity table, you are ready to read it to R.

```
# Read the input feature intensity table in .csv format.
inputTable = read.csv(filename)
# Using testing data as input
# inputTesting = TestingData
```

### MAFFIN main function
```
# Sample normalization using MAFFIN main function
MAFFINTable = MAFFINNorm(inputTable)
```

### Output
The function `MAFFINNorm` returns a list contains 4 items.
- `NormedTable` is the normalized feature intensity table (data frame) with extra columns of the data processing results.
- `NormFactor` is a named numeric vector of calculated normalization factors. Normalization factor reflects the relative concentrations of biological samples.
- `OriPRMAD` is a numeric vector of PRMADs from original data before normalization (but after MS intensity correction).
- `NormedPRMAD` is a numeric vector of PRMADs from normalized data.

In particular, three columns are added in `NormedTable` compared to the input.
- `Quality` labels the feature quality. For low-quality features, MAFFIN elaborates the reasons including Blank, RT, LowRSD, and LowCor corresponding to four feature selection criteria.
- `Model` indicates the regression model for MS intensity correction.
- `SQC_points` indicates the number of detected serial QC data that were used in MS intensity correction.

To output the normalized feature intensity table `NormedTable` to a csv file
```
# This will output a csv file in your current working directory
MAFFINTable = MAFFINNorm(inputTable, output=TRUE)

# Output to a user-defined directory
outputDir = ""  # define a directory for output
setwd(outputDir)
write.csv(MAFFINNorm(inputTable)[[1]], "normedTable.csv")
```

More descriptions are provided in R.
```
# Find more descriptions of MAFFIN output
?MAFFINNorm()
```

### Other normalization functions
```
# Sum normalization
SumNormedTable = SumNorm(inputTable)

# Median normalization
MedianNormedTable = MedianNorm(inputTable)

# Quantile normalization
QuantileNormedTable = QuantileNorm(inputTable)

# Probabilistic quotient normalization
PQNNormedTable = PQNNorm(inputTable)
```

### Normalization evaluation
MAFFIN package uses intragroup variation to evaluate the normalization results. The lower intragroup variation means better sample normalization.
```
# Calculate pooled RMAD for normalization evaluation.
prmad = EvaPRMAD(TestingData, GroupNames=c("HY", "SX", "SW", "YC"))

# Calculate pooled RSD for normalization evaluation.
prsd = EvaPRSD(TestingData, GroupNames=c("HY", "SX", "SW", "YC"))
```

When a `Quality` column is present, normalization evaluation includes only
features labeled `high`. Excluded features keep their positions in `OriPRMAD`
and `NormedPRMAD`, with `NaN` values. The standalone evaluation functions use
the groups specified in `GroupNames` and return a value for every feature.

## Citation
Yu, H., & Huan, T. (**2022**). MAFFIN: Metabolomics Sample Normalization Using Maximal Density Fold Change with High-Quality Metabolic Features and Corrected Signal Intensities. *Bioinformatics*, 38(13): 3429-3437.
