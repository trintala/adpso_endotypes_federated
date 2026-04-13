# Federated clustering analysis of AD and Psoriasis skin samples

This repository contains scripts for replicating the clustering analysis for BIOMAP endotype discovery. Currently, the following functionality is provided: data preparation, data quality control, clustering analysis, clustering stability analysis and differential expression analysis. Each of the provided scripts contains configuration sections that need to be edited to match the user data.

## Installation

With [docker/Dockerfile](docker/Dockerfile) we provide the user with a Docker definition file that generates a container with the necessary packages installed. 

```bash
WORK_DIR=.
IMAGE_NAME=cops

cd $WORK_DIR
#remove Docker containers, images and build cache
docker system prune -a

#create Docker image
docker build -t $IMAGE_NAME docker/ >docker/$IMAGE_NAME.image.out 2>docker/$IMAGE_NAME.image.err
docker save $IMAGE_NAME | gzip > docker/$IMAGE_NAME.image.tar.gz

#run R interactively, remove container automatically
docker run --rm -it -v $WORK_DIR:/wd -w /wd --name BIOMAP $IMAGE_NAME R #source("test/test.R", print.eval=T)

#execute R script non-interactively, remove container automatically
docker run --rm -it -v $WORK_DIR:/wd -w /wd --name BIOMAP $IMAGE_NAME Rscript test/test.R
```

With [singularity/Singularity](singularity/Singularity) we furthermore provide a definition file for generating a Singularity image. 

```bash
WORK_DIR=.
IMAGE_NAME=cops

cd $WORK_DIR
#create Singularity image based on Singularity definition file
singularity build singularity/$IMAGE_NAME.image.sif singularity/Singularity

#alternative: create Singularity image based on previously generated Docker archive
singularity build singularity/$IMAGE_NAME.image.sif docker-archive:docker/$IMAGE_NAME.image.tar.gz

#run Singularity image 
singularity run singularity/$IMAGE_NAME.image.sif
```

Alternatively, COPS can be installed with the following commands:

```R
# Tested with R 4.4.1 and Bioconductor 3.20
install.packages("remotes")

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install()
bioc_dependencies <- c(
  "ANF", 
  "AnnotationDbi", 
  "biomaRt", 
  "fgsea", 
  "GSVA", 
  "iClusterPlus", 
  "MOFA2", 
  "org.Hs.eg.db", 
  "ROntoTools", 
  "STRINGdb", 
  "ComplexHeatmap")
BiocManager::install(bioc_dependencies)
remotes::install_github("theislab/kBet")
remotes::install_github("trintala/IntNMF")
remotes::install_github("UEFBiomedicalInformaticsLab/COPS")
```

## Specification of expression data

The expression matrices must be (gene x samples) with row names corresponding to ENSEMBL gene IDs and saved as .csv files. 

## Specification of phenotype data (optional)

Differences in regard to clinical parameters help to understand/characterize the detected endotypes. Incorporation of clinical parameters is not required to succesfully run the analysis. However, we encourage the partner to supplement the expression data with as many clinical parameters as possible. Please see [data/dictionary.xlsx](data/dictionary.xlsx) for a formal description of variables under consideration and [prepare_data.R](prepare_data.R) for how to prepare the data for cluster analysis.

Column names must match "variable_name", respective values must meet "specification" provided in the data dictionary. Row names of the resulting phenotype file are required to match the column names of the expression matrix.

## Workflow

The federated analysis comprises 2 steps: (1) preparing phenotype data ([prepare_data.R](prepare_data.R)) and (2) performing the cluster analysis ([analyse_clusters.R](analyse_clusters.R)).

## Output

Analysis results are written to the "output" directory and comprise
* QC images generated from expression data (ad_histogram.png, ad_pca.png)
* clustering results (ad_deg_comparison.png, ad_cluster_membership.csv)
* summary statistics for differential expression analysis (ad_degs.csv)
* summary statistics for association analysis (ad_scores.csv, ad_scores_full.csv, ad_phenodata_summary_chisq.test.csv, ad_phenodata_summary_t.test.csv, ad_phenodata_summary_wilcox.test.csv)
