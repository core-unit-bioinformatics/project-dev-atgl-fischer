The repository contains the scripts to process the data for project ATGL, Prof. Fischer AG. This is a spatial transcriptomics project led by [Dr. Katharina Botterman](mailto:katharina.bottermann@hhu.de). It includes 10x Genomics Visium (spatial transcriptomics) data of cardiac tissue 24 h after ischemia/reperfusion injury from adipocyte-specific (iAdipoQCre) ATGL-KO mice.

# Data types:
The data is spatial transcriptomics and it contains 6 ctrl vs ATGL KO.

Minimal summary of data types and biological samples

|slide|        	genotype_long|                	GT| 	sample_no|
|---|---|---|---|
|V11B04-025_A1|	iAdipoQCre_het_ATGL_flox_homo|	KO|     	643-1_A1_manualAlignment2|
|V11B04-025_B1|	iAdipoQCre_wt_ATGL_flox_homo| 	Control|	643-2_B1|
|V13M06-374_A1|	iAdipoQCre_wt_ATGL_flox_homo| 	Control|	949-5_spaceranger_count|
|V13M06-374_B1|	iAdipoQCre_het_ATGL_flox_homo|	KO|     	949-6_spaceranger_count|
|V13M06-374_C1|	iAdipoQCre_wt_ATGL_flox_homo| 	Control|	949-7_spaceranger_count|
|V13M06-374_D1|	iAdipoQCre_het_ATGL_flox_homo|	KO|     	949-8_spaceranger_count|


## Data / public accession

The raw data are available under this accession:

[E-MTAB-12700](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-12700)

## Data / HHU-internal

The data are available under the GTL project IDs P949 and P643. The data/project store on HILBERT will be archived.

# Rerunning the analysis

## Instructions
The analysis is written in R and documented in quarto notebooks. The ".qmd" scripts can either be run directly or can be converted into ".R" scripts and run as such.

To convert to ".R":
- create an env that contains knitr
- convert your ".qmd" scripts:

```bash
    mamba env create -f quarto_env.yaml -p ./quarto_env/
    conda activate quarto_env.yaml
    R
    Rscript -e "library(knitr); knitr::purl('<my_script.qmd>', documentation =2)"
```

To recreate the analysis, follow the next steps.

- create environment
- optional: start Rstudio - if you want to modify the script
- render from Rstudio or from command line

The required environments can be found in: `./project-dev-fischer-spatial/envs_yaml/`.
USE ONLY seurat5.0.0 because it is the only version that allows plotting with changing the spot dimension, and this is very important for this project because the data was processed in batches and one consequence was different spot dimension.

### run script
- local

```bash
    mamba env create -f <my_env.yaml> -p ./<my_env>/
    conda activate ./<my_env>
    ## render from CLI
    quarto render <my_script.qmd> --to html
```


- hpc

```bash
    ## create env locally, pack it and move it to hilbert
    mamba env create -f <my_env.yaml> -p ./<my_env>/
    conda activate condapack
    conda pack -p ./<my_env>/ -o <my_env.tar.gz>

    ## unpack on Hilbert
    mkdir -p ./<my_env>/
    tar -xzf <my_env.tar.gz> -C <my_env>

    conda activate ./<my_env>/
    conda unpack
    conda deactivate

    ## render from CLI

    conda activate ./<my_env>/
    quarto render <my_script.qmd> --to html
```

# repo organization

- annotations - annotations, raw input from client that is then exported to .tsv and normalized
- docs  - presentations, papers
- env_yaml - yaml files necesary to reproduce the analysis
- samples - the samplesheet necessary to run nxf pipelines (e.g. "scrnaseq" from Nextflow, renamed as "spatialvi")
- codebase  - the scripts necessary to repreduce the analysis
- scripts - scripts for processing the input in the "annotations" directory
- CITATION.md
- LICENSE
- pyproject.toml
- README.md


## codebase:
- 01_nextflow_spatialvi - scripts to run the nextflow pipeline on hilbert
- 02_spatial_transcriptomics_scripts
