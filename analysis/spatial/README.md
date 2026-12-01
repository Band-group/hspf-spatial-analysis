# Snakemake workflow for `analysis/spatial`

This pipeline is organised into folders containing snakemake files that run various workflows. 

To ease the replication process a master file named **master.snakefile** calls snakefiles to run different modules or group of tasks as follows:
- [`rules/grid.snakefile`](rules/grid.snakefile): which generates global spatial polygons and grids
- [`rules/hbs.snakefile`](rules/hbs.snakefile): computes global HbS frequency surfaces using R-INLA.
- [`rules/hspf.snakefile`](rules/hspf.snakefile): implements the main regression models for *Pf* allele frequencies, as described in the paper
- [`rules/figures.snakefile`](rules/figures.snakefile): generates figure components for the manusript

The input HbS data for this pipeline can be found in [`input/cleanHbSdata.csv`](input/cleanHbSdata.csv) and the input *Pf* data can be found in [`input/hbs-pf-v8.sqlite`](input/hbs-pf-v8.sqlite).

There are also additional scripts which were used to prepare the HbS and Pf genotype data for the above analysis.

## Running the pipeline

To run the pipeline, first follow the [installation instructions below](#pipeline-installation); then a command like
```sh
snakemake -s master.snakefile --configfile config/config-main.yaml --cores 1
```
would run the pipeline using 1 core on your local machine. Note that this command line needs to run inside the subfolder `analysis/spatial/`. See the [snakemake documentation](https://snakemake.readthedocs.io/en/stable/) for other ways to run snakemake.

Further pipeline details can be found in [pipeline details](./pipeline.md).

## Configuration

The master snakefile relies on a configuration file that specifies various aspects of what the pipeline will compute.  The config file used for the main analysis in the paper can be found in [`config/config-main.yaml`](config/config-main.yaml).  This includes choices on: the *Pf* dataset used, hyperparameters of the HbS model, the type and size of the grid cells used, a choice of covariates for HbS and *Pf* models, spatial criteria to select *Pf* data, the *Pf* loci of interest, and spatial domains of analysis. The file [`config/config-main.yaml`](config/config-full.yaml) includes a larger set of specifications required to replicate all results presented in the manuscript and supplementary material.

## Pipeline installation

### Installing dependencies

The pipeline has several dependencies which must be installed before use.  Dependencies include:

- snakemake (v8 or above)
- R (we tested this using in version v4.4.0)
- The R-INLA package (tested using v22.08.24 and v24.12.11) and its dependencies.
- The TMB package (tested using v1.9.17)
- A standard set of packages for geographical modelling, including sf and stars.

Once R is installed, you should be able to install the `hspfspatial` package (in the top level folder) which will also ensure these prerequisites are in place.  Please make sure that the installation of all R packages was successful before running the pipeline.

### Data prerequisites

To replicate the analysis, you also need to create a `geodata/` folder (excluded from github) in `hspf-spatial-analysis/analysis/spatial/` with the prerequisite large geographical data files in.  The needed prerequisite files are:

- HbS map by Piel et al.: `2013_Sickle_Haemoglobin_HbS_Allele_Freq_Global_5k_Decompressed.tif` 
- spatial polygons (countries): `naturalearthdata.Rdata` 
- country borders (simplified): `ne_110m_admin_0_countries` ,`adm1`, and `adm2` folders containing shape files
- malaria prevalence (covariate) raster data: `2024_GBD2023_Global_PfPR_2000.tif`

A .zip file of the folder geodata (772 Mb zipped, 1.74 Gb unzipped) is available here:

[https://bandgroup.org/resource/12/geodata.zip](https://bandgroup.org/resource/12/data/geodata.zip)

To install, you could use this:
```sh
cd geodata
curl -O https://bandgroup.org/resource/12/data/geodata.zip
unzip geodata.zip
rm geodata.zip
cd ..
```

(Note that the code `geodata::elevation_global()` used in the pipeline will also download elevation data in the folder `geodata/`.)

Please contact the authors of the paper if you need help to access the data or install the prerequisite R packages.


