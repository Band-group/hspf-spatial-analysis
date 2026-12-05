# Snakemake workflow for `analysis/spatial`

This folder contains a pipeline to implement the main spatial analysis in our manuscript.
It is organised into folders containing snakemake files that run various workflows. 

The entry point is `master.snakefile`, which imports the other analysis.

The input HbS data for this pipeline can be found in [`input/cleanHbSdata.csv`](input/cleanHbSdata.csv) and the input *Pf* data can be found in [`input/hbs-pf-v8.sqlite`](input/hbs-pf-v8.sqlite).

There are also additional scripts which were used to prepare the HbS and Pf genotype data for the above analysis.

## Running the pipeline

For mac users, make sure you have XQuartz installed ([software link](https://github.com/XQuartz/XQuartz/releases/download/XQuartz-2.8.6/XQuartz-2.8.6.pkg/))

Then, if not already installed, install Miniforge (Conda + Mamba) and generate a conda environment to run snakemake as follows:
```sh
mamba create -n snakemake \
  -c conda-forge \
  -c bioconda \
  python=3.12 \
  snakemake
```
After having generated the environment, activate it as follows:
```sh
conda activate snakemake
```

Then, clone this repository:
```sh
git clone https://github.com/Band-group/hspf-spatial-analysis.git
```

Then `cd` to the spatial analysis directory:
```sh
cd hspf-spatial-analysis/analysis/spatial
```
Install the R package
```sh
R CMD INSTALL hspfspatial
```

and run the snakemake pipeline as follows:

```sh
./run_pipeline.sh -n
```

Note this command will run in snakemake 'dry run' mode - you should see a printout of the jobs that will be run, something like this (abbreviated):
```
Job stats:
job                                               count
----------------------------------------------  -------
compile_TMB_code                                      1
download_and_unpack_geodata                           1
create_grid                                           5
fit_hbs_map                                           1
aggregate_HbS                                         9
aggregate_pf                                          5
aggregate_piel                                        1
fit_hspf_in_areas                                    56
create_figure1                                        1
create_figure2                                        1
plot_hspf                                            36
summarise_hspf                                       48
combine_hspf_summaries                                1
all                                                   1
total                                               215
```

To actually run the pipeline, specify a number of cores, e.g.:
```sh
./run_pipeline.sh -c1
```

...which would run the pipeline using 1 core on your local machine. Note that this command line needs to run inside the subfolder `analysis/spatial/`. See the [snakemake documentation](https://snakemake.readthedocs.io/en/stable/) for other ways to run snakemake.

Further pipeline details can be found in [pipeline details](./pipeline.md).

## Configuration

The master snakefile relies on a configuration file that specifies various aspects of what the pipeline will compute.  The config file used for the main analysis in the paper can be found in [`config/config-main.yaml`](config/config-main.yaml).  This includes choices on: the *Pf* dataset used, hyperparameters of the HbS model, the type and size of the grid cells used, a choice of covariates for HbS and *Pf* models, spatial criteria to select *Pf* data, the *Pf* loci of interest, and spatial domains of analysis. The file [`config/config-si.yaml`](config/config-si.yaml) includes a larger set of specifications required to replicate all results presented in the manuscript and supplementary material.

To run with a different config, use snakemake directly, e.g.:
```r
./run_pipeline.sh --configfile config/config-si.yaml -n
```

**Warning** It's easy to make configs (like the SI config) that can run a *lot* of jobs. Note that it takes about 2h00-2h15min to run all operations of the SI config (4386 snakemake steps) on a Apple M5 Max with 16 cores activated (-c16).

## Pipeline installation

### Installing dependencies

The pipeline has several dependencies which must be installed before use. Dependencies include:

- snakemake (v8 or above)
- R (we tested this using in version v4.4.0 and v4.6.2)
- The R-INLA package (tested using v22.08.24, v24.12.11, and v26.8.7) and its dependencies. Note that R-INLA is not on CRAN. It can be installed as follows in R:
  ```r
  install.packages("INLA",
  repos = c(CRAN = "https://cloud.r-project.org",
  INLA = "https://inla.r-inla-download.org/R/stable")
  ```
- The TMB package (tested using v1.9.17 and v.1.9.25)
- A standard set of packages for geographical modelling, including sf and stars.

Once R is installed, you should be able to install the `hspfspatial` package (in the top level folder) which will also ensure these prerequisites are in place.  Please make sure that the installation of all R packages was successful before running the pipeline.

### Data prerequisites

The pipeline relies on some geographical data which it will try to download as an initial step.  The data will be installed into the `geodata` folder.

In case you need to troubleshoot this, the needed prerequisite files are:

- HbS map by Piel et al.: `2013_Sickle_Haemoglobin_HbS_Allele_Freq_Global_5k_Decompressed.tif` 
- spatial polygons (countries): `naturalearthdata.Rdata` 
- country borders (simplified): `ne_110m_admin_0_countries` ,`adm1`, and `adm2` folders containing shape files
- malaria prevalence (covariate) raster data: `2024_GBD2023_Global_PfPR_2000.tif`

A .zip file containing these files (193 Mb zipped, 2Gb unzipped) is available here:

[https://bandgroup.org/resource/12/geodata.zip](https://bandgroup.org/resource/12/data/geodata.zip)

To install these manually, you could use this:
```sh
cd geodata
curl -O https://bandgroup.org/resource/12/data/geodata.zip
unzip geodata.zip
rm geodata.zip
cd ..
```

(But the pipeline should download/install these automatically.)

Note that the code `geodata::elevation_global()` used in the pipeline will also download elevation data in the folder `geodata/`.

### Further support

Please contact Andre Python or Gavin Band if you need help to access the data or install the prerequisite R packages.


