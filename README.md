# The Period–Cohort Annuity Valuation Gap under Mortality Model Uncertainty

Giovanna Bimonte, Ivan Gallo and Maria Russolillo

## Data

Download the Italian 1×1 death rates, exposures and death counts from the Human Mortality Database. Use the full age range and all three populations. Place `Mx_1x1.txt`, `Exposures_1x1.txt` and `Deaths_1x1.txt` in `data/`. The study uses the 26 February 2026 data release. [HMD Italy](https://www.mortality.org/Country/Country?cntr=ITA)

The EIOPA euro term-structure workbook for 31 December 2019 is included in `data/`. The four input checksums are listed in `data/input_manifest.csv`.

## R environment

Use R 4.5.1. From the repository directory, run the following in R to install the packages specified in `renv.lock`. Source packages require build tools, including Rtools45 on Windows.

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
dir.create("r-lib", showWarnings = FALSE)
renv::restore(library = normalizePath("r-lib"), prompt = FALSE)
```

## Run

From the repository directory, run the complete analysis with

```sh
Rscript --vanilla run_all.R --bootstrap
```

To distribute the bootstrap across four workers, run the mortality and annuity analysis first, followed by the parallel bootstrap.

```sh
Rscript --vanilla run_all.R
Rscript --vanilla bootstrap.R --workers=4
```

## Results

The scripts write the numbered tables and figures to `results/`. Bootstrap outputs, including Table 11 and Figure 5, are in `results/bootstrap/`. The supplied results are in `reported/`.

Each bootstrap population has 1,000 replicates and each replicate covers 2020–2050. In `relative_gap_by_year_all_replicates.csv`, `rel_gap` is the difference between cohort and period annuity values divided by the period value. Table 11 reports the distribution of the replicate means in per cent. Figure 5 shows the median and the 2.5th and 97.5th percentiles separately for each year.
