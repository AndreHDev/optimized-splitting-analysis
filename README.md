# Datasplit

Code for the paper **Optimized data splitting shows no advantage over random baselines in independent generalization testing** (TODO: authors, journal, year, DOI).

The repository compares data splitting strategies (random, stratified, Opdis, Twinning, DPS, SBSS) with respect to

1. **downstream predictive performance**: Monte Carlo cross-validation (MCCV) and nested 8-fold cross-validation, each with an independent 20% outer holdout, and
2. **stability of feature rankings** after splitting.

The distribution-preserving splitter (Opdis) is available as the R package [opdisDownsampling](https://cran.r-project.org/package=opdisDownsampling).

## Repository structure

```
Datasets/      datasets.R loads and preprocesses all datasets (raw files not included, see below)
Experiments/   one script per experiment
Utils/         splitters, models, tuning, training loops, scoring, feature selection
Visuals/       scripts that create the figures from the saved results
Results/       saved results (.rds) and the configuration of each run (config_used.yaml)
```

## Setup

The analyses were run with R 4.3.3 on Linux. Package versions are pinned with [renv](https://rstudio.github.io/renv/).

Parallelization uses `parallel::mclapply`, so Windows is only supported in single-core mode.

## Data

The synthetic datasets are generated in code. The five real-world datasets have to be downloaded and placed in `Datasets/` and path adjusted in `Datasets/datasets.R`

Preprocessing (removal of highly correlated predictors, invalid observations etc.) is done in `Datasets/datasets.R`.

## Running the experiments

### Predictive performance

Each script takes the dataset name as an argument:

```bash
Rscript Experiments/performance_mccv_classification.R      liver_dataset
Rscript Experiments/performance_nestedcv_classification.R  liver_dataset
Rscript Experiments/performance_mccv_regression.R          bodyfat_dataset
Rscript Experiments/performance_nestedcv_regression.R      bodyfat_dataset
```

Available datasets:

- Classification: `synthetic_dataset1`, `synthetic_dataset2`, `synthetic_dataset3`, `phaeno_125_dataset`, `cancer_dataset`, `liver_dataset`
- Regression: `bodyfat_dataset`, `diabetes_dataset`

Results are written to the `Results` folder.

All settings (repetitions, hyperparameter grids, seed, scoring function) are defined in the `config` list at the top of each script and saved with every run in `config_used.yaml`.

### Feature ranking stability

```bash
Rscript Experiments/feature_ranking_classification.R
Rscript Experiments/feature_ranking_regression.R
```

The dataset is set in the `dataset <- ...` line at the top of each script.
Results are written to the `Results` folder.

## Figures

| Script | Output |
|---|---|
| `Visuals/performance_optimism_heatmap.R` | Figure 2: optimism of inner performance estimates |
| `Visuals/performance_panels.R` | Figure 3 and Supplementary Firgures: performance boxplots |
| `Visuals/performance_variability_heatmap.R` | Figure 4: variability of performance estimates |
| `Visuals/feature_ranking_plots.R` | Table 3 and feature ranking plots (asks which result folder to use) |

The performance figures are saved to `Results/Combined_Panels/`.

## Citation

TODO: citation

## License

TODO: license
