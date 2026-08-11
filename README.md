# Modeling Blood Glucose Dynamics Using Nonlinear Regression

A statistical study of how insulin, carbohydrate intake, heart rate, and related signals drive short-term blood-glucose response, using nonlinear regression in R.

> MSc Data Science — Statistics project. Author: Isha Adhikari.

## Overview

Blood glucose responds to food, insulin, and physical activity in a non-linear way. This project models next-interval blood glucose (`bg+1:00`) as a function of six predictors across ~22,000 samples, comparing several polynomial specifications to find the best-fitting, well-behaved model.

## Key features

- **Exploratory data analysis** — time-series plots of glucose and predictors, distributions, correlation analysis, and predictor-vs-target scatter with fitted trends.
- **Nonlinear regression** — multiple polynomial model specifications estimated by least squares and compared on fit quality.
- **Model diagnostics** — residual analysis and comparison across candidate models to select the most reliable specification.
- **Reproducible figures** — all plots saved to disk as the script runs.

## Predictors and target

- **Target:** `bg+1:00` — blood glucose at the next time step (mmol/L)
- **Predictors:** mean blood glucose, insulin sum, carbohydrate sum, mean heart rate, and two further physiological signals

## Tech stack

R · ggplot2 · corrplot · MASS · gridExtra

## How to run

```r
# install dependencies once
install.packages(c("ggplot2", "corrplot", "gridExtra", "MASS"))

# update the dataset path at the top of the script, then:
source("Assignment.R")
```

The script runs the full analysis end to end — preliminary data analysis (Task 1) followed by nonlinear regression modelling and diagnostics (Task 2) — and writes all figures to the working directory.

## Note on data

The dataset is referenced by a local path inside `Assignment.R`; update that path to point to your copy of the data before running.
