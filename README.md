# D-BETEL

**Distributionally Constrained Bayesian Exponentially Tilted Empirical Likelihood**

Robust Bayesian inference under model misspecification using 
constrained optimal transport and empirical likelihood.

![R](https://img.shields.io/badge/Language-R-276DC3)
![DOI](https://img.shields.io/badge/DOI-10.1214%2F25--BA1535-orange)

## Overview

D-BETEL implements a flexible semiparametric Bayesian framework 
for robust inference under perturbations of the data-generating 
mechanism. The methodology constructs an exponentially tilted 
empirical likelihood subject to distributional constraints defined 
through a constrained optimal transport metric.

The framework facilitates interpretable posterior inference without 
requiring explicit modeling of departures from a reference 
parametric model.

### Key Features

- Robust Bayesian inference under model misspecification
- Distributionally constrained empirical likelihood
- Computationally efficient optimal transport via Sinkhorn regularization
- Robust model-based clustering and generalized linear regression
- Fair statistical learning under demographic parity constraints

## Repository Structure

| Directory | Description |
|---|---|
| `Clustering/` | Robust model-based clustering |
| `Generalised Linear Regression/` | Robust Poisson regression |
| `Demographic parity/` | Fair statistical learning |

## Robust Model-Based Clustering

The `Clustering/` directory contains scripts for studying the robustness 
of Bayesian clustering methods under perturbations of the 
data-generating mechanism.

| Script | Description |
|---|---|
| `FractionalPost_Clustering.R` | Standard and fractional posterior-based clustering |
| `DBETEL_Clustering.R` | D-BETEL-based robust clustering |

These scripts reproduce the numerical experiments presented in 
Section 3.1 of the accompanying article.

## Robust Generalized Linear Regression

The `Generalised Linear Regression/` directory contains implementations 
of robust Bayesian Poisson regression.

The numerical experiments compare:

- Standard Bayesian inference
- D-BETEL-based inference
- Bayesian exponentially tilted empirical likelihood based on 
  moment-condition models

| Script | Description |
|---|---|
| `DBETEL_PoissonRegression.R` | D-BETEL-based robust Poisson regression |
| `MCM_PoissonRegression.R` | Moment-condition-based Bayesian empirical likelihood |

These scripts reproduce the numerical experiments presented in 
Section 3.2 of the article.

## Algorithmic Fairness

The `Demographic parity/` directory demonstrates the application 
of D-BETEL to statistical learning under demographic parity constraints.

| Script | Description |
|---|---|
| `DBETEL_DP_COMPAS.R` | Fair statistical learning using the COMPAS dataset |
| `DBETEL_DP_DAIC.R` | Fair statistical learning using the Distress Analysis Interview Corpus |

These scripts reproduce the real data analyses presented in 
Section 4 of the article.

## Data Availability

- **COMPAS:** Criminal history and recidivism risk assessment data 
  from Broward County, Florida, publicly available through 
  [ProPublica](https://www.propublica.org/datastore/dataset/compas-recidivism-risk-score-data-and-analysis).

- **DAIC:** A multimodal corpus of semi-structured clinical interviews 
  for mental health assessment, available upon request through the 
  [USC Institute for Creative Technologies](https://dcapswoz.ict.usc.edu/).

## Citation

If you use D-BETEL in your research, please cite:

Chakraborty, A., Bhattacharya, A., and Pati, D. (2026).
Robust Probabilistic Inference via a Constrained Transport 
Metric (with Discussion). *Bayesian Analysis*, 21(2), 937–1028.

[Read the article](https://doi.org/10.1214/25-BA1535)

## Authors

- Abhisek Chakraborty
- Anirban Bhattacharya
- Debdeep Pati

For questions or suggestions, please contact 
[Abhisek Chakraborty](mailto:abhisek_chakraborty@tamu.edu).
