# UK-COVID19-Mortality-Modelling

## Project Overview

This undergraduate group project at University College London (UCL) investigates demographic, socioeconomic and geographical factors associated with COVID-19 mortality across over 5,000 UK Middle Layer Super Output Areas (MSOAs) during the first wave of the pandemic.

## Methods and Results

- Performed data preprocessing, feature engineering and exploratory data analysis in R.
- Applied Principal Component Analysis (PCA) to reduce multicollinearity and hierarchical clustering to simplify rural–urban classifications.
- Developed and compared linear regression, Poisson regression, quasi-Poisson regression and Generalized Additive Models (GAMs).
- Incorporated population offsets to account for differences in population size and investigated nonlinear relationships and interaction effects.
- The final quasi-Poisson GAM explained 29.4% of deviance.

## Repository Contents

- `covid19_mortality_analysis.R` — R code for data analysis, statistical modelling and visualization.
- `covid19_mortality_report.pdf` — Full project report, including methodology, results, figures and model diagnostics.

## Tools

R, ggplot2, mgcv

## Acknowledgements

This project was completed collaboratively as part of undergraduate statistical modelling coursework at UCL.
