# UK COVID-19 Mortality Modelling

## Project Overview

This undergraduate group project at University College London (UCL) investigates demographic, socioeconomic and geographical factors associated with COVID-19 mortality across over 5,000 UK Middle Layer Super Output Areas (MSOAs) during the first wave of the pandemic.

## Methods and Results

- Performed data preprocessing, feature engineering and exploratory data analysis in R.
- Applied Principal Component Analysis (PCA) to reduce multicollinearity and hierarchical clustering to simplify rural–urban classifications.
- Developed and compared linear regression, Poisson regression, quasi-Poisson regression and Generalized Additive Models (GAMs).
- Incorporated population offsets to account for differences in population size and investigated nonlinear relationships and interaction effects.
- The final quasi-Poisson GAM explained 29.4% of deviance.

## Repository Contents

- `Covid19_Mortality_Analysis.R` — Complete R code for data preprocessing, statistical modelling, visualization and prediction.
- `Covid19_Mortality_Report.pdf` — Full project report, including methodology, results, figures and model diagnostics.
- `UKCovidWave1.csv` — Original dataset used in the analysis.

## Reproducibility

The dataset and R script are provided to facilitate reproduction of the analysis.

1. Download or clone this repository.
2. Install the required R packages: `ggplot2` and `mgcv`.
3. Set the R working directory to the repository folder.
4. Run `Covid19_Mortality_Analysis.R` to reproduce the analysis, models, figures and predictions.

## Acknowledgements

This project was completed collaboratively as part of undergraduate statistical modelling coursework at UCL.
