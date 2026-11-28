# Spatiotemporal Modelling and Forecasting of Malaria Incidence in Western Kenya (2015–2025)

**An advanced epidemiological data science project using R for longitudinal analysis, statistical modelling, climate–malaria association assessment and time-series forecasting.**

<p align="center">
  <img src="https://img.shields.io/badge/Language-R-276DC3?logo=r&logoColor=white" alt="R">
  <img src="https://img.shields.io/badge/Domain-Epidemiology-0A7A65" alt="Epidemiology">
  <img src="https://img.shields.io/badge/Analysis-Spatiotemporal%20Modelling-34495E" alt="Spatiotemporal Modelling">
  <img src="https://img.shields.io/badge/Data-Synthetic-orange" alt="Synthetic Data">
  <img src="https://img.shields.io/badge/Study%20Period-2015--2025-blue" alt="Study Period">
  <img src="https://img.shields.io/badge/Status-Research%20Project-6C5CE7" alt="Research Project">
</p>

---

## 1. Project Overview

Malaria remains an important public health challenge, with its transmission dynamics influenced by climatic conditions, geographical characteristics, population vulnerability and preventive interventions.

Understanding how malaria incidence changes over time and across geographical locations is essential for epidemiological surveillance, resource allocation, intervention planning and public health decision-making.

This project applies advanced statistical and computational methods to investigate the temporal patterns, geographical heterogeneity and potential climatic and intervention-related associations of malaria incidence across six counties in Western Kenya between January 2015 and December 2025.

The analysis uses a **synthetically generated longitudinal county-month dataset** and the R statistical computing environment. It integrates descriptive epidemiology, regression modelling, generalized additive models, hierarchical modelling, distributed lag analysis and time-series forecasting.

The project demonstrates a reproducible analytical workflow for transforming structured epidemiological data into interpretable statistical findings and predictive insights.

> **Data transparency:** All observations used in this project are simulated. They are not actual malaria surveillance records and must not be interpreted as empirical estimates of malaria burden in Kenya.

## 2. Research Area

The analysis covers six counties in Western Kenya:

- Kisumu
- Siaya
- Homa Bay
- Kakamega
- Bungoma
- Busia

The study period covers 11 years, from January 2015 through December 2025.

The longitudinal structure comprises:

- 6 counties
- 132 monthly observations per county
- 792 county-month observations
- 22 variables in the principal synthetic dataset

## 3. Research Objectives

### General Objective

To investigate the spatiotemporal patterns of malaria incidence and evaluate its associations with climatic conditions and intervention coverage across selected counties in Western Kenya between 2015 and 2025, using advanced statistical modelling and forecasting techniques.

### Specific Objectives

1. Describe the temporal distribution, seasonal patterns and geographical variation of malaria incidence across the six counties.
2. Examine associations between climatic variables and malaria incidence.
3. Assess the relationship between malaria prevention and intervention coverage and malaria incidence.
4. Investigate delayed associations between rainfall and malaria incidence using distributed lag modelling.
5. Evaluate county-level heterogeneity using conventional and hierarchical regression approaches.
6. Develop and evaluate time-series forecasting models for monthly malaria cases.

## 4. Analytical Framework

The project follows a structured epidemiological data science workflow.

| Analytical component | Methods |
|---|---|
| Data management | Data cleaning, validation and transformation |
| Descriptive epidemiology | Frequency distributions, incidence rates and temporal summaries |
| Exploratory analysis | Correlation analysis and visualization |
| Initial count modelling | Poisson regression |
| Overdispersed count modelling | Negative binomial regression |
| Nonlinear relationships | Generalized Additive Models (GAMs) |
| County-level heterogeneity | Mixed-effects negative binomial regression |
| Delayed climate associations | Distributed lag negative binomial regression |
| Time-series modelling | ARIMA and seasonal ARIMA |
| Forecast evaluation | Holdout validation and forecast error metrics |
| Model diagnostics | Residual analysis, dispersion assessment and autocorrelation diagnostics |

Additional extensions may include distributed lag nonlinear models, Bayesian hierarchical modelling, spatial statistical analysis and SARIMAX forecasting.

## 5. Dataset Description

### Data Source

The dataset was generated programmatically for methodological demonstration, model development and reproducible epidemiological analysis.

It does not originate from Kenya's Ministry of Health, KEMRI, WHO or any actual malaria surveillance system.

### Dataset Characteristics

| Attribute | Description |
|---|---|
| Dataset type | Synthetic longitudinal ecological data |
| Geographical coverage | Six counties in Western Kenya |
| Study period | January 2015 – December 2025 |
| Temporal resolution | Monthly |
| Observational unit | County-month |
| Expected observations | 792 |
| Number of variables | 22 |
| Missing observations | 0 in the generated dataset |
| Data format | CSV |
| Primary outcome | Monthly malaria cases |

### Variables

The principal dataset contains the following variables:

| Variable | Description |
|---|---|
| `date` | Monthly observation date |
| `county` | County of observation |
| `year` | Calendar year |
| `month` | Numerical month |
| `month_name` | Month name |
| `season` | Simulated seasonal classification |
| `population` | County population |
| `rainfall_mm` | Monthly rainfall in millimetres |
| `rainfall_lag1` | Rainfall lagged by one month |
| `rainfall_lag2` | Rainfall lagged by two months |
| `temperature_c` | Mean temperature in degrees Celsius |
| `humidity_percent` | Relative humidity |
| `itn_coverage` | Insecticide-treated net coverage |
| `intervention_coverage` | Malaria intervention coverage |
| `malaria_tests` | Number of malaria tests |
| `malaria_cases` | Number of simulated malaria cases |
| `malaria_deaths` | Number of simulated malaria deaths |
| `test_positivity_percent` | Malaria test positivity |
| `incidence_per_1000` | Malaria incidence per 1,000 population |
| `mortality_per_100000` | Malaria mortality per 100,000 population |
| `case_fatality_percent` | Case fatality percentage |
| `data_type` | Data provenance indicator |

A supplementary county metadata file contains county-specific simulation parameters.

## 6. Statistical Modelling and Analysis

### 6.1 Descriptive Epidemiology

The descriptive analysis examines:

- Distribution of malaria cases across counties.
- Monthly and annual malaria incidence patterns.
- Temporal trends in malaria cases and incidence rates.
- Seasonal variations in malaria occurrence.
- Geographical differences in malaria burden.
- Distribution of climatic and intervention-related variables.

### 6.2 Poisson Regression

Poisson regression is initially fitted to evaluate associations between malaria case counts and selected explanatory variables.

The model includes a population offset to account for differences in population size.

Overdispersion is assessed using the Pearson dispersion statistic. The initial model indicated substantial overdispersion, motivating the use of negative binomial regression.

### 6.3 Negative Binomial Regression

Negative binomial regression is applied to account for overdispersion in malaria case counts.

The model evaluates associations involving:

- Rainfall
- Temperature
- Relative humidity
- ITN coverage
- Intervention coverage
- County
- Calendar month

Adjusted incidence rate ratios (IRRs), confidence intervals and p-values are used to summarize model estimates.

### 6.4 Generalized Additive Models

Generalized Additive Models are fitted using the `mgcv` package.

The GAM framework allows nonlinear relationships between malaria cases and selected climatic and temporal predictors to be investigated through smooth functions.

The analysis evaluates whether climatic associations depart from simple linear relationships.

### 6.5 Mixed-Effects Negative Binomial Regression

A mixed-effects negative binomial model is used to account for county-level heterogeneity through county-specific random intercepts.

This approach provides an alternative to treating county entirely as a fixed effect.

Because the analysis contains only six counties, random-effects estimates are interpreted cautiously.

### 6.6 Distributed Lag Analysis

Distributed lag negative binomial regression is used to investigate delayed associations between rainfall and malaria cases.

Rainfall measurements from one, two and three months earlier are incorporated simultaneously into the regression model.

This approach explores whether rainfall conditions in preceding months are associated with subsequent malaria case counts.

### 6.7 Time-Series Analysis and Forecasting

Monthly malaria case counts are aggregated into a time series for forecasting.

The ARIMA modelling workflow includes:

- Time-series construction and visualization.
- Training and testing data separation.
- Automatic ARIMA model selection.
- Seasonal component assessment.
- Forecast generation.
- Residual diagnostics.
- Out-of-sample forecast evaluation.

The initial forecasting design uses:

| Dataset | Period | Purpose |
|---|---|---|
| Training | January 2015 – December 2023 | Model estimation |
| Testing | January 2024 – December 2025 | Out-of-sample evaluation |

The selected initial ARIMA specification was:

**ARIMA(1,1,3)(1,0,0)[12]**

Forecast performance is evaluated using metrics such as:

- Mean Absolute Error (MAE)
- Root Mean Squared Error (RMSE)
- Mean Absolute Percentage Error (MAPE)
- Mean Error (ME)
- Mean Absolute Scaled Error (MASE)

Training performance is distinguished from holdout forecasting performance. The final forecasting model should be selected based on validation results and residual diagnostics rather than training fit alone.

## 7. Preliminary Analytical Findings

The following observations are from the current model outputs fitted to the synthetic dataset. They are methodological results, not estimates of actual malaria transmission in Western Kenya.

- The initial Poisson model showed substantial overdispersion, with a Pearson dispersion ratio of approximately 110.16.
- Negative binomial regression provided a more suitable framework for the overdispersed count outcome.
- Temperature showed a positive statistically significant association with malaria cases in the fitted negative binomial and GAM models.
- ITN coverage showed a negative statistically significant association in the fitted negative binomial models.
- The GAM identified a statistically significant nonlinear temperature smooth.
- The mixed-effects model estimated non-zero county-level random-intercept variation.
- The distributed lag model identified positive associations between rainfall at one-, two- and three-month lags and current malaria cases.
- The initial seasonal ARIMA selection identified both non-seasonal and annual seasonal dependence.

These findings are conditional on the synthetic data-generating process and the specifications of the fitted models. They do not establish real-world causal relationships.

## 8. Technology Stack

The project uses R and packages from the R statistical ecosystem.

| Technology / Package | Application |
|---|---|
| R | Statistical computing |
| RStudio | Development environment |
| `dplyr` | Data manipulation |
| `tidyr` | Data restructuring |
| `lubridate` | Date and time management |
| `ggplot2` | Data visualization |
| `MASS` | Negative binomial regression |
| `mgcv` | Generalized Additive Models |
| `glmmTMB` | Mixed-effects count regression |
| `forecast` | ARIMA modelling and forecasting |
| `tseries` | Time-series analysis |
| `lmtest` | Statistical model testing |
| `DHARMa` | Simulation-based model diagnostics |
| `broom` | Tidy model outputs |
| `broom.mixed` | Mixed-effects model summaries |
| `gtsummary` | Regression tables |
| `gt` | Publication-ready tables |
| `patchwork` | Combining visualizations |
| `knitr` | Reproducible reporting |
| `rmarkdown` | Research report generation |

## 9. Repository Structure

The repository is organized to support reproducibility, maintainability and future development.

```text
western-kenya-malaria-spatiotemporal-analysis/
│
├── data/
│   ├── raw/
│   │   ├── western_kenya_malaria_synthetic.csv
│   │   └── county_metadata.csv
│   │
│   └── processed/
│
├── scripts/
│   ├── 01_data_preparation.R
│   ├── 02_descriptive_analysis.R
│   ├── 03_exploratory_analysis.R
│   ├── 04_poisson_regression.R
│   ├── 05_negative_binomial.R
│   ├── 06_generalized_additive_models.R
│   ├── 07_mixed_effects_models.R
│   ├── 08_distributed_lag_analysis.R
│   ├── 09_arima_forecasting.R
│   └── 10_model_diagnostics.R
│
├── outputs/
│   ├── figures/
│   ├── tables/
│   └── models/
│
├── manuscript/
│   └── malaria_analysis.Rmd
│
├── README.md
├── .gitignore
└── LICENSE
```

*The structure above represents the recommended repository organization. File names can be adjusted to match the actual uploaded scripts and analysis files.*

## 10. Installation and Reproducibility

### Prerequisites

- R version 4.4 or later.
- RStudio or another R development environment.
- Git for version control.

### Step 1: Clone the repository

```bash
git clone https://github.com/Biosticianenoch/western-kenya-malaria-spatiotemporal-analysis.git
```

### Step 2: Navigate to the project directory

```bash
cd western-kenya-malaria-spatiotemporal-analysis
```

### Step 3: Install required R packages

Run the following commands in R:

```r
packages <- c(
  "ggplot2",
  "dplyr",
  "tidyr",
  "lubridate",
  "MASS",
  "forecast",
  "tseries",
  "lmtest",
  "sandwich",
  "glmmTMB",
  "DHARMa",
  "mgcv",
  "patchwork",
  "scales",
  "readr",
  "knitr",
  "rmarkdown",
  "broom",
  "broom.mixed",
  "gtsummary",
  "gt"
)

missing_packages <- packages[
  !packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    repos = "https://cloud.r-project.org"
  )
}
```

### Step 4: Load the dataset

```r
malaria <- read.csv(
  "data/raw/western_kenya_malaria_synthetic.csv",
  stringsAsFactors = FALSE
)

county_metadata <- read.csv(
  "data/raw/county_metadata.csv",
  stringsAsFactors = FALSE
)
```

### Step 5: Run the analysis

Execute the R scripts in numerical order, beginning with data preparation and proceeding through descriptive analysis, regression modelling, distributed lag analysis and forecasting.

### Step 6: Generate the research report

Open `manuscript/malaria_analysis.Rmd` in RStudio and use **Knit** to generate the research report.

Alternatively:

```r
rmarkdown::render(
  "manuscript/malaria_analysis.Rmd",
  output_format = "word_document"
)
```

Ensure that the working directory and relative file paths correspond to the repository structure.

## 11. Reproducibility and Quality Assurance

The project is designed around reproducible analytical practices:

- Structured data preparation and validation.
- Consistent variable definitions and transformations.
- Explicit population offsets in count regression models.
- Documented model specifications.
- Model diagnostics and goodness-of-fit assessment.
- Separation of training and testing observations for forecasting.
- Reproducible tables and visualizations.
- Export of analytical outputs for reporting.

For further reproducibility, future versions should include a package lockfile, a documented random seed and a complete synthetic data-generation script.

## 12. Limitations

Several limitations should be considered when interpreting the analysis.

1. **Synthetic data:** The dataset is simulated and does not represent actual malaria surveillance observations.
2. **Ecological design:** County-level observations cannot establish individual-level relationships.
3. **Causal inference:** Regression associations should not be interpreted as causal effects.
4. **Geographical coverage:** The analysis is restricted to six selected counties and cannot automatically be generalized to all Kenyan counties.
5. **Limited geographical units:** Only six counties are available for estimating county-level random effects, potentially limiting the stability of hierarchical estimates.
6. **Temporal dependence:** Monthly observations may exhibit serial autocorrelation that requires explicit assessment.
7. **Climate lag structure:** The selected rainfall lag period is limited to three months and may not capture all relevant delayed associations.
8. **Forecast uncertainty:** Forecast accuracy depends on model assumptions, the simulated data-generating process and the availability of future predictors.

Actual spatial mapping and spatial dependence modelling also require validated geographical boundary data. County-level comparisons alone should not be presented as a completed spatial autocorrelation analysis.

## 13. Ethical Considerations and Data Transparency

This project uses synthetic data created for research training, methodological demonstration and portfolio development.

No real patient records, personally identifiable information or confidential health surveillance records are included.

The results must not be used to make actual public health resource allocation decisions, estimate the true malaria burden or evaluate the real-world effectiveness of malaria interventions.

Any future application using actual surveillance data must follow applicable data protection requirements, research ethics procedures and institutional approvals.

## 14. Future Development

Potential extensions of this research include:

- Distributed Lag Nonlinear Models (DLNMs).
- Bayesian hierarchical negative binomial regression.
- County-specific temporal trend modelling.
- SARIMAX models incorporating climatic predictors.
- Exponential smoothing (ETS) and seasonal naïve benchmark models.
- Spatial autocorrelation analysis using validated county boundaries.
- Forecast uncertainty assessment and rolling-origin validation.
- Interactive malaria surveillance dashboards using R Shiny.
- Integration of validated epidemiological and environmental datasets.

## 15. Author

**Enock Bereka**

Data Scientist | Epidemiologist | Biostatistician

Founder – DataQuest Solutions

Specializing in:

- Health Data Science
- Epidemiological and Biostatistical Modelling
- Statistical Computing with R and Python
- Machine Learning and Predictive Analytics
- Time-Series and Spatiotemporal Analysis
- Public Health Research and Data Visualization

**Professional tagline:** I Teach. I Analyze. I Empower Decisions.

### Connect

- **GitHub:** [Biosticianenoch](https://github.com/Biosticianenoch)
- **LinkedIn:** [Enock Bereka](https://www.linkedin.com/in/enock-bereka/)
- **Website:** [DataQuest Solutions](https://dataquestsolutions.co.ke/)
- **YouTube:** [Enock DataQuest](https://www.youtube.com/@EnockDataQuest)

## 16. License

This project is intended for educational, research and portfolio demonstration purposes.

A license should be selected and included in the repository before redistributing the source code or dataset. The licensing of the code and synthetic data should be considered separately where appropriate.

---

<p align="center">
  <strong>DataQuest Solutions</strong><br>
  Empowering Smarter Decisions Through Data, Statistics and Technology.
</p>
