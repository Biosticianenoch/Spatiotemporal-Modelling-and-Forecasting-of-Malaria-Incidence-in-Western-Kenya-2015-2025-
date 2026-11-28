## WESTERN KENYA MALARIA EPIDEMIOLOGY PROJECT
## Spatiotemporal Modelling and Forecasting of Malaria Incidence

setwd("C:/Users/ADMIN/OneDrive/Desktop/Malaria Project")

## 2. LOAD PACKAGES
library(ggplot2)
library(dplyr)
library(gt)
library(tidyr)
library(lubridate)
library(MASS)
library(broom)
library(forecast)
library(tseries)
library(gtsummary)
library(lmtest)
library(sandwich)
library(glmmTMB)
library(DHARMa)
library(splines)
library(mgcv)
library(patchwork)
library(scales)
library(readr)
library(knitr)
library(survival)
library(pROC)
library(sf)
library(spdep)

## Load the data
data_file <- "western_kenya_malaria_synthetic.csv"

malaria <- read.csv(
  data_file,
  stringsAsFactors = FALSE
)

## Structure of the data
glimpse(malaria)

## Data Preprocessing
malaria$date <- as.Date(malaria$date)

malaria$county <- factor(malaria$county)

malaria$month_name <- factor(
  malaria$month_name,
  levels = month.name
)

malaria$season <- factor(
  malaria$season,
  levels = c("Dry season", "Long rains", "Short rains")
)

malaria$month <- as.integer(malaria$month)

malaria$year <- as.integer(malaria$year)

malaria <- malaria %>%
  arrange(county, date)
glimpse(malaria)

## 5. DATA VALIDATION

stopifnot(nrow(malaria) == 792)

stopifnot(nlevels(malaria$county) == 6)

stopifnot(!anyDuplicated(malaria[c("county", "date")]))

stopifnot(!anyNA(malaria))

stopifnot(all(malaria$malaria_cases >= 0))

stopifnot(all(malaria$malaria_deaths <= malaria$malaria_cases))

stopifnot(all(malaria$malaria_tests >= malaria$malaria_cases))

stopifnot(all(malaria$itn_coverage >= 0 &
                malaria$itn_coverage <= 1))

stopifnot(all(malaria$intervention_coverage >= 0 &
                malaria$intervention_coverage <= 1))

validation_summary <- data.frame(
  Observations = nrow(malaria),
  Variables = ncol(malaria),
  Counties = nlevels(malaria$county),
  Start_date = min(malaria$date),
  End_date = max(malaria$date),
  Missing_values = sum(is.na(malaria)),
  Duplicate_records = sum(duplicated(malaria[c("county", "date")]))
)

## 6. CREATE DERIVED VARIABLES
malaria <- malaria %>%
  group_by(county) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(
    time_index = row_number(),
    rainfall_lag1_model = lag(rainfall_mm, 1),
    rainfall_lag2_model = lag(rainfall_mm, 2),
    rainfall_lag3_model = lag(rainfall_mm, 3),
    incidence_per_1000 = 1000 * malaria_cases / population,
    log_population = log(population),
    year_month = format(date, "%Y-%m")
  ) %>%
  ungroup()

## 7. DESCRIPTIVE EPIDEMIOLOGY
overall_summary <- data.frame(
  Indicator = c(
    "Total malaria cases",
    "Total malaria deaths",
    "Total malaria tests",
    "Mean monthly malaria cases",
    "Mean malaria incidence per 1,000",
    "Mean test positivity percentage",
    "Mean mortality per 100,000"
  ),
  Value = c(
    sum(malaria$malaria_cases),
    sum(malaria$malaria_deaths),
    sum(malaria$malaria_tests),
    mean(malaria$malaria_cases),
    mean(malaria$incidence_per_1000),
    mean(malaria$test_positivity_percent),
    mean(malaria$mortality_per_100000)
  )
)

county_summary <- malaria %>%
  group_by(county) %>%
  summarise(
    total_cases = sum(malaria_cases),
    total_deaths = sum(malaria_deaths),
    total_tests = sum(malaria_tests),
    mean_monthly_cases = mean(malaria_cases),
    mean_incidence = mean(incidence_per_1000),
    mean_test_positivity = mean(test_positivity_percent),
    total_population_months = sum(population),
    .groups = "drop"
  ) %>%
  mutate(
    cumulative_incidence_per_1000 =
      1000 * total_cases / total_population_months,
    case_fatality_percent =
      100 * total_deaths / total_cases
  )

## 8. ANNUAL EPIDEMIOLOGICAL TRENDS
annual_summary <- malaria %>%
  group_by(county, year) %>%
  summarise(
    malaria_cases = sum(malaria_cases),
    malaria_deaths = sum(malaria_deaths),
    population_months = sum(population),
    rainfall = mean(rainfall_mm),
    incidence_per_1000 =
      1000 * sum(malaria_cases) / sum(population),
    .groups = "drop"
  )

## 9. MONTHLY EPIDEMIOLOGICAL TRENDS
monthly_summary <- malaria %>%
  group_by(date) %>%
  summarise(
    total_cases = sum(malaria_cases),
    total_deaths = sum(malaria_deaths),
    total_population = sum(population),
    mean_rainfall = mean(rainfall_mm),
    mean_temperature = mean(temperature_c),
    mean_humidity = mean(humidity_percent),
    incidence_per_1000 =
      1000 * total_cases / total_population,
    .groups = "drop"
  )

## 10. VISUALIZATION: MONTHLY MALARIA INCIDENCE
ggplot(
  monthly_summary,
  aes(date, incidence_per_1000)
) +
  geom_line(linewidth = 0.65) +
  geom_smooth(
    method = "loess",
    se = TRUE,
    color = "red"
  ) +
  labs(
    title = "Monthly Malaria Incidence in Western Kenya",
    subtitle = "Synthetic surveillance data, 2015-2025",
    x = "Year",
    y = "Malaria cases per 1,000 population"
  ) +
  theme_minimal()

## 11. COUNTY-SPECIFIC INCIDENCE TRENDS
ggplot(
  malaria,
  aes(date, incidence_per_1000, color = county)
) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~county, scales = "free_y") +
  labs(
    title = "County-Specific Malaria Incidence Trends",
    x = "Year",
    y = "Incidence per 1,000"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

## 12. SEASONAL EPIDEMIOLOGY
seasonal_summary <- malaria %>%
  group_by(month, month_name) %>%
  summarise(
    mean_cases = mean(malaria_cases),
    mean_incidence = mean(incidence_per_1000),
    .groups = "drop"
  )

ggplot(
  seasonal_summary,
  aes(month, mean_incidence)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = 1:12,
    labels = month.abb
  ) +
  labs(
    title = "Seasonal Pattern of Malaria Incidence",
    x = "Month",
    y = "Mean incidence per 1,000"
  ) +
  theme_minimal()

## 13. COUNTY-LEVEL MALARIA BURDEN
ggplot(
  county_summary,
  aes(
    x = reorder(county, cumulative_incidence_per_1000),
    y = cumulative_incidence_per_1000
  )
) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    title = "Cumulative Malaria Incidence by County",
    x = "County",
    y = "Cases per 1,000 population"
  ) +
  theme_minimal()

## 14. ENVIRONMENTAL FACTOR ANALYSIS
environmental_summary <- malaria %>%
  summarise(
    rainfall_mean = mean(rainfall_mm),
    rainfall_sd = sd(rainfall_mm),
    temperature_mean = mean(temperature_c),
    temperature_sd = sd(temperature_c),
    humidity_mean = mean(humidity_percent),
    humidity_sd = sd(humidity_percent)
  )

correlation_data <- malaria %>%
  dplyr::select(
    incidence_per_1000,
    rainfall_mm,
    temperature_c,
    humidity_percent,
    itn_coverage,
    intervention_coverage
  )

correlation_matrix <- cor(
  correlation_data,
  method = "spearman",
  use = "complete.obs"
)

## 15. ENVIRONMENTAL SCATTERPLOTS
ggplot(
  malaria,
  aes(rainfall_mm, incidence_per_1000)
) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "loess") +
  labs(
    title = "Rainfall and Malaria Incidence",
    x = "Rainfall (mm)",
    y = "Incidence per 1,000"
  ) +
  theme_minimal()

ggplot(
  malaria,
  aes(temperature_c, incidence_per_1000)
) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "loess") +
  labs(
    title = "Temperature and Malaria Incidence",
    x = "Temperature (Celsius)",
    y = "Incidence per 1,000"
  ) +
  theme_minimal()

## 16. PREPARE REGRESSION DATA
model_data <- malaria %>%
  mutate(
    county = factor(county),
    month_factor = factor(month),
    year_factor = factor(year),
    rainfall_scaled = as.numeric(scale(rainfall_mm)),
    temperature_scaled = as.numeric(scale(temperature_c)),
    humidity_scaled = as.numeric(scale(humidity_percent))
  )

## 17. POISSON REGRESSION
poisson_model <- glm(
  malaria_cases ~
    rainfall_scaled +
    temperature_scaled +
    humidity_scaled +
    itn_coverage +
    intervention_coverage +
    county +
    month_factor +
    offset(log(population)),
  family = poisson(link = "log"),
  data = model_data
)

summary(poisson_model)

## 18. OVERDISPERSION TEST
dispersion_ratio <- sum(
  residuals(poisson_model, type = "pearson")^2
) / df.residual(poisson_model)
dispersion_ratio

## The Poisson regression analysis identified statistically significant associations between malaria cases and several climatic, demographic, seasonal, and intervention-related variables. Rainfall, temperature, humidity, ITN coverage, and intervention coverage were significantly associated with malaria case counts, while county and monthly variations demonstrated geographical and seasonal heterogeneity in malaria occurrence.
## However, the goodness-of-fit assessment revealed substantial overdispersion, with a Pearson dispersion ratio of 110.16, indicating that the variability in malaria case counts was considerably greater than assumed under the Poisson distribution. This violates a key assumption of Poisson regression and suggests that the estimated standard errors, confidence intervals, and statistical significance tests may be unreliable.
## Consequently, although the Poisson model provides an initial assessment of the relationships between malaria cases and the explanatory variables, its inferential results should not be considered definitive. A negative binomial regression model will therefore be fitted to accommodate the observed overdispersion and provide more appropriate estimates of the associations.

## 19. NEGATIVE BINOMIAL REGRESSION
## Convert month numbers into descriptive month names

model_data <- model_data %>%
  mutate(
    month_factor = factor(
      month,
      levels = 1:12,
      labels = month.name
    )
  )

## Refit negative binomial regression
negative_binomial_model <- MASS::glm.nb(
  malaria_cases ~
    rainfall_scaled +
    temperature_scaled +
    humidity_scaled +
    itn_coverage +
    intervention_coverage +
    county +
    month_factor +
    offset(log(population)),
  data = model_data,
  control = glm.control(maxit = 100)
)

summary(negative_binomial_model)

## 1. Model performance
## The negative binomial model demonstrated a substantially better fit than the Poisson model, with a lower AIC (11,949 compared to 91,319). The estimated dispersion parameter (θ = 18.629) confirmed considerable overdispersion in the malaria count data.

## 2. Climatic factors
## Temperature had a statistically significant positive association with malaria incidence (β = 0.0619, p < 0.001), suggesting that higher temperatures were associated with increased malaria cases.
## Rainfall (p = 0.719) and humidity (p = 0.771) showed no statistically significant associations with malaria incidence.

## 3. Intervention factors
## ITN coverage demonstrated a statistically significant negative association with malaria incidence (β = -0.8093, p < 0.001), suggesting that increased mosquito net coverage was associated with reduced malaria cases.
## Intervention coverage had a negative but statistically insignificant association (p = 0.104).

## 4. Geographical variation
## All five counties showed significantly higher malaria incidence relative to the reference county, Bungoma, indicating geographical heterogeneity across the study region.

## 5. Seasonal variation
## February, March, May, June, August, September and October showed significantly lower malaria incidence relative to January. This suggests variation in malaria occurrence across months.

## 6. Overall conclusion
## The negative binomial model provides a more appropriate statistical framework than Poisson regression for these overdispersed count data. Temperature and ITN coverage emerged as significant predictors, while geographical and seasonal differences highlighted the heterogeneous distribution of malaria across Western Kenya. Further diagnostic assessment is necessary to evaluate residual dispersion and temporal autocorrelation before final model selection.

## Negative binomial regression table

library(gt)

nb_coefficients <- gtsummary::tbl_regression(
  negative_binomial_model,
  exponentiate = TRUE,
  conf.level = 0.95,
  label = list(
    rainfall_scaled ~ "Rainfall",
    temperature_scaled ~ "Mean temperature",
    humidity_scaled ~ "Relative humidity",
    itn_coverage ~ "Insecticide-treated net (ITN) coverage",
    intervention_coverage ~ "Malaria intervention coverage",
    county ~ "Study county",
    month_factor ~ "Month"
  )
) %>%
  gtsummary::bold_labels() %>%
  gtsummary::bold_p(t = 0.05) %>%
  gtsummary::modify_header(
    label ~ "**Predictor**",
    estimate ~ "**IRR**",
    conf.low ~ "**95% CI**",
    p.value ~ "**P-value**"
  ) %>%
  gtsummary::modify_column_merge(
    pattern = "{conf.low}, {conf.high}",
    rows = !is.na(conf.low)
  ) %>%
  gtsummary::modify_caption(
    "**Table 1. Negative Binomial Regression Analysis of Malaria Incidence**"
  ) %>%
  as_gt() %>%
  tab_options(
    table.width = pct(90)
  )

nb_coefficients

## 1. Rainfall: Rainfall was not significantly associated with malaria incidence (IRR = 0.99, 95% CI: 0.95–1.03, p = 0.7).
## 2. Temperature: Mean temperature had a significant positive association with malaria incidence. A one-unit increase in standardized temperature was associated with a 6% increase in malaria incidence (IRR = 1.06, 95% CI: 1.03–1.10, p < 0.001).
## 3. Relative humidity: Relative humidity showed no statistically significant association with malaria incidence (IRR = 1.01, 95% CI: 0.97–1.04, p = 0.8).
## 4. Intervention coverage: ITN coverage was significantly associated with lower malaria incidence, with approximately 55% lower incidence per unit increase in coverage (IRR = 0.45, 95% CI: 0.28–0.72, p < 0.001). Other malaria intervention coverage was not statistically significant (p = 0.10).
## 5. Geographical variation: Compared with Bungoma County, malaria incidence was significantly higher in Busia (77%), Homa Bay (42%), Kakamega (10%), Kisumu (71%) and Siaya (102%), with all differences statistically significant (p < 0.05).
## 6. Early seasonal variation: February and March recorded significantly lower malaria incidence than January, with reductions of approximately 13% and 9%, respectively.
## 7. Mid-year seasonal variation: May and June recorded significantly higher malaria incidence than January, with increases of approximately 19% and 23%, respectively. April and July showed no statistically significant differences.
## 8. Late seasonal variation: August, September and October recorded significantly lower malaria incidence than January, while November and December showed no statistically significant differences.
## Overall conclusion: Temperature, ITN coverage, geographical location and seasonal patterns were important factors associated with malaria incidence in the study counties. These findings demonstrate geographical and temporal heterogeneity in malaria occurrence, although the observational synthetic-data design does not establish causal relationships.

## 21. GENERALIZED ADDITIVE MODEL
gam_model <- mgcv::gam(
  malaria_cases ~
    s(rainfall_mm, k = 5) +
    s(temperature_c, k = 5) +
    s(humidity_percent, k = 5) +
    s(time_index, k = 12) +
    county +
    offset(log(population)),
  family = nb(),
  data = model_data,
  method = "REML"
)

summary(gam_model)

## 1. Rainfall: Rainfall did not demonstrate a statistically significant association with malaria incidence (edf = 1.002, p = 0.297). This suggests insufficient evidence of a nonlinear rainfall effect in the fitted model.
## 2. Temperature: Temperature showed a statistically significant nonlinear association with malaria incidence (edf = 2.543, p = 0.003). This indicates that the relationship between temperature and malaria incidence may not follow a simple linear pattern.
## 3. Relative humidity: Humidity was not significantly associated with malaria incidence (edf = 1.002, p = 0.849), suggesting limited evidence of an independent effect after adjusting for the other variables.
## 4. Temporal trend: The smooth term for time was highly statistically significant (edf = 1.092, p < 0.001), indicating substantial temporal variation in malaria incidence across the study period.
## 5. Geographical variation: All five counties had significantly higher malaria incidence than Bungoma, the reference county. The strongest relative difference was observed in Siaya, followed by Busia, Kisumu, Homa Bay and Kakamega.
## 6. Model explanatory performance: The model explained approximately 61.8% of the deviance, indicating that the included climatic, geographical and temporal variables collectively accounted for a substantial proportion of the variation in malaria case counts.
## 7. Model fit: The adjusted R-squared was 0.184. This should be interpreted cautiously because deviance explained is generally more informative for evaluating explanatory performance in GAMs with non-Gaussian outcomes.
## 8. Overall conclusion: Temperature and temporal variation emerged as significant predictors of malaria incidence, while rainfall and humidity were not statistically significant. The findings suggest that malaria occurrence exhibits temporal and geographical heterogeneity, with potentially nonlinear temperature effects.

## 22. MIXED-EFFECTS NEGATIVE BINOMIAL MODEL
mixed_model <- glmmTMB::glmmTMB(
  malaria_cases ~
    rainfall_scaled +
    temperature_scaled +
    humidity_scaled +
    itn_coverage +
    intervention_coverage +
    month_factor +
    (1 | county) +
    offset(log(population)),
  family = nbinom2(),
  data = model_data
)

summary(mixed_model)

## 1. Model suitability
## The negative binomial model (NB2) is appropriate because the malaria case counts exhibit overdispersion. The estimated dispersion parameter is 18.5, supporting the use of a negative binomial rather than a standard Poisson model.

## 2. County-level variation
## The county random-intercept variance is 0.06424, with a standard deviation of 0.2535. This indicates some variation in baseline malaria incidence between counties after accounting for the included predictors. However, the estimate should be interpreted cautiously because the model has only six counties.

## 3. Rainfall
## Rainfall was not statistically significantly associated with malaria cases (β = -0.0074, p = 0.732). The model provides insufficient evidence of an independent rainfall association after adjusting for the other variables.

## 4. Temperature
## Temperature had a statistically significant positive association with malaria cases (β = 0.0648, p less than 0.001). A one-standard-deviation increase in temperature was associated with approximately 6.7% higher expected malaria incidence, holding other variables constant.

## 5. Humidity
## Humidity was not statistically significant (β = 0.0050, p = 0.778). There was insufficient evidence of an independent association between humidity and malaria cases.

## 6. ITN coverage
## ITN coverage had a statistically significant negative association (β = -0.8112, p less than 0.001). Higher ITN coverage was associated with lower expected malaria incidence. If coverage is measured from 0 to 1, a 10-percentage-point increase corresponds to approximately 7.8% lower expected incidence, holding other variables constant.

## 7. Intervention coverage
## Intervention coverage showed a negative association (β = -0.3431, p = 0.100), but it was not statistically significant at the 5% level. The direction is consistent with a potentially protective association, but the evidence is inconclusive.

## 8. Seasonal variation
## Using January as the reference month:
## February, March, August, September and October had significantly lower expected malaria incidence.
## May and June had significantly higher expected malaria incidence.
## April, July, November and December were not statistically significant.
## This suggests seasonal variation in malaria incidence within the simulated study data.

## 26. DISTRIBUTED LAG ANALYSIS
lag_data <- malaria %>%
  group_by(county) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(
    rainfall_lag1 = lag(rainfall_mm, 1),
    rainfall_lag2 = lag(rainfall_mm, 2),
    rainfall_lag3 = lag(rainfall_mm, 3)
  ) %>%
  ungroup() %>%
  filter(
    !is.na(rainfall_lag1),
    !is.na(rainfall_lag2),
    !is.na(rainfall_lag3)
  ) %>%
  mutate(
    rainfall_lag1_scaled = as.numeric(scale(rainfall_lag1)),
    rainfall_lag2_scaled = as.numeric(scale(rainfall_lag2)),
    rainfall_lag3_scaled = as.numeric(scale(rainfall_lag3))
  )

distributed_lag_model <- MASS::glm.nb(
  malaria_cases ~
    rainfall_lag1_scaled +
    rainfall_lag2_scaled +
    rainfall_lag3_scaled +
    temperature_c +
    humidity_percent +
    itn_coverage +
    intervention_coverage +
    county +
    factor(month) +
    offset(log(population)),
  data = lag_data
)

summary(distributed_lag_model)

## 1. Model suitability
## The negative binomial model is appropriate for the overdispersed malaria count outcome. The estimated dispersion parameter (theta = 20.64) supports accounting for extra-Poisson variation. The model has an AIC of 11,599 and residual deviance of 780.35 on 750 degrees of freedom.

## 2. Rainfall lag 1
## Rainfall from one month earlier had a positive and statistically significant association with current malaria cases (β = 0.1080, p less than 0.001). Its IRR is approximately 1.114, indicating that a one-standard-deviation increase in rainfall one month earlier was associated with 11.4% higher expected malaria incidence, adjusting for the other predictors.

## 3. Rainfall lag 2
## Rainfall from two months earlier was also positively associated with malaria cases (β = 0.0508, p less than 0.001). The IRR is approximately 1.052, suggesting 5.2% higher expected malaria incidence per one-standard-deviation increase in rainfall at this lag.

## 4. Rainfall lag 3
## Rainfall from three months earlier had a positive and statistically significant association (β = 0.0379, p = 0.0037). The IRR is approximately 1.039, corresponding to 3.9% higher expected malaria incidence per one-standard-deviation increase in rainfall at this lag.

## 5. Temperature
## Temperature was positively associated with malaria cases (β = 0.0491, p less than 0.001). Its IRR is approximately 1.050, indicating 5.0% higher expected incidence per 1°C increase, holding other variables constant.

## 6. Humidity
## Humidity was not statistically significant (β approximately 0.000013, p = 0.990). There is no evidence of an independent association in this fitted model.

## 7. Malaria prevention interventions
## ITN coverage was negatively associated with malaria cases (β = -0.7995, p less than 0.001; IRR approximately 0.450). Intervention coverage also had a negative coefficient, but its association was not statistically significant at the 5% level (p = 0.066). If ITN coverage is measured from 0 to 1, a 10-percentage-point increase corresponds to approximately 7.7% lower expected incidence.

## 8. County differences and seasonality
## Relative to Bungoma, Busia, Homa Bay, Kisumu and Siaya had significantly higher expected malaria incidence. Kakamega's difference was not statistically significant at the 5% level (p = 0.088). None of the monthly indicators differed significantly from January, suggesting that after adjustment for the included predictors, the model did not detect statistically significant monthly differences.

## 27. TIME SERIES ANALYSIS
total_cases_ts <- ts(
  monthly_summary$total_cases,
  start = c(2015, 1),
  frequency = 12
)

decomposition <- stl(
  total_cases_ts,
  s.window = "periodic",
  robust = TRUE
)

plot(decomposition)
dev.off()

## 28. STATIONARITY TEST
adf.test(
  total_cases_ts,
  alternative = "stationary"
)

## 29. AUTOCORRELATION ANALYSIS
par(mfrow = c(1, 2))
acf(total_cases_ts, main = "ACF: Malaria Cases")
pacf(total_cases_ts, main = "PACF: Malaria Cases")
dev.off()

## 30. ARIMA FORECASTING
training_ts <- window(
  total_cases_ts,
  end = c(2023, 12)
)

testing_ts <- window(
  total_cases_ts,
  start = c(2024, 1)
)

arima_model <- forecast::auto.arima(
  training_ts,
  seasonal = TRUE,
  stepwise = FALSE,
  approximation = FALSE
)

summary(arima_model)

arima_forecast <- forecast::forecast(
  arima_model,
  h = length(testing_ts),
  level = c(80, 95)
)

## 31. ARIMA MODEL EVALUATION

arima_accuracy <- forecast::accuracy(
  arima_forecast,
  testing_ts
)

## 32. ARIMA FORECAST VISUALIZATION
plot(
  arima_forecast,
  main = "Malaria Cases: ARIMA Forecast",
  xlab = "Year",
  ylab = "Monthly malaria cases"
)

lines(
  testing_ts,
  col = "red",
  lwd = 2
)

dev.off()

## 33. ARIMAX FORECASTING
xreg_data <- monthly_summary %>%
  dplyr::select(
    mean_rainfall,
    mean_temperature
  ) %>%
  as.matrix()

xreg_train <- xreg_data[1:length(training_ts), ]

xreg_test <- xreg_data[
  (length(training_ts) + 1):nrow(xreg_data),
  ,
  drop = FALSE
]

xreg_means <- colMeans(xreg_train)

xreg_sds <- apply(xreg_train, 2, sd)

xreg_train <- scale(
  xreg_train,
  center = xreg_means,
  scale = xreg_sds
)

xreg_test <- scale(
  xreg_test,
  center = xreg_means,
  scale = xreg_sds
)

arimax_model <- forecast::auto.arima(
  training_ts,
  xreg = xreg_train,
  seasonal = TRUE,
  stepwise = FALSE,
  approximation = FALSE
)

arimax_forecast <- forecast::forecast(
  arimax_model,
  xreg = xreg_test,
  h = length(testing_ts)
)

arimax_accuracy <- forecast::accuracy(
  arimax_forecast,
  testing_ts
)

## 34. COUNTY-SPECIFIC FORECASTING
county_forecasts <- list()
for (county_name in levels(malaria$county)) {
  
  county_data <- malaria %>%
    filter(county == county_name) %>%
    arrange(date)
  
  county_ts <- ts(
    county_data$malaria_cases,
    start = c(2015, 1),
    frequency = 12
  )
  
  county_train <- window(
    county_ts,
    end = c(2023, 12)
  )
  
  county_test <- window(
    county_ts,
    start = c(2024, 1)
  )
  
  county_model <- forecast::auto.arima(
    county_train,
    seasonal = TRUE
  )
  
  county_prediction <- forecast::forecast(
    county_model,
    h = length(county_test)
  )
  
  county_forecasts[[county_name]] <- data.frame(
    county = county_name,
    date = seq(
      as.Date("2024-01-01"),
      as.Date("2025-12-01"),
      by = "month"
    ),
    actual = as.numeric(county_test),
    predicted = as.numeric(county_prediction$mean),
    lower_95 = as.numeric(county_prediction$lower[, "95%"]),
    upper_95 = as.numeric(county_prediction$upper[, "95%"])
  )
}

county_forecast_data <- bind_rows(county_forecasts)

## 35. FORECAST PERFORMANCE METRICS
forecast_metrics <- function(actual, predicted) {
  
  data.frame(
    RMSE = sqrt(mean((actual - predicted)^2)),
    MAE = mean(abs(actual - predicted)),
    MAPE = mean(
      abs((actual - predicted) / pmax(actual, 1))
    ) * 100,
    Bias = mean(predicted - actual)
  )
  
}

county_performance <- county_forecast_data %>%
  group_by(county) %>%
  group_modify(~forecast_metrics(
    .x$actual,
    .x$predicted
  )) %>%
  ungroup()

## 36. FUTURE FORECAST: 2026-2027
future_forecasts <- list()
for (county_name in levels(malaria$county)) {
  
  county_data <- malaria %>%
    filter(county == county_name) %>%
    arrange(date)
  
  county_ts <- ts(
    county_data$malaria_cases,
    start = c(2015, 1),
    frequency = 12
  )
  
  model <- forecast::auto.arima(
    county_ts,
    seasonal = TRUE
  )
  
  prediction <- forecast::forecast(
    model,
    h = 24,
    level = c(80, 95)
  )
  
  future_forecasts[[county_name]] <- data.frame(
    county = county_name,
    date = seq(
      as.Date("2026-01-01"),
      as.Date("2027-12-01"),
      by = "month"
    ),
    predicted_cases = as.numeric(prediction$mean),
    lower_95 = as.numeric(prediction$lower[, "95%"]),
    upper_95 = as.numeric(prediction$upper[, "95%"])
  )
}

future_forecast_data <- bind_rows(future_forecasts)

## 37. FORECAST VISUALIZATION BY COUNTY
ggplot(
  county_forecast_data,
  aes(date)
) +
  geom_line(
    aes(y = actual, color = "Observed"),
    linewidth = 0.7
  ) +
  geom_line(
    aes(y = predicted, color = "Predicted"),
    linewidth = 0.7
  ) +
  facet_wrap(~county, scales = "free_y") +
  labs(
    title = "County-Specific Malaria Forecast Evaluation",
    x = "Date",
    y = "Malaria cases",
    color = "Series"
  ) +
  theme_minimal()

## 38. FUTURE FORECAST VISUALIZATION
ggplot(
  future_forecast_data,
  aes(date, predicted_cases)
) +
  geom_ribbon(
    aes(ymin = lower_95, ymax = upper_95),
    alpha = 0.2
  ) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~county, scales = "free_y") +
  labs(
    title = "Projected Malaria Cases Across Western Kenya",
    subtitle = "Synthetic-data-based forecasts for 2026-2027",
    x = "Date",
    y = "Predicted monthly malaria cases"
  ) +
  theme_minimal()
