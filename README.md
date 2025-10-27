# Event-Sequence-Stratified-Lag-ESSL-
An Event-Sequence-Stratified-Lag (ESSL) Approach for Assessing the Risk of Cardio-cerebrovascular Disease Mortality Under Compound Exposures: A Case-Crossover Study of Cold Spells and PM2.5 in Fuzhou, China
Data Introduction:
date: Date in YYYY-MM-DD format (convert with as.Date())
Total: daily count of cardiovascular & cerebrovascular deaths (response)
time: numeric index or continuous time variable for long-term trend control
month: month (used to subset cold months in the example)
Pollutants & meteorology: PM2.5, PM10, SO2, O3, NO2, CO, Mean.temperature, RH

Event indicators or type variables used in the script (examples from the script):
CS_2.5_4 — binary cold‐spell indicator
CS_10_2_PM2.5_37.5_1 — joint event categorical variable (CS alone / PM2.5 alone / joint)
PM2.5_CS_2.5_4_lag49, CS_2.5_4_PM2.5_lag49 — sequence event encodings (interval strata)
Please adjust and update the script variable names according to the required variables before running.


Code Introduction:
1.#Data Preparation
Objective: Retain only cold months (January, February, March, November, and December) because the study focuses on the effects of cold spells.
Convert the date variable to Date format to facilitate subsequent time stratification.

2.#Normality Test and Time Series Plot
QQ plot test of death distribution: check whether the number of deaths follows a normal distribution.
Draw a time trend graph: the ggplot part plots the changing trends of Total deaths, temperature, and PM2.5 over time.

3.#Correlation Analysis
Objective: Examine the correlation between pollutants, temperature, and humidity;
Method: Spearman correlation;
Output: The lower triangle indicates the significance of the correlation coefficient, and the upper triangle displays the specific value.

4.#Creating a time stratification factor
Time-stratified case-crossover design: patients in the same year, month, and day of the week were included in the same stratum (to control for seasonality, long-term trends, and day-of-the-week effects).

5.#Establishing cross-basis functions (DLNM)
Exposure variable: CS_2.5_4 (cold spells event indicator variable) (adjusted based on user-defined exposure variable threshold)
Lagged period: 14 days (user-defined)
Exposure-response function: Linear
Lagged-response function: Natural spline (df=3)

6.#Fitting a case-crossover model (Poisson + gnm)
gnm implements conditional Poisson regression, equivalent to conditional logistic regression with a fixed stratum.
Control covariates: relative humidity, O3, PM2.5, SO2, and time trend.
eliminate=factor(stratum): Implements time-stratified matching.

7.#Hysteresis Effect Prediction and Plotting
Generates lagged relative risk relationships;
Plots single-day and cumulative effects;
Outputs RR, RR_low, and RR_high data and saves them to CSV.

8.#Joint events: PM2.5 + CS
Joint event variable: CS_10_2_PM2.5_37.5(input from other joint event variables in the data)
Use the same hysteresis structure for modeling;
Plot the cumulative effect and single-day effect curves separately;
Save the RR results for different types (CS alone, PM2.5 alone, and joint).

9.#Sequence analysis (PM2.5-CS, CS-PM2.5)
Each group (0-4 days, 5-9 days, 10-14 days interval);
Output the RR and cumulative RR for each interval.


ESSL (Event‑Sequence‑Stratified‑Lag) 

ESSL is the conceptual framework implemented to capture how combined hazards evolve over time and how their order and interval influence health risks. It includes three analysis types:
(1)Single-event analysis: assesses lagged effects of one hazard only (e.g., CS or PM2.5).
(2)Joint-event analysis: compares categories such as CS-only, PM-only, and CS+PM in the same model. Encode the event type as a categorical variable and plot each type.
(3)Sequence analysis: evaluates ordered pairs (A→B and B→A) and stratifies by intervals (e.g., 0-4, 5-9, 10-14 days).

Build a crossbasis for the sequence-coded variable and use crosspred to extract the lag-response curves for each interval level. Plot interval-specific cumulative RRs together for direct comparison.

Why ESSL matters:
Combined hazards may interact differently when they occur simultaneously versus sequentially.
The order and interval between events can alter the timing and magnitude of risk peaks.
ESSL helps to identify which sequences or intervals are especially hazardous for vulnerable subgroups (e.g., older adults, men).
