# diseasefree-hazardratio

QUICK START
1. Extract this ZIP into a folder of your choice.
2. Open Reproduce_Gains_Figures_and_Text.R in RStudio and click Source.
   Alternatively, in a terminal run:
       Rscript Reproduce_Gains_Figures_and_Text.R
3. Open gains_outputs/ next to the script to see the results.

An optional output directory can be supplied from a terminal:
    Rscript Reproduce_Gains_Figures_and_Text.R "path/to/output"

The R script is self-contained. It uses only packages supplied with R and
embeds the archived mortality inputs. No data download or package installation
is required. The separate CSV provides the same mortality data for inspection.
Running the script regenerates its output files. It does not edit the manuscript.

HOW THE R CODE IS ORGANIZED
1. Output location and numerical settings.
2. Embedded US 2024 mortality data and assumptions.
3. The common multiplier used in the three bounds.
4. Follow-up intervals defined by integer attained ages.
5. Exact calculation of R(tau).
6. Weibull disease models and calibration of their intercepts.
7. Numerical integration for G(theta,tau), with separate restricted means.
8. Numerical values for all three figures.
9. Drawing and saving the figures.
10. Reproduction of manuscript numbers and additional tables.
11. Internal numerical consistency checks in R.
12. Results report and R session information.

KEY MORTALITY AND MODEL ASSUMPTIONS
The data are unadjusted US male and female 2024 mx central death rates from
the Human Mortality Database files accessed April 2026. The original files'
headers and SHA256 identifiers are recorded in source_record.json.
Each mx is treated as a constant instantaneous hazard within its attained-age
year, giving exponential survival within that year. Rates update at integer
attained ages; no linear interpolation is applied. The qx annual death
probabilities are not used. The fixed 2024 period rates apply throughout
follow-up, identically in both treatment groups while disease-free. No
adjustment for the non-demented population is applied.

The Weibull model is H(t|A)=exp(b0+b1*(A-60))*t^gamma, with b1=log(1.05).
A is fixed baseline age in the disease model; attained age A+t determines
mortality. Intercepts calibrate ten-year disease risk at baseline age 70 to
70% for curves A-C and 35% for D BEFORE incorporating mortality. Full-precision
coefficients are used, rather than the rounded figure-legend coefficients.

G is calculated by adaptive integration within each mortality interval, with
absolute and relative tolerances of 1e-11. R is calculated using exact
exponential-survival interval integrals. The 0.1-year baseline-age plotting
grid is separate from the adaptive integration in follow-up time.

P(theta) in the paper denotes the actual gain as a percentage of R(tau).
Figure 1 plots its upper bound, not actual P(theta). The code preserves this
distinction: bound_multiplier() is the bound's multiplier; the additional
actual-means table reports actual_P_percent for the disease models.

WHAT THE OUTPUT FILES CONTAIN
Figure_1.pdf, Figure_2.pdf, Figure_3.pdf
    Vector versions of the regenerated figures.
Figure_1.png, Figure_2.png, Figure_3.png
    300-dpi figures when a PNG device is available in the user's R installation.
figure1_values.csv, figure2_values.csv, figure3_values.csv
    Values used to draw each figure.
manuscript_numbers.csv
    All 31 checks of numerical findings and rounded coefficients in the
    introduction, Sections 3-5, and Figure 3 legend. It shows the calculated
    value, manuscript value, stated precision, and whether they agree within
    rounding. The code checks calculated findings; references, section numbers,
    and externally reported trial findings are not recalculated.
weibull_parameters.csv
    Full-precision regression coefficients, shapes, and calibration inputs.
actual_means_and_gains.csv
    Untreated and treated means, G, R, the bound, and actual P at selected ages.
selected_age_bounds.csv
    Bounds for both sexes and all Figure 2 hazard ratios at ages 60,70,80,90,95.
age70_interval_contributions_curveA.csv
    Mortality rates and each follow-up interval's contribution to R and G.
session_info.txt
    R version, operating system and software information for that run.
mortality_inputs_used.csv
    The exact mortality inputs extracted from the embedded table for that run.
