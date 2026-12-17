# ============================================================================
# GAINS MANUSCRIPT: FIGURES 1, 2 AND 3 AND NUMBERS REPORTED IN THE TEXT
# ============================================================================
# Run this entire file in RStudio with Source, or run:
#   Rscript Reproduce_Gains_Figures_and_Text.R
# Optional output directory:
#   Rscript Reproduce_Gains_Figures_and_Text.R "path/to/output"
#
# Uses only the R distribution: base, stats, graphics, grDevices, utils.
# No contributed packages, internet connection, or separate data file is needed.
# The archived April-2026-vintage mortality rates are embedded below.
# All generated files go into gains_outputs/ next to this script by default.
# The script does NOT edit the manuscript or the source figures.
#
# Manuscript checked: Manuscript_References_Only_Updated.docx, Dec 14, 2026.
# Figure 1: Equation 3, bound on P(theta), in percent.
# Figure 2: Equation 1, ten-year bounds, males solid / females dotted.
# Figure 3: four actual Weibull gains and Equation 1 bound, males, theta=0.5.
#
# IMPORTANT NOTATION
#   h(t)    = untreated disease hazard, with no subscript 0.
#   H(t)    = its cumulative hazard.
#   m(t)    = mortality hazard at attained age A+t.
#   M(t)    = its cumulative hazard.
#   R(tau)  = integral_0^tau exp(-M(t)) dt.
#   G(theta,tau) = integral_0^tau exp(-M(t)) *
#                         [exp(-theta*H(t)) - exp(-H(t))] dt.
#   P(theta) in the paper is the ACTUAL percentage 100*G/R, not the bound.
# The function bound_multiplier() below computes the bound's multiplier only.
# ============================================================================

# 1. OUTPUT LOCATION AND NUMERICAL SETTINGS ------------------------------------
source_path <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (is.null(source_path) && length(file_arg)) {
  source_path <- sub("^--file=", "", file_arg[1])
}
script_dir <- if (is.null(source_path)) getwd() else
  dirname(normalizePath(source_path, mustWork = TRUE))
run_args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(run_args)) run_args[1] else file.path(script_dir, "gains_outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)
options(digits = 16)

TAU <- 10
THETA_FIG3 <- 0.50
AGE_HR <- 1.05
B1 <- log(AGE_HR)
AGE_GRID <- seq(60, 95, by = 0.1)  # plotting grid; NOT an integration grid
ABS_TOL <- 1e-11
REL_TOL <- 1e-11

# 2. ARCHIVED MORTALITY INPUTS -------------------------------------------------
# Source: Human Mortality Database, unadjusted US 2024 male and female period
# life tables, files accessed April 2026. Third column, mx, in deaths/person-year.
# Rates are provided for ages 25-105; plots require ages 60-104 for tau=10.
# These numbers match the original figure calculations. No download takes place.
# A separate identical CSV is included in the ZIP for inspection.
mortality <- read.csv(text = "age,male_mx,female_mx
25,0.00133,0.00053
26,0.00147,0.00055
27,0.00150,0.00055
28,0.00155,0.00062
29,0.00164,0.00070
30,0.00177,0.00075
31,0.00184,0.00085
32,0.00192,0.00088
33,0.00208,0.00094
34,0.00218,0.00107
35,0.00230,0.00110
36,0.00236,0.00118
37,0.00248,0.00126
38,0.00255,0.00129
39,0.00265,0.00141
40,0.00285,0.00153
41,0.00300,0.00153
42,0.00311,0.00172
43,0.00331,0.00185
44,0.00348,0.00198
45,0.00360,0.00211
46,0.00383,0.00227
47,0.00391,0.00235
48,0.00413,0.00248
49,0.00448,0.00259
50,0.00486,0.00292
51,0.00528,0.00318
52,0.00577,0.00339
53,0.00616,0.00364
54,0.00647,0.00392
55,0.00704,0.00424
56,0.00758,0.00475
57,0.00822,0.00509
58,0.00914,0.00562
59,0.01002,0.00613
60,0.01089,0.00673
61,0.01173,0.00732
62,0.01274,0.00793
63,0.01392,0.00859
64,0.01496,0.00947
65,0.01582,0.01009
66,0.01688,0.01085
67,0.01826,0.01172
68,0.01952,0.01248
69,0.02083,0.01343
70,0.02262,0.01464
71,0.02423,0.01579
72,0.02618,0.01735
73,0.02787,0.01872
74,0.03019,0.02086
75,0.03331,0.02328
76,0.03614,0.02616
77,0.03918,0.02844
78,0.04390,0.03246
79,0.04927,0.03586
80,0.05568,0.04100
81,0.06156,0.04635
82,0.06836,0.05143
83,0.07424,0.05696
84,0.08450,0.06399
85,0.09397,0.07269
86,0.10579,0.08147
87,0.11671,0.09214
88,0.13116,0.10530
89,0.13849,0.11498
90,0.14796,0.12796
91,0.16865,0.14415
92,0.19030,0.16252
93,0.21216,0.18372
94,0.23575,0.20492
95,0.25380,0.22576
96,0.27690,0.24936
97,0.30125,0.27455
98,0.32677,0.30126
99,0.35336,0.32939
100,0.38090,0.35879
101,0.40922,0.38930
102,0.43815,0.42070
103,0.46751,0.45276
104,0.49710,0.48521
105,0.52671,0.51779", check.names = FALSE)
stopifnot(!anyDuplicated(mortality$age), all(mortality$male_mx >= 0),
          all(mortality$female_mx >= 0))
write.csv(mortality, file.path(out_dir, "mortality_inputs_used.csv"), row.names = FALSE)

# MORTALITY ASSUMPTIONS:
# * mx is treated as an instantaneous constant hazard within each attained-age
#   year, giving conditional survival exp(-mx*s) for s years in that interval.
# * mx is NOT an annual death probability. qx is not used or transformed.
# * Rates change at integer attained ages; no linear interpolation is applied.
# * At baseline age 70: ages 70,...,79 apply over times 0-1,...,9-10.
#   The age-80 rate is unnecessary because the endpoint t=10 has zero area.
# * At baseline age 70.4: age 70 applies for 0.6 years, then age 71 for 1 year.
# * 2024 period rates are held fixed; no future calendar-year trend is assumed.
# * The same rates apply to both treatment groups while disease-free.
# * No adjustment for the non-demented/cognitively unimpaired population is used.
# * R(tau) is based on these specified mortality rates alone; no disease-dependent
#   change in mortality after onset is modeled in R(tau).

# 3. COMMON BOUND MULTIPLIER: EQUATIONS 1-3 ------------------------------------
# max_{x>=0} [exp(-theta*x)-exp(-x)] = (1-theta)*theta^(theta/(1-theta)).
# Equation 1: upper bound on G = R(tau) * bound_multiplier(theta).
# Equation 2: upper bound on G = tau * bound_multiplier(theta).
# Equation 3: upper bound on P = 100 * bound_multiplier(theta).
# Values at 0 and 1 are the continuous limiting values, used to draw Figure 1.
bound_multiplier <- function(theta) {
  if (any(!is.finite(theta) | theta < 0 | theta > 1))
    stop("theta must be between 0 and 1.")
  ans <- numeric(length(theta))
  ans[theta == 0] <- 1
  inside <- theta > 0 & theta < 1
  ans[inside] <- (1-theta[inside]) *
    exp(theta[inside]*log(theta[inside])/(1-theta[inside]))
  ans
}

# 4. SPLIT FOLLOW-UP AT INTEGER ATTAINED AGES ----------------------------------
# M_left is the accumulated mortality hazard before the interval starts.
# Within an interval, M(t) = M_left + mu*(t-left).
mortality_intervals <- function(A, sex = "male", tau = TAU) {
  stopifnot(length(A) == 1L, is.finite(A), length(tau) == 1L,
            is.finite(tau), tau > 0, sex %in% c("male", "female"))
  boundaries <- seq(floor(A)+1, ceiling(A+tau), by = 1)-A
  cuts <- sort(unique(c(0, boundaries[boundaries > 0 & boundaries < tau], tau)))
  left <- head(cuts, -1)
  right <- tail(cuts, -1)
  attained <- floor(A+(left+right)/2)
  index <- match(attained, mortality$age)
  if (anyNA(index)) stop("Mortality rates do not cover requested attained ages.")
  mu <- mortality[[paste0(sex, "_mx")]][index]
  duration <- right-left
  M_left <- c(0, head(cumsum(mu*duration), -1))
  data.frame(left, right, attained_age = attained, mu, duration, M_left)
}

# 5. R(tau): EXACT INTERVAL INTEGRALS ------------------------------------------
# Each interval contributes exp(-M_left) * [1-exp(-mu*duration)]/mu.
# expm1(z) computes exp(z)-1 accurately for small z.
# When mu=0 the limiting contribution is exp(-M_left)*duration.
R_interval_contributions <- function(seg) {
  answer <- exp(-seg$M_left)*seg$duration
  nz <- seg$mu > 0
  answer[nz] <- exp(-seg$M_left[nz]) *
    (-expm1(-seg$mu[nz]*seg$duration[nz]))/seg$mu[nz]
  answer
}
R_tau <- function(A, sex = "male", tau = TAU) {
  sum(R_interval_contributions(mortality_intervals(A, sex, tau)))
}
upper_bound <- function(A, theta, sex = "male", tau = TAU) {
  R_tau(A, sex, tau)*bound_multiplier(theta)
}

# 6. WEIBULL MODELS FOR FIGURE 3 ----------------------------------------------
# Preferred parameterization:
#   H(t|A) = exp(b0+b1*(A-60))*t^gamma,
#   S_disease(t|A) = exp(-H(t|A)), before incorporating mortality.
#   h(t|A) = gamma*t^(gamma-1)*exp(b0+b1*(A-60)).
# Age is fixed BASELINE age in H(t), but attained age A+t determines mortality.
# Treatment multiplies h(t) and H(t) by theta, with no mortality effect.
# Calibrate b0 so that 1-exp(-H(10|A=70)) equals the target disease risk,
# WITHOUT competing mortality. All calculations use full-precision b0 and b1.
calibrate_b0 <- function(gamma, target_risk, age = 70, horizon = 10) {
  log(-log1p(-target_risk))-gamma*log(horizon)-B1*(age-60)
}
models <- data.frame(curve = c("A", "B", "C", "D"),
                     gamma = c(2, 1, 0.5, 2),
                     target_risk_age70 = c(0.70, 0.70, 0.70, 0.35))
models$b0 <- mapply(calibrate_b0, models$gamma, models$target_risk_age70)
models$b1 <- B1
models$age_hazard_ratio <- AGE_HR
models$calibration_age <- 70
models$calibration_horizon <- 10
write.csv(models, file.path(out_dir, "weibull_parameters.csv"), row.names = FALSE)

# 7. G(theta,tau): ADAPTIVE NUMERICAL INTEGRATION ------------------------------
# integrate() uses QUADPACK adaptive Gauss-Kronrod quadrature/extrapolation.
# Split at every mortality-rate change, integrate continuously within intervals,
# and sum. Both requested tolerances are 1e-11 PER interval. The subdivision
# limit is 1000; it does not impose a fixed grid. H(t) varies continuously.
# Numerical integration accuracy is distinct from model/data uncertainty.
quad_interval <- function(f, left, right) {
  stats::integrate(f, lower = left, upper = right,
                  abs.tol = ABS_TOL, rel.tol = REL_TOL,
                  subdivisions = 1000L, stop.on.error = TRUE)
}
G_details <- function(A, gamma, b0, theta = THETA_FIG3,
                      sex = "male", tau = TAU) {
  stopifnot(theta >= 0, theta <= 1, gamma > 0)
  seg <- mortality_intervals(A, sex, tau)
  k <- exp(b0+B1*(A-60))
  values <- errors <- numeric(nrow(seg))
  for (j in seq_len(nrow(seg))) {
    left <- seg$left[j]
    M_left <- seg$M_left[j]
    mu <- seg$mu[j]
    integrand <- function(t) {
      H <- k*t^gamma
      # Stable form of exp(-M(t))*[exp(-theta*H)-exp(-H)].
      exp(-M_left-mu*(t-left)-theta*H) * (-expm1(-(1-theta)*H))
    }
    result <- quad_interval(integrand, left, seg$right[j])
    values[j] <- result$value
    errors[j] <- result$abs.error
  }
  seg$R_contribution <- R_interval_contributions(seg)
  seg$G_contribution <- values
  seg$G_error_estimate <- errors
  seg
}
G_tau <- function(A, gamma, b0, theta = THETA_FIG3,
                  sex = "male", tau = TAU) {
  sum(G_details(A, gamma, b0, theta, sex, tau)$G_contribution)
}
# For gamma=0.5, h(t) diverges as t decreases to 0. H(t) and the gain integrand
# are nevertheless finite and approach 0. The code evaluates H, not h(0).

# Separate treated/untreated restricted means, used as an independent check.
disease_free_mean <- function(A, gamma, b0, multiplier = 1,
                              sex = "male", tau = TAU) {
  seg <- mortality_intervals(A, sex, tau)
  k <- exp(b0+B1*(A-60))*multiplier
  values <- numeric(nrow(seg))
  for (j in seq_len(nrow(seg))) {
    left <- seg$left[j]; M_left <- seg$M_left[j]; mu <- seg$mu[j]
    f <- function(t) exp(-M_left-mu*(t-left)-k*t^gamma)
    values[j] <- quad_interval(f, left, seg$right[j])$value
  }
  sum(values)
}

# 8. EVALUATE THE THREE FIGURES AND EXPORT THEIR NUMERICAL VALUES --------------
message("Calculating Figures 1, 2 and 3 ...")
figure1 <- data.frame(theta = seq(0, 1, length.out = 1001))
figure1$upper_bound_percent <- 100*bound_multiplier(figure1$theta)
R_grid <- data.frame(baseline_age = rep(AGE_GRID, 2),
                     sex = rep(c("male", "female"), each = length(AGE_GRID)))
R_grid$R_10 <- mapply(R_tau, R_grid$baseline_age, R_grid$sex)
figure2 <- do.call(rbind, lapply(c(0.75, 0.50, 0.25, 0.10), function(th) {
  data.frame(R_grid, theta = th,
             upper_bound_years = R_grid$R_10*bound_multiplier(th))
}))
rownames(figure2) <- NULL
figure3 <- data.frame(baseline_age = AGE_GRID)
for (i in seq_len(nrow(models))) {
  figure3[[paste0("gain_", models$curve[i])]] <- vapply(AGE_GRID,
    function(a) G_tau(a, models$gamma[i], models$b0[i]), numeric(1))
}
figure3$R_10 <- R_grid$R_10[R_grid$sex == "male"]
figure3$upper_bound_years <- figure3$R_10*bound_multiplier(THETA_FIG3)
write.csv(figure1, file.path(out_dir, "figure1_values.csv"), row.names = FALSE)
write.csv(figure2, file.path(out_dir, "figure2_values.csv"), row.names = FALSE)
write.csv(figure3, file.path(out_dir, "figure3_values.csv"), row.names = FALSE)

# 9. DRAW AND SAVE THE FIGURES -------------------------------------------------
# Base R plots reproduce the numerical curves, axes, colors, and line types.
# The vertical axes in Figures 2 and 3 intentionally span 0-10 years.
# No grids or point markers. Figure 1 has no title and no HR annotations.
COL <- c(blue = "#0072B2", orange = "#D55E00", green = "#009E73",
         pink = "#CC79A7", darkgray = "#333333")
setup_plot <- function(mar, oma = c(0, 0, 1.7, 0)) {
  par(mar = mar, oma = oma, mgp = c(2.8, 0.7, 0), tcl = -0.3,
      las = 1, bty = "l", family = "sans", xaxs = "i", yaxs = "i")
}
draw_figure1 <- function() {
  setup_plot(c(4.8, 5.6, 1.2, 1.3))
  plot(figure1$theta, figure1$upper_bound_percent, type = "l", lwd = 2.8,
       col = COL["blue"], xlim = c(0, 1), ylim = c(0, 100), axes = FALSE,
       xlab = expression(paste("Treatment hazard ratio (", theta, ")")), ylab = "")
  axis(1, at = seq(0, 1, 0.1), labels = sprintf("%.1f", seq(0, 1, 0.1)))
  axis(2, at = seq(0, 100, 10), labels = paste0(seq(0, 100, 10), "%"))
  box(bty = "l")
  mtext(expression(paste("Upper bound on proportionate gain ", P(theta))),
        side = 2, line = 3.7, las = 0)
  mtext("Figure 1", side = 3, outer = TRUE, adj = 0, line = 0.3, cex = 1.1)
}
draw_figure2 <- function() {
  setup_plot(c(4.8, 5.8, 1.0, 6.0))
  plot(NA, xlim = c(60, 95), ylim = c(0, 10), axes = FALSE,
       xlab = "Baseline age (years)", ylab = "")
  axis(1, at = seq(60, 95, 5)); axis(2, at = 0:10); box(bty = "l")
  mtext(expression(paste("Upper bound on gain ", G(theta,10))),
        side = 2, line = 4.1, las = 0)
  mtext("in years alive and disease-free", side = 2, line = 2.9, las = 0)
  theta_values <- c(0.75, 0.50, 0.25, 0.10)
  colors <- COL[c("blue", "orange", "green", "pink")]
  for (i in seq_along(theta_values)) {
    th <- theta_values[i]; cl <- colors[i]
    males <- subset(figure2, sex == "male" & theta == th)
    females <- subset(figure2, sex == "female" & theta == th)
    lines(males$baseline_age, males$upper_bound_years, col = cl, lwd = 2.6)
    lines(females$baseline_age, females$upper_bound_years,
          col = cl, lwd = 2.6, lty = "13", lend = "round")
    y <- mean(c(tail(males$upper_bound_years, 1), tail(females$upper_bound_years, 1)))
    lab <- bquote(theta == .(formatC(th, digits = 2, format = "f")))
    text(95.7, y, labels = lab, adj = c(0, 0.5), col = cl, xpd = NA)
  }
  legend("topright", legend = c("Males", "Females"), col = "#444444",
         lty = c("solid", "13"), lwd = 2.6, bty = "n")
  mtext("Figure 2", side = 3, outer = TRUE, adj = 0, line = 0.3, cex = 1.1)
}
draw_figure3 <- function() {
  setup_plot(c(4.8, 5.8, 0.9, 1.0), oma = c(0, 0, 0.5, 0))
  plot(NA, xlim = c(60, 95), ylim = c(0, 10), axes = FALSE,
       xlab = "Baseline age (years)", ylab = "")
  axis(1, at = seq(60, 95, 5)); axis(2, at = 0:10); box(bty = "l")
  mtext(expression(paste("Expected gain ", G(0.5,10))), side = 2, line = 4.1, las = 0)
  mtext("in years alive and disease-free", side = 2, line = 2.9, las = 0)
  colors <- COL[c("blue", "green", "pink", "darkgray")]
  for (i in 1:4) lines(figure3$baseline_age, figure3[[paste0("gain_", LETTERS[i])]],
                      col = colors[i], lwd = 2.6)
  lines(figure3$baseline_age, figure3$upper_bound_years,
        col = COL["orange"], lwd = 2.6, lty = "dashed")
  legend("topleft", legend = expression(A:~gamma==2, B:~gamma==1,
           C:~gamma==0.5, D:~gamma==2*", low risk", "Upper bound"),
         col = c(colors, COL["orange"]), lty = c(1, 1, 1, 1, 2),
         lwd = 2.6, bty = "n", ncol = 1)
}
# PDF is always produced, with editable vector graphics. PNG uses a headless
# Cairo device where available. Failure to make a PNG does not remove the PDF.
save_figure <- function(number, draw, width, height) {
  stem <- file.path(out_dir, paste0("Figure_", number))
  pdf(paste0(stem, ".pdf"), width = width, height = height,
      pointsize = 12, family = "Helvetica", useDingbats = FALSE)
  tryCatch(draw(), finally = dev.off())
  if (capabilities("png")) {
    tryCatch({
      if (capabilities("cairo")) {
        png(paste0(stem, ".png"), width = width, height = height,
            units = "in", res = 300, pointsize = 12, type = "cairo")
      } else {
        png(paste0(stem, ".png"), width = width, height = height,
            units = "in", res = 300, pointsize = 12)
      }
      tryCatch(draw(), finally = dev.off())
    }, error = function(e) warning("PNG unavailable; PDF saved. ", conditionMessage(e)))
  }
}
save_figure(1, draw_figure1, 8.3, 6.3)
save_figure(2, draw_figure2, 8.0, 6.3)
save_figure(3, draw_figure3, 8.0, 5.8)

# 10. REPRODUCE AND CHECK THE NUMBERS REPORTED IN THE MANUSCRIPT ---------------
# Comparisons are against the displayed precision in the current draft.
# This section checks computed findings, not bibliographic dates, section
# numbers, or externally sourced statements about trials.
reported <- list()
add_report <- function(section, description, calculated, stated, decimals,
                       units = "years", A = NA_real_, theta = NA_real_, tau = TAU) {
  delta <- abs(calculated-stated)
  # Half a final displayed unit is the rounding tolerance.
  matches <- delta <= 0.5*10^(-decimals)+1e-12
  reported[[length(reported)+1L]] <<- data.frame(
    section, description, baseline_age = A, theta, tau, units,
    calculated_value = calculated, manuscript_value = stated, displayed_decimals = decimals,
    within_rounding_tolerance = matches,
    rounded_calculated = formatC(calculated, format = "f", digits = decimals))
}
add_report("Section 1", "Hazard reduction implied by theta=0.70", 100*(1-.70),30,0,units="percent",theta=.70)
add_report("Section 3", "Equation 2: theta=0.50, tau=10", 10*bound_multiplier(.5), 2.5, 1, theta=.5)
add_report("Section 3", "Equation 2: theta=0.50, tau=8", 8*bound_multiplier(.5), 2.0, 1, theta=.5, tau=8)
for (i in seq_along(c(.75, .50, .25))) {
  th <- c(.75, .50, .25)[i]
  add_report("Section 3 / Figure 1", paste("Upper bound on P for theta", th),
             100*bound_multiplier(th), c(10.5,25.0,47.2)[i], 1,
             units="percent", theta=th)
}
for (i in seq_along(c(60,70,80,95))) {
  a <- c(60,70,80,95)[i]
  add_report("Section 4 / Figure 2", "Male upper bound, theta=0.50",
             upper_bound(a,.5), c(2.34,2.18,1.76,.79)[i], 2, A=a,theta=.5)
  add_report("Section 4 / Figure 2", "Male upper bound, theta=0.10",
             upper_bound(a,.1), c(6.51,6.07,4.90,2.21)[i], 2, A=a,theta=.1)
}
add_report("Section 4", "No-mortality upper bound", 10*bound_multiplier(.5),2.50,2,theta=.5)
for (i in 1:4) {
  add_report("Section 4 / Figure 3", paste("Actual gain at age 70, curve",models$curve[i]),
             G_tau(70,models$gamma[i],models$b0[i]), c(.98,1.43,1.79,.48)[i],2,A=70,theta=.5)
  risk <- 1-exp(-exp(models$b0[i]+B1*10)*10^models$gamma[i])
  add_report("Section 4 / Figure 3 legend", paste("Risk without mortality, curve",models$curve[i]),
             100*risk,100*models$target_risk_age70[i],0,units="percent",A=70,theta=1)
  add_report("Figure 3 legend", paste("Rounded intercept, curve",models$curve[i]),
             models$b0[i],c(-4.907,-2.605,-1.454,-5.935)[i],3,units="log-hazard coefficient")
}
add_report("Section 4 / Figure 3", "Upper bound at age 70, theta=0.50",
           upper_bound(70,.5),2.18,2,A=70,theta=.5)
add_report("Section 5", "Upper bound at age 70, theta=0.70",
           upper_bound(70,.7),1.14,2,A=70,theta=.7)
add_report("Section 5", "Upper bound on P, theta=0.50",
           100*bound_multiplier(.5),25,0,units="percent",theta=.5)
add_report("Figure 3 legend", "Rounded age coefficient", B1,.048790,6,units="log-hazard coefficient")
text_numbers <- do.call(rbind, reported)
write.csv(text_numbers, file.path(out_dir, "manuscript_numbers.csv"), row.names = FALSE)

# Additional tables: both sexes, all Figure 2 theta values, and all Figure 3
# means/gains at the selected ages. These also make future text revisions easy.
selected_ages <- c(60,70,80,90,95)
selected_bounds <- subset(figure2, baseline_age %in% selected_ages)
write.csv(selected_bounds, file.path(out_dir, "selected_age_bounds.csv"), row.names = FALSE)
means <- do.call(rbind, lapply(selected_ages,function(a) do.call(rbind,
  lapply(seq_len(nrow(models)),function(i) {
    untreated <- disease_free_mean(a, models$gamma[i], models$b0[i], 1)
    treated <- disease_free_mean(a, models$gamma[i], models$b0[i], THETA_FIG3)
    g <- G_tau(a, models$gamma[i], models$b0[i])
    data.frame(baseline_age=a,curve=models$curve[i],gamma=models$gamma[i],
               b0=models$b0[i],untreated_mean=untreated,treated_mean=treated,
               G=g,R_10=R_tau(a),upper_bound=upper_bound(a,.5),
               actual_P_percent=100*g/R_tau(a))
  })) ))
write.csv(means, file.path(out_dir,"actual_means_and_gains.csv"), row.names=FALSE)
write.csv(G_details(70,models$gamma[1],models$b0[1]),
          file.path(out_dir,"age70_interval_contributions_curveA.csv"),row.names=FALSE)

# 11. NUMERICAL CHECKS --------------------------------------------------------
# (a) Calibration and bounds, including theta endpoint limits.
stopifnot(abs(bound_multiplier(.5)-.25) < 1e-14,
          bound_multiplier(0)==1, bound_multiplier(1)==0,
          all(diff(figure1$upper_bound_percent) <= 0),
          all(figure2$R_10 > 0 & figure2$R_10 <= TAU),
          all(text_numbers$within_rounding_tolerance))
for (i in 1:4) stopifnot(all(figure3[[paste0("gain_",LETTERS[i])]] >= 0),
    all(figure3[[paste0("gain_",LETTERS[i])]] <= figure3$upper_bound_years+1e-9))
# (b) Direct gain versus difference of independently integrated means, including
# a fractional baseline age to check partial first/last mortality intervals.
check_ages <- c(25,60,70,72.3,80,90,95)
check_rows <- list()
for (a in check_ages) {
  seg <- mortality_intervals(a)
  R_numeric <- sum(vapply(seq_len(nrow(seg)),function(j) {
    left <- seg$left[j]; mu <- seg$mu[j]; M_left <- seg$M_left[j]
    quad_interval(function(t) exp(-M_left-mu*(t-left)), left,seg$right[j])$value
  },numeric(1)))
  for (i in 1:4) {
    g <- G_tau(a,models$gamma[i],models$b0[i])
    diff_means <- disease_free_mean(a,models$gamma[i],models$b0[i],.5)-
      disease_free_mean(a,models$gamma[i],models$b0[i],1)
    check_rows[[length(check_rows)+1L]] <- data.frame(
      age=a,curve=models$curve[i],gain=g,gain_by_difference=diff_means,
      difference=abs(g-diff_means),R_exact=R_tau(a),R_numeric=R_numeric,
      R_difference=abs(R_tau(a)-R_numeric))
  }
}
checks <- do.call(rbind,check_rows)
stopifnot(max(checks$difference) < 1e-9, max(checks$R_difference) < 1e-10)
write.csv(checks,file.path(out_dir,"numerical_checks.csv"),row.names=FALSE)
# 12. SAVE A HUMAN-READABLE RESULTS REPORT AND SOFTWARE VERSIONS ---------------
report_path <- file.path(out_dir,"results_report.txt")
report <- capture.output({
  cat("GAINS MANUSCRIPT: REPRODUCED FIGURES AND TEXT NUMBERS\n\n")
  cat("Mortality: unadjusted 2024 US mx, April 2026 access vintage.\n")
  cat("Constant mortality hazard in each attained-age year; identical in both arms.\n")
  cat("R: exact interval sums. G: adaptive integration, abs/rel tolerance 1e-11.\n\n")
  cat("Full-precision model parameters:\n");print(models,row.names=FALSE)
  cat("\nNumbers in manuscript (comparison at stated rounding):\n")
  print(text_numbers,row.names=FALSE)
  cat("\nAge-70 means and gains:\n");print(subset(means,baseline_age==70),row.names=FALSE)
  cat("\nAll manuscript number checks passed: ",
      all(text_numbers$within_rounding_tolerance),"\n",sep="")
  cat("Maximum difference: direct gain versus separate means = ",
      max(checks$difference)," years\n",sep="")
  cat("Maximum difference: exact R versus quadrature = ",
      max(checks$R_difference)," years\n",sep="")
  cat("\nR session information:\n");print(sessionInfo())
})
writeLines(report,report_path)
writeLines(capture.output(sessionInfo()),file.path(out_dir,"session_info.txt"))
message("Finished. All checks passed. Output directory: ",out_dir)
message("Open results_report.txt or manuscript_numbers.csv for text results.")
