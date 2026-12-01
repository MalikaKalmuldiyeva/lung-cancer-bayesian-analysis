# Group 2: Bayesian analysis of smoking history, age and subtype in NSCLC (cBioPortal, TCGA).
# One file, five parts in order. Each part is its author's code, unchanged; only the banners
# and this setup block were added.
# Usage: Rscript Group02_Analysis.R   (internet needed: Part 1 downloads the cBioPortal tables)
# Results are written to results/ next to this file.
#
#   Part 1  Malika    data loading, cleaning, EDA
#   Part 2  Miras     RQ1 smoking history and subtype
#   Part 3  Raibek    RQ2 age and subtype
#   Part 4  Zhanibek  priors and sensitivity
#   Part 5  Bereket   model checking, numbers check

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
run_results_dir <- file.path(script_dir, "results")  # not results_dir: Part 3 reuses that name
dir.create(run_results_dir, showWarnings = FALSE)
setwd(run_results_dir)

# Part 1 calls View(), which needs a graphical session.
View <- function(...) invisible(NULL)


##############################################################################
# Part 1. Data loading, cleaning and EDA
# Author: Malika
##############################################################################
message("Running Part 1 (Malika) ...")

# Part A. Data Loading & Inspection

base_url <- paste0(
  "https://media.githubusercontent.com/media/",
  "cBioPortal/datahub/master/public/",
  "nsclc_tcga_broad_2016/"
)

patients <- read.delim(
  paste0(base_url, "data_clinical_patient.txt"),
  comment.char = "#",
  na.strings = c("NA", ""),
  stringsAsFactors = FALSE
)

samples <- read.delim(
  paste0(base_url, "data_clinical_sample.txt"),
  comment.char = "#",
  na.strings = c("NA", ""),
  stringsAsFactors = FALSE
)

# Keep only variables needed for our research questions
patients <- patients[, c("PATIENT_ID", "AGE",  "SMOKING_HISTORY")]
samples <- samples[, c("PATIENT_ID", "CANCER_TYPE_DETAILED")]

# Each patient must appear once in each table
stopifnot(
  anyDuplicated(patients$PATIENT_ID) == 0,
  anyDuplicated(samples$PATIENT_ID) == 0)

# Add histological subtype to the patient table
df <- merge(patients,  samples, by = "PATIENT_ID", all.x = TRUE)

dim(df)
head(df)
str(df)
summary(df)
View(df)



# Part B. Data Quality

# Remove extra spaces in category names
df$SMOKING_HISTORY <- trimws(df$SMOKING_HISTORY)
df$CANCER_TYPE_DETAILED <- trimws(df$CANCER_TYPE_DETAILED)

# Missing values
missing_summary <- data.frame(
  Variable = names(df),
  Missing_Count = colSums(is.na(df)),
  Missing_Percentage = round(colSums(is.na(df)) / nrow(df) * 100, 2))

print(missing_summary)

# Duplicate patients
sum(duplicated(df$PATIENT_ID))

# Original categories
table(df$SMOKING_HISTORY, useNA = "ifany")
table(df$CANCER_TYPE_DETAILED, useNA = "ifany")

# Age range
range(df$AGE, na.rm = TRUE)


# Part C. Data Preparation

# Smoking history
former_categories <- c(
  "Current Reformed Smoker For < Or = 15 Years",
  "Current Reformed Smoker For > 15 Years",
  "Current Reformed Smoker, Duration Not Specified")

# Check that all observed categories are recognised
stopifnot(all(na.omit(df$SMOKING_HISTORY) %in% c(
      "Lifelong Non-Smoker",
      "Current Smoker",
      former_categories)))

df$SMOKING_GROUP <- NA_character_

df$SMOKING_GROUP[
  df$SMOKING_HISTORY %in% "Lifelong Non-Smoker"] <- "Never"

df$SMOKING_GROUP[
  df$SMOKING_HISTORY %in% former_categories] <- "Former"

df$SMOKING_GROUP[
  df$SMOKING_HISTORY %in% "Current Smoker"] <- "Current"

df$SMOKING_GROUP <- factor(
  df$SMOKING_GROUP,  levels = c("Never", "Former", "Current"))



df$SUBTYPE <- factor(
  df$CANCER_TYPE_DETAILED,
  levels = c("Lung Adenocarcinoma", "Lung Squamous Cell Carcinoma"),  
  labels = c("Adenocarcinoma", "Squamous"))

# Missing values by histological subtype
missing_by_subtype <- aggregate(
  cbind(
    Age_Missing = is.na(df$AGE),
    Smoking_Missing = is.na(df$SMOKING_GROUP)
  ),
  by = list(Subtype = df$SUBTYPE),
  FUN = mean
)

missing_by_subtype$Age_Missing <- round(
  missing_by_subtype$Age_Missing * 100, 2
)

missing_by_subtype$Smoking_Missing <- round(
  missing_by_subtype$Smoking_Missing * 100, 2
)

print(missing_by_subtype)


# Binary outcome for RQ1
df$SQUAMOUS <- as.integer(df$SUBTYPE == "Squamous")

table(df$SMOKING_GROUP, useNA = "ifany")
table(df$SUBTYPE, useNA = "ifany")


# RQ1: known smoking history and subtype
smoking_df <- df[!is.na(df$SMOKING_GROUP) & !is.na(df$SUBTYPE),]

# RQ2: known age and subtype
age_df <- df[!is.na(df$AGE) & !is.na(df$SUBTYPE),]

# Sample sizes for each research question
sample_sizes <- data.frame(
  Research_Question = c("RQ1: Smoking and subtype", "RQ2: Age and subtype"),
  Total_N = nrow(df),
  Included_N = c(nrow(smoking_df), nrow(age_df)),
  Excluded_N = c(
    nrow(df) - nrow(smoking_df),
    nrow(df) - nrow(age_df)))

print(sample_sizes)


# Part D. Descriptive Tables

# Overall subtype distribution
subtype_summary <- as.data.frame(table(df$SUBTYPE, useNA = "ifany"))

names(subtype_summary) <- c("Subtype", "Count")

subtype_summary$Percentage <- round(subtype_summary$Count / nrow(df) * 100, 2)

print(subtype_summary)

# RQ1: Subtype counts within smoking groups
smoking_counts <- table(smoking_df$SMOKING_GROUP, smoking_df$SUBTYPE)

print(smoking_counts)

# Each row sums to 100%
print(round(prop.table(smoking_counts, margin = 1) * 100, 2))

# RQ1: Summary for Beta-Binomial analysis
smoking_summary <- aggregate(SQUAMOUS ~ SMOKING_GROUP,
  data = smoking_df,
  FUN = function(x) c(
    n = length(x),
    y = sum(x),
    proportion = mean(x)))

smoking_summary <- data.frame(
  Group = smoking_summary$SMOKING_GROUP,
  smoking_summary$SQUAMOUS)

names(smoking_summary) <- c("Group", "n", "y", "proportion")

print(smoking_summary)
View(smoking_summary)


# RQ2: Age statistics by subtype
age_summary <- aggregate(
  AGE ~ SUBTYPE,
  data = age_df,
  FUN = function(x) c(
    n = length(x),
    mean = mean(x),
    median = median(x),
    sd = sd(x),
    min = min(x),
    Q1 = unname(quantile(x, 0.25)),
    Q3 = unname(quantile(x, 0.75)),
    max = max(x)))

age_summary <- data.frame(
  Subtype = age_summary$SUBTYPE,
  age_summary$AGE)

names(age_summary) <- c(
  "Subtype", "n", "mean", "median",
  "sd", "min", "Q1", "Q3", "max")

print(age_summary)
View(age_summary)

# Ages used for plots and the observed mean difference
adeno_age <- age_df$AGE[age_df$SUBTYPE == "Adenocarcinoma"]
squamous_age <- age_df$AGE[age_df$SUBTYPE == "Squamous"]

# Squamous minus Adenocarcinoma
mean_age_difference <- mean(squamous_age) - mean(adeno_age)

print(mean_age_difference)


# Part E. Visualizations

# Graph 1. Squamous proportion by smoking history
barplot(
  smoking_summary$proportion,
  names.arg = smoking_summary$Group,
  col = c("skyblue", "steelblue", "salmon"),
  ylim = c(0, 1),
  main = "Squamous Cell Carcinoma by Smoking History",
  xlab = "Smoking History",
  ylab = "Observed Proportion of Squamous Cases"
)

# Graph 2. Age histograms with fitted Normal curves

# Shared 5-year intervals for both histograms
age_breaks <- seq(
  floor(min(age_df$AGE) / 5) * 5,
  ceiling(max(age_df$AGE) / 5) * 5,
  by = 5)

old_par <- par(mfrow = c(1, 2))

# Adenocarcinoma
hist(
  adeno_age,
  breaks = age_breaks,
  probability = TRUE,
  col = "skyblue",
  border = "white",
  main = "Adenocarcinoma",
  xlab = "Age at Diagnosis",
  ylab = "Density",
  ylim = c(0, 0.06)
)

curve(
  dnorm(x, mean = mean(adeno_age), sd = sd(adeno_age)),
  add = TRUE,
  col = "red",
  lwd = 2
)

# Squamous cell carcinoma
hist(
  squamous_age,
  breaks = age_breaks,
  probability = TRUE,
  col = "salmon",
  border = "white",
  main = "Squamous Cell Carcinoma",
  xlab = "Age at Diagnosis",
  ylab = "Density",
  ylim = c(0, 0.06)
)

curve(
  dnorm(x, mean = mean(squamous_age), sd = sd(squamous_age)),
  add = TRUE,
  col = "red",
  lwd = 2
)

par(old_par)


# Graph 3. Age boxplots
boxplot(
  AGE ~ SUBTYPE,
  data = age_df,
  col = c("skyblue", "salmon"),
  main = "Age at Diagnosis by Histological Subtype",
  xlab = "Histological Subtype",
  ylab = "Age at Diagnosis"
)



# Part F. Export Results

write.csv(missing_summary, "missing_summary.csv", row.names = FALSE)
write.csv(sample_sizes, "analysis_sample_sizes.csv", row.names = FALSE)
write.csv(subtype_summary, "subtype_summary.csv", row.names = FALSE)

write.csv(smoking_summary, "smoking_summary.csv", row.names = FALSE)
write.csv(age_summary, "age_summary.csv", row.names = FALSE)
write.csv(missing_by_subtype, "missing_by_subtype.csv", row.names = FALSE
)

write.csv(smoking_df, "rq1_smoking_data.csv", row.names = FALSE)
write.csv(age_df, "rq2_age_data.csv", row.names = FALSE)


getwd()


##############################################################################
# Part 2. RQ1: smoking history and subtype (Beta-Binomial)
# Author: Miras
##############################################################################
message("Running Part 2 (Miras) ...")

args <- commandArgs(trailingOnly = TRUE)
input_path <- if (length(args) >= 1L) args[1] else "rq1_smoking_data.csv"
output_dir <- if (length(args) >= 2L) args[2] else "RQ1_results"

groups <- c("Never", "Former", "Current")
required_columns <- c("PATIENT_ID", "SMOKING_GROUP", "SQUAMOUS")
data <- read.csv(input_path, colClasses = c(PATIENT_ID = "character"))

if (!all(required_columns %in% names(data))) {
  stop("The input must contain PATIENT_ID, SMOKING_GROUP, and SQUAMOUS.")
}
if (anyNA(data[required_columns]) ||
    any(!nzchar(trimws(data$PATIENT_ID))) ||
    anyDuplicated(data$PATIENT_ID) > 0L) {
  stop("Each row must have a unique patient ID, smoking group, and outcome.")
}
if (!setequal(data$SMOKING_GROUP, groups) ||
    !all(data$SQUAMOUS %in% c(0, 1))) {
  stop("Expected all three smoking groups and outcomes coded as 0 or 1.")
}

n <- vapply(groups, function(group) sum(data$SMOKING_GROUP == group), integer(1))
y <- vapply(groups, function(group) {
  sum(data$SQUAMOUS[data$SMOKING_GROUP == group])
}, numeric(1))

# Independent Beta(1, 1) priors, with a binomial likelihood for each group.
alpha <- 1 + y
beta <- 1 + n - y
group_results <- data.frame(
  group = groups,
  patients = n,
  squamous_cases = y,
  observed_pct = 100 * y / n,
  posterior_alpha = alpha,
  posterior_beta = beta,
  posterior_mean_pct = 100 * alpha / (alpha + beta),
  posterior_median_pct = 100 * qbeta(0.5, alpha, beta),
  lower_95_pct = 100 * qbeta(0.025, alpha, beta),
  upper_95_pct = 100 * qbeta(0.975, alpha, beta)
)

set.seed(207)
draw_count <- 10000L
draws <- lapply(groups, function(group) {
  rbeta(draw_count, alpha[group], beta[group])
})
names(draws) <- groups

contrasts <- data.frame(
  first = c("Current", "Former", "Current"),
  second = c("Never", "Never", "Former"),
  role = c("Primary", "Additional", "Additional")
)
differences_pp <- Map(function(first, second) {
  100 * (draws[[first]] - draws[[second]])
}, contrasts$first, contrasts$second)

intervals <- t(vapply(differences_pp, function(delta) {
  quantile(delta, c(0.025, 0.975), names = FALSE)
}, numeric(2)))

# Integrate the probability of the opposite sign. This also resolves
# probabilities too small to observe in 10,000 Monte Carlo draws.
probability_nonpositive <- mapply(function(first, second) {
  integrate(function(p) {
    dbeta(p, alpha[first], beta[first]) *
      pbeta(p, alpha[second], beta[second], lower.tail = FALSE)
  }, lower = 0, upper = 1, rel.tol = 1e-9, abs.tol = 1e-15)$value
}, contrasts$first, contrasts$second, USE.NAMES = FALSE)

contrast_results <- data.frame(
  contrast = paste(contrasts$first, "-", contrasts$second),
  role = contrasts$role,
  posterior_mean_pp = vapply(differences_pp, mean, numeric(1)),
  posterior_median_pp = vapply(differences_pp, median, numeric(1)),
  lower_95_pp = intervals[, 1],
  upper_95_pp = intervals[, 2],
  positive_draws = vapply(differences_pp, function(delta) sum(delta > 0), integer(1)),
  total_draws = draw_count,
  probability_positive = 1 - probability_nonpositive
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(group_results, file.path(output_dir, "group_posterior.csv"), row.names = FALSE)
write.csv(contrast_results, file.path(output_dir, "posterior_contrasts.csv"), row.names = FALSE)

primary_density <- density(differences_pp[[1]])
primary_interval <- intervals[1, ]
interval_density <- primary_density$x >= primary_interval[1] &
  primary_density$x <= primary_interval[2]
shade_x <- c(primary_interval[1], primary_density$x[interval_density], primary_interval[2])
shade_y <- approx(primary_density$x, primary_density$y, xout = shade_x)$y

save_and_show_plot <- function(filepath, width, height, draw_fn) {
  png(filepath, width = width, height = height, res = 150, bg = "white")
  draw_fn()
  invisible(dev.off())
  if (interactive()) {
    draw_fn()
  }
}

draw_primary_contrast <- function() {
  par(mar = c(5.0, 4.7, 4.1, 1.5), las = 1, col.axis = "#334155")
  plot(primary_density, type = "n",
       xlim = range(-5, 5, primary_density$x),
       ylim = c(0, 1.08 * max(primary_density$y)), bty = "l",
       main = "Posterior difference: Current minus Never",
       cex.main = 1.05,
       xlab = "Current smokers minus never smokers (percentage points)",
       ylab = "Posterior density", xaxs = "i", yaxs = "i")
  polygon(c(shade_x[1], shade_x, tail(shade_x, 1)),
          c(0, shade_y, 0), col = "#CBE4EF", border = NA)
  lines(primary_density, col = "#145374", lwd = 2.5)
  abline(v = 0, col = "#596472", lty = 2, lwd = 1.5)
  mtext(sprintf("Shaded area: 95%% credible interval (%.1f to %.1f pp)",
                primary_interval[1], primary_interval[2]),
        side = 3, line = 0.35, col = "#334155", cex = 0.82)
}

draw_group_posteriors <- function() {
  x_pct <- seq(0, 65, length.out = 1000)
  densities <- lapply(seq_len(nrow(group_results)), function(i) {
    dbeta(x_pct / 100, group_results$posterior_alpha[i], group_results$posterior_beta[i]) / 100
  })
  names(densities) <- group_results$group

  cols <- c(Never = "#2E7D6B", Former = "#D97706", Current = "#145374")
  fills <- vapply(cols, function(col) adjustcolor(col, alpha.f = 0.20), character(1))
  ymax <- max(vapply(densities, max, numeric(1))) * 1.18

  par(mar = c(5.0, 4.7, 4.1, 1.5), las = 1, col.axis = "#334155")
  plot(NA, xlim = c(0, 65), ylim = c(0, ymax), bty = "l",
       main = "Squamous cell proportion by smoking group",
       cex.main = 1.05,
       xlab = "Squamous cell carcinoma proportion (%)",
       ylab = "Posterior density", xaxs = "i", yaxs = "i")
  mtext("Exact Beta posteriors with shaded 95% credible intervals",
        side = 3, line = 0.35, col = "#334155", cex = 0.82)

  for (grp in c("Former", "Current", "Never")) {
    idx <- which(group_results$group == grp)
    lo <- group_results$lower_95_pct[idx]
    hi <- group_results$upper_95_pct[idx]
    in_ci <- x_pct >= lo & x_pct <= hi
    sx <- c(lo, x_pct[in_ci], hi)
    sy <- dbeta(sx / 100, group_results$posterior_alpha[idx], group_results$posterior_beta[idx]) / 100

    polygon(c(lo, sx, hi), c(0, sy, 0), col = fills[grp], border = NA)
    lines(x_pct, densities[[grp]], col = cols[grp], lwd = 2.5)
  }

  legend_labels <- sprintf(
    "%s (n=%d): %.1f%%",
    group_results$group,
    group_results$patients,
    group_results$posterior_mean_pct
  )
  legend("topleft",
         legend = legend_labels,
         col = cols[group_results$group],
         lwd = 2.8,
         bty = "n",
         cex = 0.85,
         inset = c(0.02, 0.02),
         text.col = "#1E293B")
}

draw_posterior_contrasts <- function() {
  y_pos <- c(3, 2, 1)
  row_cols <- c("#145374", "#2B7A9B", "#64748B")
  row_labels <- c("Current - Never\n(Primary)", "Former - Never", "Current - Former")

  prob_labels <- ifelse(
    contrast_results$probability_positive > 0.9999,
    "P(>0) > 99.99%",
    sprintf("P(>0) = %.1f%%", 100 * contrast_results$probability_positive)
  )
  value_labels <- sprintf(
    "%+.1f pp [%+.1f, %+.1f] | %s",
    contrast_results$posterior_mean_pp,
    contrast_results$lower_95_pp,
    contrast_results$upper_95_pp,
    prob_labels
  )

  par(mar = c(5.0, 9.2, 4.1, 1.8), las = 1, col.axis = "#334155")
  plot(NA, xlim = c(-12, 46), ylim = c(0.45, 3.65), bty = "l", yaxt = "n",
       main = "Posterior contrasts between smoking groups",
       cex.main = 1.05,
       xlab = "Difference in proportion (percentage points)",
       ylab = "", xaxs = "i", yaxs = "i")
  mtext("Points: posterior means; bars: 95% credible intervals",
        side = 3, line = 0.35, col = "#334155", cex = 0.82)

  abline(v = 0, col = "#596472", lty = 2, lwd = 1.6)
  axis(2, at = y_pos, labels = row_labels, tick = FALSE, cex.axis = 0.88, col.axis = "#1E293B")

  segments(contrast_results$lower_95_pp, y_pos,
           contrast_results$upper_95_pp, y_pos,
           col = row_cols, lwd = 3.2)
  points(contrast_results$posterior_mean_pp, y_pos,
         pch = 19, cex = 1.5, col = row_cols)

  label_x <- contrast_results$posterior_mean_pp
  label_y <- y_pos + 0.24
  for (i in seq_along(value_labels)) {
    w <- strwidth(value_labels[i], cex = 0.78)
    h <- strheight(value_labels[i], cex = 0.78)
    rect(label_x[i] - w / 2 - 0.6, label_y[i] - h * 0.75,
         label_x[i] + w / 2 + 0.6, label_y[i] + h * 0.75,
         col = "white", border = NA)
  }
  text(label_x, label_y, labels = value_labels, col = "#1E293B", cex = 0.78)
}

save_and_show_plot(file.path(output_dir, "current_minus_never.png"), 1400, 840, draw_primary_contrast)
save_and_show_plot(file.path(output_dir, "group_posteriors.png"), 1400, 840, draw_group_posteriors)
save_and_show_plot(file.path(output_dir, "posterior_contrasts.png"), 1400, 760, draw_posterior_contrasts)

print(group_results, row.names = FALSE)
print(contrast_results, row.names = FALSE)


##############################################################################
# Part 3. RQ2: age and subtype (Normal-Normal)
# Author: Raibek
##############################################################################
message("Running Part 3 (Raibek) ...")

# RQ2: Age at diagnosis and histological subtype
# Run after Part D of SDS207_Homework1_R.R in the same R session.
# The observed age histograms and boxplots are in Homework 1, Part E, Graphs 2 and 3.
# Delta = mean(Squamous) - mean(Adenocarcinoma), in years.
# Base R only.


# A. Settings ----------------------------------------------------

# Run this block from the project folder. Keep the output path for this session.
results_dir <- file.path(getwd(), "RQ2_continuation_results")
tables_dir <- file.path(results_dir, "tables")
plots_dir <- file.path(results_dir, "plots")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

group_names <- as.character(age_summary$Subtype)
group_colors <- c("#277DA8", "#D66A36")

prior_mean <- 70
prior_sd <- 10
threshold <- 2                 # Illustrative difference in years.
z_95 <- qnorm(0.975)

n_draws <- 10000
n_batches <- 10
n_boot <- 10000


# B. Use the prepared data ----------------------------------------------------

# Homework 1 orders the groups as Adenocarcinoma, then Squamous.
n <- age_summary$n
xbar <- age_summary$mean
sample_sd <- age_summary$sd
age_variance <- sample_sd^2       # Variance of individual ages.
mean_variance <- age_variance / n # Variance of each sample mean.


# C. Missing counts and standard errors ------------------------------------

# Homework 1 gives the group totals, recorded ages and percentages missing.
age_summary_rq2 <- data.frame(
  Subtype = age_summary$Subtype,
  Missing_N = subtype_summary$Count - n,
  SE = sqrt(mean_variance)
)
print(age_summary_rq2, row.names = FALSE)
write.csv(age_summary_rq2, file.path(tables_dir, "01_age_precision.csv"), row.names = FALSE)


# E. Prior and model ----------------------------------------------------

# Independent priors: mu_g ~ Normal(70, 10^2).
# The centre uses the ACS approximate diagnosis age for lung cancer overall.
# Prior SD = 10 is our choice for uncertainty about each group mean.
# https://www.cancer.org/cancer/types/lung-cancer/about/key-statistics.html
# Equal independent priors give each direction of the difference a probability of 0.5.
# Approximate likelihood: xbar_g | mu_g ~ Normal(mu_g, s_g^2 / n_g).
# Sample age variances are held fixed: this is a plug-in approximation.


prior_summary <- data.frame(
  Parameter = c("mu_Adenocarcinoma", "mu_Squamous", "Delta_Sq_minus_Ad"),
  Mean = c(prior_mean, prior_mean, 0),
  SD = c(prior_sd, prior_sd, sqrt(2) * prior_sd)
)
prior_summary$CrI_Lower <- prior_summary$Mean - z_95 * prior_summary$SD
prior_summary$CrI_Upper <- prior_summary$Mean + z_95 * prior_summary$SD
write.csv(prior_summary, file.path(tables_dir, "02_prior.csv"), row.names = FALSE)


# F. Posterior using all recorded ages -------------------------------------

# Posterior precision = prior precision + data precision.
post_var <- 1 / (1 / prior_sd^2 + n / age_variance)
post_mean <- post_var * (prior_mean / prior_sd^2 + n * xbar / age_variance)
post_sd <- sqrt(post_var)

# Subtract the means and add the variances of independent posteriors.
delta_mean <- post_mean[2] - post_mean[1]
delta_var <- post_var[1] + post_var[2]
delta_sd <- sqrt(delta_var)
delta_ci <- delta_mean + c(-1, 1) * z_95 * delta_sd

# Analytical posterior probabilities.
p_positive <- pnorm(0, mean = delta_mean, sd = delta_sd, lower.tail = FALSE)
p_over_threshold <- pnorm(threshold, mean = delta_mean, sd = delta_sd,
                          lower.tail = FALSE)

posterior_summary <- data.frame(
  Parameter = c("mu_Adenocarcinoma", "mu_Squamous", "Delta_Sq_minus_Ad"),
  Mean = c(post_mean, delta_mean), SD = c(post_sd, delta_sd)
)
posterior_summary$CrI_Lower <- posterior_summary$Mean - z_95 * posterior_summary$SD
posterior_summary$CrI_Upper <- posterior_summary$Mean + z_95 * posterior_summary$SD

posterior_probabilities <- data.frame(
  Event = c("Delta > 0", paste("Delta >", threshold)),
  Probability = c(p_positive, p_over_threshold)
)

print(posterior_summary, row.names = FALSE)
print(posterior_probabilities, row.names = FALSE)
write.csv(posterior_summary, file.path(tables_dir, "03_posterior.csv"), row.names = FALSE)
write.csv(posterior_probabilities, file.path(tables_dir, "04_probabilities.csv"),
          row.names = FALSE)


# G. Posterior draws and plots ----------------------------------------------------

# These draws illustrate the posterior; the main results are analytical.
set.seed(2071)
posterior_draws <- data.frame(
  Draw = 1:n_draws,
  Mu_Adenocarcinoma = rnorm(n_draws, post_mean[1], post_sd[1]),
  Mu_Squamous = rnorm(n_draws, post_mean[2], post_sd[2])
)
posterior_draws$Delta <- posterior_draws$Mu_Squamous - posterior_draws$Mu_Adenocarcinoma
write.csv(posterior_draws, file.path(tables_dir, "05_posterior_draws.csv"), row.names = FALSE)

png(file.path(plots_dir, "02_prior_and_posterior.png"),
    width = 1600, height = 700, res = 150)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))

curve(dnorm(x, prior_mean, prior_sd), from = 40, to = 100, n = 1001,
      lwd = 2, col = "#777777", xlab = "Group mean age (years)", ylab = "Density",
      main = "Same prior for both group means")
abline(v = prior_mean, lty = 3, col = "#777777")

mean_grid <- seq(min(post_mean - 4 * post_sd), max(post_mean + 4 * post_sd),
                 length.out = 1000)
plot(mean_grid, dnorm(mean_grid, post_mean[1], post_sd[1]), type = "l",
     col = group_colors[1], lwd = 2, ylim = c(0, max(dnorm(0, 0, post_sd)) * 1.1),
     xlab = "Group mean age (years; zoomed in)", ylab = "Density",
     main = "Posterior after all observed ages")
lines(mean_grid, dnorm(mean_grid, post_mean[2], post_sd[2]),
      col = group_colors[2], lwd = 2)
legend("topright", legend = group_names, col = group_colors, lwd = 2, bty = "n", cex = 0.8)
dev.off()

png(file.path(plots_dir, "03_delta_posterior.png"),
    width = 1400, height = 850, res = 150)
par(mar = c(4, 4, 4, 1))
hist(posterior_draws$Delta, breaks = 50, probability = TRUE,
     col = "#BFD8E5", border = "white", xlim = c(-1, 4.5),
     main = "Posterior: mean age difference",
     xlab = "Squamous - Adenocarcinoma (years)", ylab = "Density")
curve(dnorm(x, delta_mean, delta_sd), add = TRUE, lwd = 2, col = "#1C4E68")
abline(v = 0, lty = 2, col = "#555555", lwd = 2)
abline(v = threshold, lty = 3, col = "#B65328", lwd = 2)
abline(v = delta_ci, lty = 2, col = "#277DA8")
legend("topright", bty = "n", cex = 0.85,
       legend = c("10,000 paired draws", "Analytical density", "95% credible limits",
                  "Zero difference", paste(threshold, "year threshold")),
       col = c("#BFD8E5", "#1C4E68", "#277DA8", "#555555", "#B65328"),
       lty = c(1, 1, 2, 2, 3), lwd = c(8, 2, 1, 2, 2))
mtext(sprintf("Mean = %.2f years; 95%% CrI [%.2f, %.2f]; P(Delta > 0) = %.2f%%",
              delta_mean, delta_ci[1], delta_ci[2], 100 * p_positive),
      side = 3, line = 0.4, cex = 0.8)
dev.off()


# H. Sequential updating in 10 batches -------------------------------------

# Randomly assign patients to batches within each subtype.
set.seed(2026)
rq2_data <- age_df
rq2_data$Batch <- NA
for (g in 1:2) {
  group_rows <- which(rq2_data$SUBTYPE == group_names[g])
  batch_labels <- rep(1:n_batches, length.out = n[g])
  rq2_data$Batch[group_rows] <- sample(batch_labels)
}
write.csv(rq2_data[, c("PATIENT_ID", "SUBTYPE", "Batch")],
          file.path(tables_dir, "00_batch_assignment.csv"), row.names = FALSE)

# Start from the original prior.
current_mean <- c(prior_mean, prior_mean)
current_var <- c(prior_sd^2, prior_sd^2)
cumulative_n <- c(0, 0)
sequential_results <- NULL

# Full-sample age variances stay fixed: this is a retrospective demonstration.
# Each update uses only the new batch.
for (b in 1:n_batches) {
  batch_n <- c(0, 0)

  for (g in 1:2) {
    new_ages <- rq2_data$AGE[rq2_data$Batch == b & rq2_data$SUBTYPE == group_names[g]]
    batch_n[g] <- length(new_ages)

    new_var <- 1 / (1 / current_var[g] + batch_n[g] / age_variance[g])
    new_mean <- new_var * (current_mean[g] / current_var[g] +
                            sum(new_ages) / age_variance[g])

    current_mean[g] <- new_mean
    current_var[g] <- new_var
    cumulative_n[g] <- cumulative_n[g] + batch_n[g]
  }

  step_delta <- current_mean[2] - current_mean[1]
  step_sd <- sqrt(sum(current_var))

  sequential_results <- rbind(sequential_results, data.frame(
    Batch = b, Batch_N_Ad = batch_n[1], Batch_N_Sq = batch_n[2],
    N_Ad = cumulative_n[1], N_Sq = cumulative_n[2], Total_N = sum(cumulative_n),
    Mu_Ad = current_mean[1], Var_Ad = current_var[1],
    Mu_Sq = current_mean[2], Var_Sq = current_var[2],
    Delta_Mean = step_delta, Delta_SD = step_sd,
    CrI_Lower = step_delta - z_95 * step_sd,
    CrI_Upper = step_delta + z_95 * step_sd,
    P_Delta_Positive = pnorm(0, step_delta, step_sd, lower.tail = FALSE),
    P_Delta_Over_Threshold = pnorm(threshold, step_delta, step_sd, lower.tail = FALSE)
  ))
}

print(sequential_results[, c("Batch", "Total_N", "Delta_Mean", "CrI_Lower",
                              "CrI_Upper", "P_Delta_Positive")], row.names = FALSE)
write.csv(sequential_results, file.path(tables_dir, "06_sequential_posterior.csv"),
          row.names = FALSE)


# I. Compare batches with the full-data posterior ----------------------------------------------------

batch_comparison <- data.frame(
  Parameter = c("mu_Ad: mean", "mu_Ad: variance", "mu_Sq: mean", "mu_Sq: variance",
                "Delta: mean", "Delta: variance"),
  All_At_Once = c(post_mean[1], post_var[1], post_mean[2], post_var[2],
                  delta_mean, delta_var),
  Final_Batch = c(current_mean[1], current_var[1], current_mean[2], current_var[2],
                  step_delta, step_sd^2)
)
batch_comparison$Absolute_Difference <- abs(batch_comparison$All_At_Once -
                                            batch_comparison$Final_Batch)

print(batch_comparison, row.names = FALSE)
write.csv(batch_comparison, file.path(tables_dir, "07_batch_vs_all.csv"), row.names = FALSE)

steps <- sequential_results

png(file.path(plots_dir, "04_sequential_update.png"),
    width = 1600, height = 1100, res = 150)
par(mfrow = c(2, 1), mar = c(4, 4, 3, 1))

plot(steps$Total_N, steps$Delta_Mean, type = "n",
     ylim = range(steps$CrI_Lower, steps$CrI_Upper),
     xlab = "Patients included", ylab = "Mean difference (years)",
     main = "Sequential posterior: Squamous - Adenocarcinoma")
polygon(c(steps$Total_N, rev(steps$Total_N)),
        c(steps$CrI_Lower, rev(steps$CrI_Upper)), col = "#D6E7EF", border = NA)
abline(h = 0, lty = 2, col = "#777777")
abline(h = delta_mean, lty = 3, col = "#B65328", lwd = 2)
lines(steps$Total_N, steps$Delta_Mean, type = "b", pch = 16, col = "#1C4E68", lwd = 2)
legend("topright", bty = "n", cex = 0.85,
       legend = c("Sequential mean", "95% credible interval", "All-at-once mean"),
       col = c("#1C4E68", "#D6E7EF", "#B65328"),
       lty = c(1, 1, 3), lwd = c(2, 8, 2))

plot(steps$Total_N, steps$P_Delta_Positive, type = "b", pch = 16,
     col = "#1C4E68", lwd = 2, ylim = c(0, 1),
     xlab = "Patients included", ylab = "P(Delta > 0 | data)",
     main = "Probability of a positive mean difference")
abline(h = p_positive, lty = 3, col = "#B65328", lwd = 2)
mtext("10 random batches; full-sample age variances held fixed", side = 3,
      line = 0.3, cex = 0.8)
dev.off()


# J. Prior sensitivity ----------------------------------------------------

sensitivity <- data.frame(
  Scenario = c("Mean 70, SD 5", "Mean 70, SD 10 (main)",
               "Mean 70, SD 20", "Mean 65, SD 10"),
  Prior_Mean = c(70, 70, 70, 65), Prior_SD = c(5, 10, 20, 10)
)

for (i in 1:nrow(sensitivity)) {
  test_mean <- sensitivity$Prior_Mean[i]
  test_sd <- sensitivity$Prior_SD[i]
  test_var <- 1 / (1 / test_sd^2 + n / age_variance)
  test_post_mean <- test_var * (test_mean / test_sd^2 + n * xbar / age_variance)
  test_delta <- test_post_mean[2] - test_post_mean[1]
  test_delta_sd <- sqrt(sum(test_var))

  sensitivity$Mu_Ad[i] <- test_post_mean[1]
  sensitivity$Mu_Sq[i] <- test_post_mean[2]
  sensitivity$Delta_Mean[i] <- test_delta
  sensitivity$CrI_Lower[i] <- test_delta - z_95 * test_delta_sd
  sensitivity$CrI_Upper[i] <- test_delta + z_95 * test_delta_sd
  sensitivity$P_Delta_Positive[i] <- pnorm(0, test_delta, test_delta_sd, lower.tail = FALSE)
}
print(sensitivity, row.names = FALSE)
write.csv(sensitivity, file.path(tables_dir, "08_prior_sensitivity.csv"), row.names = FALSE)

png(file.path(plots_dir, "05_prior_sensitivity.png"),
    width = 1400, height = 750, res = 150)
par(mar = c(4, 11, 3, 1))
scenario_y <- rev(1:nrow(sensitivity))
plot(sensitivity$Delta_Mean, scenario_y, pch = 16, col = "#1C4E68",
     xlim = range(0, sensitivity$CrI_Lower, sensitivity$CrI_Upper),
     ylim = c(0.5, nrow(sensitivity) + 0.5), yaxt = "n", ylab = "",
     xlab = "Squamous - Adenocarcinoma (years)", main = "Prior sensitivity: mean and 95% CrI")
axis(2, at = scenario_y, labels = sensitivity$Scenario, las = 1, cex.axis = 0.8)
segments(sensitivity$CrI_Lower, scenario_y, sensitivity$CrI_Upper, scenario_y,
         col = "#1C4E68", lwd = 2)
abline(v = 0, lty = 2, col = "#777777")
dev.off()


# L. Bootstrap for the mean difference ----------------------------------------------------

# Resample real patients with replacement within each subtype.
# This percentile interval is a frequentist robustness check.
set.seed(2073)
bootstrap_delta <- numeric(n_boot)
for (i in 1:n_boot) {
  bootstrap_ad <- sample(adeno_age, size = n[1], replace = TRUE)
  bootstrap_sq <- sample(squamous_age, size = n[2], replace = TRUE)
  bootstrap_delta[i] <- mean(bootstrap_sq) - mean(bootstrap_ad)
}
bootstrap_ci <- unname(quantile(bootstrap_delta, c(0.025, 0.975)))

bootstrap_summary <- data.frame(
  Observed_Difference = mean_age_difference,
  Bootstrap_Mean = mean(bootstrap_delta), Bootstrap_SE = sd(bootstrap_delta),
  Percentile_CI_Lower = bootstrap_ci[1], Percentile_CI_Upper = bootstrap_ci[2],
  Replications = n_boot
)
print(bootstrap_summary, row.names = FALSE)
write.csv(bootstrap_summary, file.path(tables_dir, "11_bootstrap_summary.csv"), row.names = FALSE)
write.csv(data.frame(Delta = bootstrap_delta),
          file.path(tables_dir, "12_bootstrap_replications.csv"), row.names = FALSE)

png(file.path(plots_dir, "07_bootstrap_comparison.png"),
    width = 1400, height = 850, res = 150)
par(mar = c(4, 4, 4, 1))
hist(bootstrap_delta, breaks = 50, probability = TRUE,
     col = "#D6E7EF", border = "white", xlim = c(-1, 4.5),
     main = "Bootstrap check for the mean difference",
     xlab = "Squamous - Adenocarcinoma (years)", ylab = "Density")
curve(dnorm(x, delta_mean, delta_sd), add = TRUE, col = "#B65328", lwd = 2)
abline(v = 0, col = "#777777", lty = 2)
legend("topright", bty = "n", cex = 0.85,
       legend = c("Within-group bootstrap", "Normal-Normal posterior density"),
       col = c("#D6E7EF", "#B65328"), lty = 1, lwd = c(8, 2))
mtext(sprintf("Bootstrap 95%% percentile CI [%.2f, %.2f]; Bayesian 95%% CrI [%.2f, %.2f]",
              bootstrap_ci[1], bootstrap_ci[2], delta_ci[1], delta_ci[2]),
      side = 3, line = 0.4, cex = 0.8)
dev.off()


##############################################################################
# Part 4. Priors and sensitivity
# Author: Zhanibek
##############################################################################
message("Running Part 4 (Zhanibek) ...")

# Part 4. Priors and sensitivity for RQ1 (Beta-Binomial) and RQ2 (Normal-Normal)
# Run from a folder with rq1_smoking_data.csv and rq2_age_data.csv, or pass paths:
# Rscript part4_priors_sensitivity.R path/rq1_smoking_data.csv path/rq2_age_data.csv path/output_dir
# Base R only. Output defaults to Part4_results.

args <- commandArgs(trailingOnly = TRUE)
rq1_path <- if (length(args) >= 1L) args[1] else "rq1_smoking_data.csv"
rq2_path <- if (length(args) >= 2L) args[2] else "rq2_age_data.csv"
out_dir <- if (length(args) >= 3L) args[3] else "Part4_results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(2074)
z95 <- qnorm(0.975)
n_draws <- 100000L


# A. RQ1 data: squamous counts by smoking group ---------------------------

groups <- c("Never", "Former", "Current")
smoking <- read.csv(rq1_path, colClasses = c(PATIENT_ID = "character"))
stopifnot(
  all(c("SMOKING_GROUP", "SQUAMOUS") %in% names(smoking)),
  !anyNA(smoking$SMOKING_GROUP), !anyNA(smoking$SQUAMOUS),
  setequal(smoking$SMOKING_GROUP, groups),
  all(smoking$SQUAMOUS %in% c(0, 1)))

n1 <- vapply(groups, function(g) sum(smoking$SMOKING_GROUP == g), numeric(1))
y1 <- vapply(groups, function(g) sum(smoking$SQUAMOUS[smoking$SMOKING_GROUP == g]), numeric(1))


# B. RQ1 priors ---------------------------------------------------------------

# ESS = a + b is the prior "sample size": how many patients the prior is worth.
priors1 <- data.frame(
  Prior = c("Beta(1,1)", "Beta(0.5,0.5)", "Beta(2,2)", "Beta(3,7)", "Beta(30,70)", "Beta(60,40)"),
  a = c(1, 0.5, 2, 3, 30, 60),
  b = c(1, 0.5, 2, 7, 70, 40),
  Role = c("main (uniform)", "Jeffreys", "weak, centred at 0.5",
           "mild, prior mean 0.3", "stress test, mean 0.3, ESS 100",
           "stress test, mean 0.6, ESS 100")
)
priors1$Prior_mean <- priors1$a / (priors1$a + priors1$b)
priors1$Prior_ESS <- priors1$a + priors1$b
write.csv(priors1, file.path(out_dir, "rq1_priors.csv"), row.names = FALSE)

group_rows <- do.call(rbind, lapply(seq_len(nrow(priors1)), function(i) {
  a <- priors1$a[i] + y1
  b <- priors1$b[i] + n1 - y1
  data.frame(
    Prior = priors1$Prior[i], Group = groups, n = n1, y = y1,
    Prior_weight_pct = 100 * priors1$Prior_ESS[i] / (priors1$Prior_ESS[i] + n1),
    Post_mean_pct = 100 * a / (a + b),
    Lower_95_pct = 100 * qbeta(0.025, a, b),
    Upper_95_pct = 100 * qbeta(0.975, a, b),
    row.names = NULL)
}))

contrasts <- data.frame(First = c("Current", "Former", "Current"),
                        Second = c("Never", "Never", "Former"))

contrast_rows <- do.call(rbind, lapply(seq_len(nrow(priors1)), function(i) {
  a <- priors1$a[i] + y1
  b <- priors1$b[i] + n1 - y1
  draws <- lapply(groups, function(g) rbeta(n_draws, a[g], b[g]))
  names(draws) <- groups
  do.call(rbind, lapply(seq_len(nrow(contrasts)), function(j) {
    f <- contrasts$First[j]
    s <- contrasts$Second[j]
    d <- 100 * (draws[[f]] - draws[[s]])
    # P(Delta <= 0) = P(p_second >= p_first), evaluated by numerical quadrature (no Monte Carlo error)
    p_nonpositive <- integrate(function(p) {
      dbeta(p, a[f], b[f]) * pbeta(p, a[s], b[s], lower.tail = FALSE)
    }, lower = 0, upper = 1, rel.tol = 1e-10, abs.tol = 1e-16)$value
    data.frame(
      Prior = priors1$Prior[i], Contrast = paste(f, "-", s),
      Mean_pp = mean(d),
      Lower_95_pp = unname(quantile(d, 0.025)),
      Upper_95_pp = unname(quantile(d, 0.975)),
      MCSE_mean_pp = sd(d) / sqrt(n_draws),
      P_nonpositive = p_nonpositive,
      Exact_mean_pp = unname(100 * (a[f] / (a[f] + b[f]) - a[s] / (a[s] + b[s]))),
      P_positive = 1 - p_nonpositive,
      row.names = NULL)
  }))
}))

# Consistency check with the RQ1 analysis (Miras): same likelihood, same posterior under Beta(1,1)
main1 <- group_rows[group_rows$Prior == "Beta(1,1)", ]
team_rq1_mean_pct <- c(Never = 16.81, Former = 46.53, Current = 46.89)
stopifnot(all(abs(main1$Post_mean_pct - team_rq1_mean_pct[main1$Group]) < 0.01))

write.csv(group_rows, file.path(out_dir, "rq1_sensitivity_groups.csv"), row.names = FALSE)
write.csv(contrast_rows, file.path(out_dir, "rq1_sensitivity_contrasts.csv"), row.names = FALSE)

primary1 <- contrast_rows[contrast_rows$Contrast == "Current - Never", ]

png(file.path(out_dir, "rq1_prior_sensitivity.png"), width = 1700, height = 800, res = 150)
par(mfrow = c(1, 2), las = 1)

par(mar = c(4.5, 6.5, 3.5, 1))
rows <- rev(seq_len(nrow(primary1)))
plot(primary1$Mean_pp, rows, pch = 16, col = "#145374", yaxt = "n", ylab = "",
     xlim = range(0, primary1$Lower_95_pp, primary1$Upper_95_pp),
     ylim = c(0.5, nrow(primary1) + 0.5),
     xlab = "Current - Never (percentage points)",
     main = "RQ1: contrast under each prior")
axis(2, at = rows, labels = primary1$Prior, cex.axis = 0.8)
segments(primary1$Lower_95_pp, rows, primary1$Upper_95_pp, rows, col = "#145374", lwd = 2)
abline(v = 0, lty = 2, col = "#596472")

par(mar = c(4.5, 4.5, 3.5, 1))
p_grid <- seq(0, 0.7, length.out = 700)
prior_cols <- c("#145374", "#277DA8", "#7FB3D5", "#D66A36", "#7A4E9C", "#2E8B57")
plot(p_grid, dbeta(p_grid, 1 + y1["Never"], 1 + n1["Never"] - y1["Never"]), type = "n",
     ylim = c(0, 14), xlab = "Squamous proportion among never smokers", ylab = "Posterior density",
     main = "RQ1: Never group (n = 111)")
for (i in seq_len(nrow(priors1))) {
  lines(p_grid, dbeta(p_grid, priors1$a[i] + y1["Never"], priors1$b[i] + n1["Never"] - y1["Never"]),
        col = prior_cols[i], lwd = 2)
}
abline(v = y1["Never"] / n1["Never"], lty = 3, col = "#596472")
legend("topright", legend = priors1$Prior, col = prior_cols, lwd = 2, bty = "n", cex = 0.75)
invisible(dev.off())


# C. RQ2 data: ages by subtype -------------------------------------------

subtypes <- c("Adenocarcinoma", "Squamous")
age <- read.csv(rq2_path)
stopifnot(all(c("AGE", "SUBTYPE") %in% names(age)), all(subtypes %in% age$SUBTYPE))
age <- age[!is.na(age$AGE), ]
stopifnot(is.numeric(age$AGE), all(is.finite(age$AGE)), !anyNA(age$SUBTYPE))

x2 <- lapply(subtypes, function(g) age$AGE[age$SUBTYPE == g])
names(x2) <- subtypes
n2 <- vapply(x2, length, numeric(1))
xbar <- vapply(x2, mean, numeric(1))
s2 <- vapply(x2, var, numeric(1))
stopifnot(all(n2 > 1), all(is.finite(s2)), all(s2 > 0))
write.csv(data.frame(Group = subtypes, n = n2, Mean_age = xbar, Variance = s2),
          file.path(out_dir, "rq2_data_summary.csv"), row.names = FALSE)


# D. RQ2: Normal priors with the sample variance held fixed (plug-in) ----------

scenarios <- data.frame(
  Scenario = c("N(70,10^2) main", "N(70,5^2)", "N(70,20^2)", "N(65,10^2)",
               "N(70,100^2) near-flat", "N(60,5^2) strong, off-centre"),
  Prior_mean = c(70, 70, 70, 65, 70, 60),
  Prior_sd = c(10, 5, 20, 10, 100, 5)
)

fixed_rows <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
  v <- 1 / (1 / scenarios$Prior_sd[i]^2 + n2 / s2)
  m <- v * (scenarios$Prior_mean[i] / scenarios$Prior_sd[i]^2 + n2 * xbar / s2)
  delta <- unname(m["Squamous"] - m["Adenocarcinoma"])
  delta_sd <- sqrt(sum(v))
  data.frame(
    Scenario = scenarios$Scenario[i], Variance = "fixed (plug-in)",
    Mean_years = delta,
    Lower_95 = delta - z95 * delta_sd, Upper_95 = delta + z95 * delta_sd,
    P_positive = pnorm(0, delta, delta_sd, lower.tail = FALSE),
    P_over_2_years = pnorm(2, delta, delta_sd, lower.tail = FALSE),
    MCSE_mean = NA_real_, row.names = NULL)
}))

# Consistency check with the RQ2 analysis (Raybek): main scenario Delta mean = 1.793
stopifnot(abs(fixed_rows$Mean_years[1] - 1.793) < 0.001)


# E. RQ2: unknown variance, independent grid-based draws (removes the plug-in approximation) ---

# Integrating mu out gives p(sigma2 | y) up to a constant, evaluated on a fine grid.
# sigma2 is approximated by a finite grid; mu | sigma2, y is an exact conditional Normal. The draws are
# independent (direct Monte Carlo, as in Week 11): no burn-in, no convergence diagnostics.
# Prior: sigma2 ~ Inverse-Gamma(a0, b0) with a0 = b0 = 0.001 (vague).
variance_grid <- function(x, m0, s0, a0 = 0.001, b0 = 0.001,
                          grid_size = 4000L, bounds = c(0.3, 3)) {
  n <- length(x)
  xbar <- mean(x)
  ss <- sum((x - xbar)^2)
  s2_grid <- seq(bounds[1], bounds[2], length.out = grid_size) * var(x)
  log_post <- -(a0 + 1) * log(s2_grid) - b0 / s2_grid -
    (n - 1) / 2 * log(s2_grid) - ss / (2 * s2_grid) +
    dnorm(xbar, m0, sqrt(s0^2 + s2_grid / n), log = TRUE)
  w <- exp(log_post - max(log_post))
  v <- 1 / (1 / s0^2 + n / s2_grid)
  m <- v * (m0 / s0^2 + n * xbar / s2_grid)
  list(sigma2 = s2_grid, w = w, m = m, v = v)
}

draw_unknown_variance <- function(x, m0, s0) {
  grid <- variance_grid(x, m0, s0)
  idx <- sample.int(length(grid$w), n_draws, replace = TRUE, prob = grid$w)
  list(mu = rnorm(n_draws, grid$m[idx], sqrt(grid$v[idx])), sigma2 = grid$sigma2[idx])
}

# Deterministic mixture moments: compare grid resolution and tail coverage.
grid_moments <- function(grid) {
  w <- grid$w / sum(grid$w)
  m <- sum(w * grid$m)
  c(Mean = m, SD = sqrt(sum(w * (grid$v + (grid$m - m)^2))),
    Edge_mass = sum(head(w, 10)) + sum(tail(w, 10)))
}
grid_checks <- do.call(rbind, lapply(c(1, 5), function(i) {
  do.call(rbind, lapply(subtypes, function(g) {
    base <- grid_moments(variance_grid(x2[[g]], scenarios$Prior_mean[i], scenarios$Prior_sd[i]))
    fine <- grid_moments(variance_grid(x2[[g]], scenarios$Prior_mean[i], scenarios$Prior_sd[i], grid_size = 8000L))
    wide <- grid_moments(variance_grid(x2[[g]], scenarios$Prior_mean[i], scenarios$Prior_sd[i], grid_size = 16000L, bounds = c(0.1, 6)))
    data.frame(Scenario = scenarios$Scenario[i], Group = g,
      Base_mean = base["Mean"], Base_sd = base["SD"],
      Fine_mean = fine["Mean"], Fine_sd = fine["SD"],
      Wide_mean = wide["Mean"], Wide_sd = wide["SD"],
      Base_edge_mass = base["Edge_mass"], Wide_edge_mass = wide["Edge_mass"],
      Stable = max(abs(base[1:2] - fine[1:2]), abs(base[1:2] - wide[1:2])) < 0.01 &&
        max(base["Edge_mass"], wide["Edge_mass"]) < 1e-6, row.names = NULL)
  }))
}))
write.csv(grid_checks, file.path(out_dir, "rq2_grid_stability.csv"), row.names = FALSE)
if (!all(grid_checks$Stable)) warning("Grid stability check failed; review bounds/resolution before reporting.")

unknown_rows <- do.call(rbind, lapply(c(1, 5), function(i) {
  ad <- draw_unknown_variance(x2$Adenocarcinoma, scenarios$Prior_mean[i], scenarios$Prior_sd[i])
  sq <- draw_unknown_variance(x2$Squamous, scenarios$Prior_mean[i], scenarios$Prior_sd[i])
  d <- sq$mu - ad$mu
  data.frame(
    Scenario = scenarios$Scenario[i], Variance = "unknown (grid-based Monte Carlo, IG(0.001,0.001))",
    Mean_years = mean(d),
    Lower_95 = unname(quantile(d, 0.025)), Upper_95 = unname(quantile(d, 0.975)),
    P_positive = mean(d > 0), P_over_2_years = mean(d > 2),
    MCSE_mean = sd(d) / sqrt(n_draws), row.names = NULL)
}))

# Sanity check: with a near-flat prior the posterior mean of Delta is the observed difference
stopifnot(abs(unknown_rows$Mean_years[2] - (xbar["Squamous"] - xbar["Adenocarcinoma"])) < 0.05)

rq2_rows <- rbind(fixed_rows, unknown_rows)
write.csv(scenarios, file.path(out_dir, "rq2_priors.csv"), row.names = FALSE)
write.csv(rq2_rows, file.path(out_dir, "rq2_sensitivity.csv"), row.names = FALSE)

png(file.path(out_dir, "rq2_prior_sensitivity.png"), width = 1500, height = 800, res = 150)
par(mar = c(4.5, 14, 3.5, 1), las = 1)
labels2 <- paste(rq2_rows$Scenario, ifelse(rq2_rows$Variance == "fixed (plug-in)", "| fixed var", "| unknown var"))
rows2 <- rev(seq_len(nrow(rq2_rows)))
plot(rq2_rows$Mean_years, rows2, pch = 16, col = "#1C4E68", yaxt = "n", ylab = "",
     xlim = range(0, rq2_rows$Lower_95, rq2_rows$Upper_95), ylim = c(0.5, nrow(rq2_rows) + 0.5),
     xlab = "Squamous - Adenocarcinoma (years)", main = "RQ2: mean age difference under each prior")
axis(2, at = rows2, labels = labels2, cex.axis = 0.75)
segments(rq2_rows$Lower_95, rows2, rq2_rows$Upper_95, rows2, col = "#1C4E68", lwd = 2)
abline(v = 0, lty = 2, col = "#596472")
invisible(dev.off())


# F. One robustness table for both questions ------------------------------

summary_tbl <- rbind(
  data.frame(Question = "RQ1: Current - Never (pp)", Prior = primary1$Prior,
             Estimate = primary1$Mean_pp, Lower_95 = primary1$Lower_95_pp,
             Upper_95 = primary1$Upper_95_pp),
  data.frame(Question = "RQ2: Squamous - Adeno (years)",
             Prior = paste(rq2_rows$Scenario, "|", rq2_rows$Variance),
             Estimate = rq2_rows$Mean_years, Lower_95 = rq2_rows$Lower_95,
             Upper_95 = rq2_rows$Upper_95))
summary_tbl$P_positive <- c(primary1$P_positive, rq2_rows$P_positive)
summary_tbl$Interval_excludes_zero <- summary_tbl$Lower_95 > 0 | summary_tbl$Upper_95 < 0
write.csv(summary_tbl, file.path(out_dir, "part4_summary.csv"), row.names = FALSE)

print(priors1, row.names = FALSE)
print(group_rows, row.names = FALSE)
print(contrast_rows, row.names = FALSE)
print(rq2_rows, row.names = FALSE)
print(summary_tbl, row.names = FALSE)

# G. Prior density plots and all RQ1 contrasts
png(file.path(out_dir, "rq1_prior_distributions.png"), width = 1500, height = 600, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
p <- seq(0.001, 0.999, length.out = 1000)
for (ids in list(1:4, 5:6)) {
  den <- sapply(ids, function(i) dbeta(p, priors1$a[i], priors1$b[i]))
  matplot(p, den, type = "l", lty = 1, lwd = 2, col = prior_cols[ids],
          xlab = "Squamous proportion (p)", ylab = "Prior density",
          main = if (length(ids) == 4) "Weak and mild priors" else "Strong stress-test priors")
  legend("topright", legend = priors1$Prior[ids], col = prior_cols[ids], lwd = 2, bty = "n", cex = 0.8)
}
invisible(dev.off())

png(file.path(out_dir, "rq2_prior_distributions.png"), width = 1500, height = 600, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
ages <- seq(20, 110, length.out = 1000)
den <- sapply(seq_len(nrow(scenarios)), function(i) dnorm(ages, scenarios$Prior_mean[i], scenarios$Prior_sd[i]))
matplot(ages, den, type = "l", lty = 1, lwd = 2, col = prior_cols,
        xlab = "Group mean age (years)", ylab = "Prior density", main = "Normal prior comparison")
legend("topright", legend = paste0("N(", scenarios$Prior_mean, ",", scenarios$Prior_sd, "^2)"),
       col = prior_cols, lwd = 2, bty = "n", cex = 0.7)
ages <- seq(-250, 390, length.out = 1000)
plot(ages, dnorm(ages, 70, 100), type = "l", lwd = 2, col = prior_cols[5],
     xlab = "Group mean age (years)", ylab = "Prior density", main = "Near-flat prior: broad range")
abline(v = c(20, 110), lty = 3, col = "gray")
invisible(dev.off())

png(file.path(out_dir, "rq1_all_contrasts.png"), width = 1800, height = 650, res = 150)
par(mfrow = c(1, 3), mar = c(4.5, 6.5, 3, 1), las = 1)
for (k in unique(contrast_rows$Contrast)) {
  z <- contrast_rows[contrast_rows$Contrast == k, ]
  yy <- rev(seq_len(nrow(z)))
  plot(z$Mean_pp, yy, pch = 16, col = "#145374", yaxt = "n", ylab = "",
       xlim = range(0, z$Lower_95_pp, z$Upper_95_pp), ylim = c(0.5, nrow(z) + 0.5),
       xlab = "Difference (percentage points)", main = k)
  axis(2, at = yy, labels = z$Prior, cex.axis = 0.75)
  segments(z$Lower_95_pp, yy, z$Upper_95_pp, yy, col = "#145374", lwd = 2)
  abline(v = 0, lty = 2, col = "gray")
}
invisible(dev.off())
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))


##############################################################################
# Part 5. Model checking and numbers check
# Author: Bereket
##############################################################################
message("Running Part 5 (Bereket) ...")

# Part 5. Model checking and numbers check
# Reads rq1_smoking_data.csv and rq2_age_data.csv from the working folder (written by Part 1).
# Part 5 also compares the group's reported numbers with the files written by Parts 2-4.
# Base R only. Output goes to Part5_results/.

out_dir <- "Part5_results"
dir.create(out_dir, showWarnings = FALSE)
set.seed(2025)
M <- 20000L   # posterior draws for the RQ1 checks
R <- 4000L    # replicated datasets for the RQ2 checks


# A. RQ1: do the observed squamous counts look like the model's replicates? ----

groups <- c("Never", "Former", "Current")
smk <- read.csv("rq1_smoking_data.csv", colClasses = c(PATIENT_ID = "character"))
stopifnot(all(c("SMOKING_GROUP", "SQUAMOUS", "SMOKING_HISTORY") %in% names(smk)))
smk$SMOKING_HISTORY <- trimws(smk$SMOKING_HISTORY)

n1 <- vapply(groups, function(g) sum(smk$SMOKING_GROUP == g), numeric(1))
y1 <- vapply(groups, function(g) sum(smk$SQUAMOUS[smk$SMOKING_GROUP == g]), numeric(1))

# Posterior predictive check with T(y) = y_g, model Beta(1,1) prior + Binomial likelihood.
# p_mid = P(y_rep > y) + 0.5 P(y_rep = y), the mid-p for discrete data (BDA3, p. 152-153).
count_check <- do.call(rbind, lapply(groups, function(g) {
  theta <- rbeta(M, 1 + y1[g], 1 + n1[g] - y1[g])
  y_rep <- rbinom(M, n1[g], theta)
  data.frame(Group = g, n = n1[g], y_obs = y1[g], y_rep_mean = mean(y_rep),
             y_rep_lower = unname(quantile(y_rep, 0.025)),
             y_rep_upper = unname(quantile(y_rep, 0.975)),
             p_mid = mean(y_rep > y1[g]) + 0.5 * mean(y_rep == y1[g]),
             row.names = NULL)
}))
write.csv(count_check, file.path(out_dir, "rq1_count_check.csv"), row.names = FALSE)

png(file.path(out_dir, "rq1_count_check.png"), width = 1600, height = 600, res = 150)
par(mfrow = c(1, 3), mar = c(4.2, 4, 3, 1))
for (g in groups) {
  theta <- rbeta(M, 1 + y1[g], 1 + n1[g] - y1[g])
  y_rep <- rbinom(M, n1[g], theta)
  hist(y_rep, breaks = 40, col = "#BFD8E5", border = "white", main = paste0(g, " (n = ", n1[g], ")"),
       xlab = "Replicated squamous count", ylab = "Frequency")
  abline(v = y1[g], col = "#B65328", lwd = 2)
}
invisible(dev.off())


# B. RQ1: is the "Former" group homogeneous? -------------------------------------

# Former smokers are three recorded categories pooled into one theta. If that is fair,
# the category counts should look like Binomial(n_k, theta). The discrepancy
# T(y, theta) = sum_k (y_k - n_k theta)^2 / (n_k theta (1 - theta)) depends on theta, so each
# posterior draw gets its own replicate (BDA3, p. 145-146).
former <- smk[smk$SMOKING_GROUP == "Former", ]
cats <- sort(unique(former$SMOKING_HISTORY))
nk <- vapply(cats, function(k) sum(former$SMOKING_HISTORY == k), numeric(1))
yk <- vapply(cats, function(k) sum(former$SQUAMOUS[former$SMOKING_HISTORY == k]), numeric(1))

discrepancy <- function(y, theta) sum((y - nk * theta)^2 / (nk * theta * (1 - theta)))

theta_f <- rbeta(M, 1 + y1["Former"], 1 + n1["Former"] - y1["Former"])
T_obs <- vapply(theta_f, function(t) discrepancy(yk, t), numeric(1))
T_rep <- vapply(theta_f, function(t) discrepancy(rbinom(length(nk), nk, t), t), numeric(1))
p_former <- mean(T_rep >= T_obs)
p_former_text <- if (p_former == 0) paste0("< ", 1 / M) else format(round(p_former, 4))

rep_k <- sapply(seq_along(nk), function(k) rbinom(M, nk[k], theta_f))
former_check <- data.frame(
  Category = cats, n = nk, y_obs = yk, observed_pct = 100 * yk / nk,
  predicted_lower_pct = 100 * apply(rep_k, 2, quantile, 0.025) / nk,
  predicted_upper_pct = 100 * apply(rep_k, 2, quantile, 0.975) / nk,
  row.names = NULL)
former_check$Discrepancy_T_obs_median <- median(T_obs)
former_check$Discrepancy_T_rep_median <- median(T_rep)
former_check$p_B <- p_former_text
write.csv(former_check, file.path(out_dir, "rq1_former_check.csv"), row.names = FALSE)

png(file.path(out_dir, "rq1_former_check.png"), width = 1500, height = 700, res = 150)
par(mar = c(4.5, 15, 3.5, 1), las = 1)
rows <- rev(seq_along(cats))
plot(former_check$observed_pct, rows, pch = 16, col = "#B65328", yaxt = "n", ylab = "",
     xlim = c(0, 100), ylim = c(0.5, length(cats) + 0.5),
     xlab = "Squamous cases (%)", main = "Former smokers: observed vs 95% predicted range")
axis(2, at = rows, labels = sub("Current Reformed Smoker", "Reformed", cats), cex.axis = 0.75)
segments(former_check$predicted_lower_pct, rows, former_check$predicted_upper_pct, rows,
         col = "#145374", lwd = 6, lend = 1)
points(former_check$observed_pct, rows, pch = 16, col = "#B65328", cex = 1.4)
legend("topright", legend = c("95% predicted, one theta for all Former", "observed"),
       col = c("#145374", "#B65328"), lwd = c(6, NA), pch = c(NA, 16), bty = "n", cex = 0.8)
invisible(dev.off())

# Refinement after the failed check: each recorded category gets its own Beta(1,1) posterior.
five_names <- c("Never", cats, "Current")
five_n <- c(n1["Never"], nk, n1["Current"])
five_y <- c(y1["Never"], yk, y1["Current"])
five_a <- 1 + five_y
five_b <- 1 + five_n - five_y
five_group <- data.frame(
  Category = five_names, n = unname(five_n), y = unname(five_y),
  Observed_pct = 100 * five_y / five_n,
  Post_mean_pct = 100 * five_a / (five_a + five_b),
  Lower_95_pct = 100 * qbeta(0.025, five_a, five_b),
  Upper_95_pct = 100 * qbeta(0.975, five_a, five_b),
  row.names = NULL)

# P(theta_Current > theta_category | y), exact integration (independent Beta posteriors)
prob_greater <- function(a1, b1, a2, b2) {
  integrate(function(p) dbeta(p, a2, b2) * pbeta(p, a1, b1, lower.tail = FALSE),
            lower = 0, upper = 1, rel.tol = 1e-10)$value
}
cur <- length(five_names)
five_group$P_Current_greater <- vapply(seq_along(five_names), function(i) {
  if (i == cur) NA_real_ else prob_greater(five_a[cur], five_b[cur], five_a[i], five_b[i])
}, numeric(1))
write.csv(five_group, file.path(out_dir, "rq1_five_group_posterior.csv"), row.names = FALSE)


# C. RQ2: does a Normal age model reproduce the shape of the observed ages? ------

# Team model (Part 3): mean ~ N(70, 10^2), variance fixed at the sample value.
# Ages are whole numbers, so each replicated age is rounded.
subtypes <- c("Adenocarcinoma", "Squamous")
age <- read.csv("rq2_age_data.csv")
stopifnot(all(c("AGE", "SUBTYPE") %in% names(age)))
age <- age[!is.na(age$AGE), ]

skewness <- function(x) mean((x - mean(x))^3) / mean((x - mean(x))^2)^1.5
test_stats <- list(mean = mean, sd = sd, skewness = skewness, min = min, max = max,
                   share_80_plus = function(z) mean(z >= 80))

age_check <- list()
rep_store <- list()
for (g in subtypes) {
  x <- age$AGE[age$SUBTYPE == g]
  n <- length(x)
  post_var <- 1 / (1 / 10^2 + n / var(x))
  post_mean <- post_var * (70 / 10^2 + n * mean(x) / var(x))
  mu <- rnorm(R, post_mean, sqrt(post_var))
  reps <- vapply(seq_len(R), function(i) {
    z <- round(rnorm(n, mu[i], sd(x)))
    vapply(test_stats, function(f) f(z), numeric(1))
  }, numeric(length(test_stats)))
  rep_store[[g]] <- list(x = x, reps = reps, mu = mu)
  age_check[[g]] <- data.frame(
    Subtype = g, n = n, Statistic = names(test_stats),
    Observed = vapply(test_stats, function(f) f(x), numeric(1)),
    Replicated_mean = rowMeans(reps),
    Replicated_lower = apply(reps, 1, quantile, 0.025),
    Replicated_upper = apply(reps, 1, quantile, 0.975),
    p_B = vapply(seq_along(test_stats), function(j) mean(reps[j, ] >= test_stats[[j]](x)), numeric(1)),
    row.names = NULL)
}
age_check <- do.call(rbind, age_check)
# BDA3 p. 150: extreme tail areas (< 0.01 or > 0.99) mark major failures; this is a guide, not a rule.
age_check$Extreme_tail <- age_check$p_B < 0.01 | age_check$p_B > 0.99
write.csv(age_check, file.path(out_dir, "rq2_age_check.csv"), row.names = FALSE)

png(file.path(out_dir, "rq2_age_check.png"), width = 1700, height = 1100, res = 150)
par(mfrow = c(2, 3), mar = c(4.2, 4, 3, 1))
for (g in subtypes) {
  s <- rep_store[[g]]
  hist(s$x, breaks = seq(30, 95, by = 5), freq = FALSE, col = "#D6E7EF", border = "white",
       main = paste(g, "- observed vs replicated"), xlab = "Age at diagnosis", ylim = c(0, 0.06))
  for (i in 1:30) lines(density(round(rnorm(length(s$x), s$mu[i], sd(s$x))), bw = 2.5),
                        col = rgb(0.7, 0.33, 0.16, 0.25))
  for (stat in c("skewness", "max")) {
    j <- match(stat, names(test_stats))
    hist(s$reps[j, ], breaks = 40, col = "#BFD8E5", border = "white",
         main = paste(g, "-", stat), xlab = paste("Replicated", stat), ylab = "Frequency")
    abline(v = test_stats[[j]](s$x), col = "#B65328", lwd = 2)
  }
}
invisible(dev.off())

# Does the Normal-shape misfit matter for the difference in means? Bootstrap check.
boot_ad <- age$AGE[age$SUBTYPE == "Adenocarcinoma"]
boot_sq <- age$AGE[age$SUBTYPE == "Squamous"]
B <- 5000L
boot <- t(vapply(seq_len(B), function(i) {
  a <- sample(boot_ad, replace = TRUE)
  s <- sample(boot_sq, replace = TRUE)
  c(mean_diff = mean(s) - mean(a), median_diff = median(s) - median(a))
}, numeric(2)))
robust <- data.frame(
  Quantity = c("Difference in means (years)", "Difference in medians (years)"),
  Observed = c(mean(boot_sq) - mean(boot_ad), median(boot_sq) - median(boot_ad)),
  Boot_lower_95 = apply(boot, 2, quantile, 0.025),
  Boot_upper_95 = apply(boot, 2, quantile, 0.975),
  row.names = NULL)
write.csv(robust, file.path(out_dir, "rq2_shape_robustness.csv"), row.names = FALSE)


# D. Numbers check: reported values vs values reproduced by this run ------------

read_value <- function(path, row_test, column) {
  if (!file.exists(path)) return(NA_real_)
  d <- read.csv(path, stringsAsFactors = FALSE)
  v <- d[row_test(d), column]
  if (length(v) == 1L) as.numeric(v) else NA_real_
}
group_mean <- 100 * (1 + y1) / (2 + n1)

checks <- data.frame(
  Item = c("RQ1 patients with known smoking", "RQ2 patients with known age",
           "RQ1 posterior mean Never (%)", "RQ1 posterior mean Former (%)", "RQ1 posterior mean Current (%)",
           "RQ1 Current - Never mean (pp)", "RQ1 Current - Never lower 95 (pp)", "RQ1 Current - Never upper 95 (pp)",
           "RQ1 Former - Never mean (pp)", "RQ1 Current - Former mean (pp)",
           "RQ2 Delta mean (years)", "RQ2 Delta lower 95", "RQ2 Delta upper 95",
           "RQ2 P(Delta > 0)", "RQ2 P(Delta > 2)",
           "Part 4 RQ1 Current - Never under Beta(1,1) (pp)",
           "Part 4 RQ2 Delta with unknown variance (years)"),
  Reported = c(1087, 955, 16.81, 46.53, 46.89, 30.14, 20.84, 38.91, 29.76, 0.37,
               1.793, 0.615, 2.971, 0.9986, 0.365, 30.09, 1.794),
  Tolerance = c(0, 0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                0.001, 0.001, 0.001, 0.0001, 0.0005, 0.05, 0.02),
  Reproduced = c(
    nrow(smk), nrow(age), unname(group_mean["Never"]), unname(group_mean["Former"]), unname(group_mean["Current"]),
    read_value("RQ1_results/posterior_contrasts.csv", function(d) d$contrast == "Current - Never", "posterior_mean_pp"),
    read_value("RQ1_results/posterior_contrasts.csv", function(d) d$contrast == "Current - Never", "lower_95_pp"),
    read_value("RQ1_results/posterior_contrasts.csv", function(d) d$contrast == "Current - Never", "upper_95_pp"),
    read_value("RQ1_results/posterior_contrasts.csv", function(d) d$contrast == "Former - Never", "posterior_mean_pp"),
    read_value("RQ1_results/posterior_contrasts.csv", function(d) d$contrast == "Current - Former", "posterior_mean_pp"),
    read_value("RQ2_continuation_results/tables/03_posterior.csv", function(d) d$Parameter == "Delta_Sq_minus_Ad", "Mean"),
    read_value("RQ2_continuation_results/tables/03_posterior.csv", function(d) d$Parameter == "Delta_Sq_minus_Ad", "CrI_Lower"),
    read_value("RQ2_continuation_results/tables/03_posterior.csv", function(d) d$Parameter == "Delta_Sq_minus_Ad", "CrI_Upper"),
    read_value("RQ2_continuation_results/tables/04_probabilities.csv", function(d) d$Event == "Delta > 0", "Probability"),
    read_value("RQ2_continuation_results/tables/04_probabilities.csv", function(d) d$Event == "Delta > 2", "Probability"),
    read_value("Part4_results/rq1_sensitivity_contrasts.csv",
               function(d) d$Prior == "Beta(1,1)" & d$Contrast == "Current - Never", "Mean_pp"),
    read_value("Part4_results/rq2_sensitivity.csv",
               function(d) d$Scenario == "N(70,10^2) main" & grepl("^unknown", d$Variance), "Mean_years")))
checks$Match <- !is.na(checks$Reproduced) & abs(checks$Reproduced - checks$Reported) <= checks$Tolerance
write.csv(checks, file.path(out_dir, "numbers_check.csv"), row.names = FALSE)


# E. Console summary -------------------------------------------------------

cat("\n== RQ1 count check (p_mid near 0.5 is expected: three counts, three free parameters) ==\n")
print(count_check, row.names = FALSE)
cat("\n== RQ1 Former smokers: one theta for three categories, Bayesian p =", p_former_text, "==\n")
print(former_check[, c("Category", "n", "y_obs", "observed_pct", "predicted_lower_pct", "predicted_upper_pct")], row.names = FALSE)
cat("\n== RQ1 each recorded category with its own Beta(1,1) posterior ==\n")
print(five_group, row.names = FALSE)
cat("\n== RQ2 age check (Extreme_tail: p_B < 0.01 or > 0.99) ==\n")
print(age_check, row.names = FALSE)
cat("\n== RQ2 do the shape problems change the difference? ==\n")
print(robust, row.names = FALSE)
cat("\n== Numbers check:", sum(checks$Match), "of", nrow(checks), "reported values reproduced ==\n")
print(checks, row.names = FALSE)
if (!all(checks$Match)) warning("Some reported numbers were not reproduced: see Part5_results/numbers_check.csv")


##############################################################################
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
message("Done. Results are in ", run_results_dir)
