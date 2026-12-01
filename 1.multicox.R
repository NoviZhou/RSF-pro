############################################################
# Multivariable Cox model and median risk-score grouping
############################################################

library(survival)
library(survminer)

# Output directory
setwd("D:/Protein-Recurrence/4.ML/")

############################################################
# Helper functions
############################################################

# Check whether requested proteins are present
check_features <- function(features, available_features, dataset_name) {
  missing_features <- setdiff(features, available_features)

  if (length(missing_features) > 0) {
    stop(
      dataset_name,
      ": the following proteins are missing: ",
      paste(missing_features, collapse = ", ")
    )
  }
}

# Fit a cohort-specific Cox model, divide by the median score,
# and save the Kaplan-Meier plot and group assignments.
run_median_cox <- function(
  surv_file,
  legend_title,
  pdf_file,
  csv_file,
  palette,
  xlab = "Time"
) {
  if (ncol(surv_file) < 4) {
    stop("At least one protein column is required.")
  }

  # The first three columns must be patient ID, event, and time.
  dat <- surv_file
  names(dat)[1:3] <- c("ProtienID", "event", "time")

  if (anyDuplicated(dat$ProtienID)) {
    stop(legend_title, ": duplicated patient IDs were detected.")
  }

  # Convert event and time to numeric values.
  dat$event <- suppressWarnings(as.numeric(as.character(dat$event)))
  dat$time <- suppressWarnings(as.numeric(as.character(dat$time)))

  # Convert protein columns to numeric values.
  protein_names <- names(dat)[-(1:3)]

  dat[protein_names] <- lapply(
    dat[protein_names],
    function(x) suppressWarnings(as.numeric(as.character(x)))
  )

  # Remove incomplete or non-finite observations before model fitting.
  protein_matrix <- as.matrix(dat[protein_names])

  keep <- !is.na(dat$ProtienID) &
    is.finite(dat$event) &
    is.finite(dat$time) &
    apply(is.finite(protein_matrix), 1, all)

  if (any(!keep)) {
    message(
      legend_title,
      ": excluded ",
      sum(!keep),
      " observations with missing or non-finite values."
    )
  }

  dat <- dat[keep, , drop = FALSE]

  if (nrow(dat) == 0) {
    stop(legend_title, ": no complete observations remain.")
  }

  if (!all(dat$event %in% c(0, 1))) {
    stop(
      legend_title,
      ": event must be coded as 0 = censored and 1 = event."
    )
  }

  if (any(dat$time < 0)) {
    stop(legend_title, ": negative follow-up times were detected.")
  }

  if (sum(dat$event == 1) == 0) {
    stop(legend_title, ": no events were detected.")
  }

  # Fit the multivariable Cox model within this cohort.
  cox_data <- dat[, c("time", "event", protein_names), drop = FALSE]

  protein_multicox <- coxph(
    Surv(time, event) ~ .,
    data = cox_data
  )

  protein_coef <- coef(protein_multicox)

  if (any(!is.finite(protein_coef))) {
    stop(
      legend_title,
      ": one or more Cox coefficients are not estimable. ",
      "Check missing values, constant proteins, collinearity, ",
      "and the number of events."
    )
  }

  # Calculate the uncentered linear predictor.
  protein_risk_score <- as.numeric(
    as.matrix(dat[, protein_names, drop = FALSE]) %*% protein_coef
  )

  dat$protein_risk_score <- protein_risk_score

  # Divide patients by the median risk score.
  median_cutoff <- median(dat$protein_risk_score)

  dat$group <- factor(
    ifelse(
      dat$protein_risk_score <= median_cutoff,
      "low",
      "high"
    ),
    levels = c("low", "high")
  )

  group_counts <- table(dat$group)

  message("\n", legend_title)
  message("Number of patients: ", nrow(dat))
  message("Number of events: ", sum(dat$event == 1))
  message("Median risk score: ", median_cutoff)
  print(group_counts)

  if (any(group_counts == 0)) {
    stop(
      legend_title,
      ": one risk group is empty. Check for tied risk scores."
    )
  }

  # Export patient-level group assignments.
  export_data <- dat[
    ,
    c("ProtienID", "event", "time", "protein_risk_score", "group"),
    drop = FALSE
  ]

  write.csv(export_data, csv_file, row.names = FALSE)

  # Kaplan-Meier survival curves.
  fit <- survfit(
    Surv(time, event) ~ group,
    data = dat
  )

  # Log-rank test.
  logrank <- survdiff(
    Surv(time, event) ~ group,
    data = dat
  )

  p.val <- pchisq(
    logrank$chisq,
    df = length(logrank$n) - 1,
    lower.tail = FALSE
  )

  # Original observed/expected approximation for HR and 95% CI.
  # The order is low risk first, high risk second.
  observed <- logrank$obs
  expected <- logrank$exp

  if (any(observed <= 0) || any(expected <= 0)) {
    hr_text <- "Hazard Ratio: not estimable"
    ci_text <- "95% CI: not estimable"
  } else {
    hr <- (observed[2] / expected[2]) /
      (observed[1] / expected[1])

    se_log_hr <- sqrt(1 / expected[2] + 1 / expected[1])

    low95 <- exp(log(hr) - qnorm(0.975) * se_log_hr)
    up95 <- exp(log(hr) + qnorm(0.975) * se_log_hr)

    hr_text <- sprintf("Hazard Ratio = %.2f", hr)
    ci_text <- sprintf("95%% CI: %.2f - %.2f", low95, up95)
  }

  p_text <- if (is.na(p.val)) {
    "p = NA"
  } else if (p.val < 0.001) {
    "p < 0.001"
  } else {
    sprintf("p = %.3f", p.val)
  }

  # Palette order: low risk, high risk.
  p <- ggsurvplot(
    fit,
    data = dat,
    conf.int = FALSE,
    palette = palette,
    surv.median.line = "hv",
    legend.title = legend_title,
    font.legend = 12,
    legend.labs = c("Low-risk", "High-risk"),
    pval = paste(p_text, hr_text, ci_text, sep = "\n"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    xlab = xlab,
    ylab = "Survival probability"
  )

  pdf(pdf_file, width = 6, height = 7, onefile = FALSE)

  tryCatch(
    print(p),
    finally = dev.off()
  )

  invisible(list(
    data = export_data,
    cox_model = protein_multicox,
    coefficients = protein_coef,
    cutoff = median_cutoff,
    km_fit = fit,
    logrank = logrank,
    plot = p
  ))
}

############################################################
# Read candidate proteins
############################################################

feature <- read.csv(
  "D:/Protein-Recurrence/4.ML/Lasso+RSF.csv",
  stringsAsFactors = FALSE
)

# The original code uses feature$x or feature[, 1].
# Confirm that the first column contains protein names.
features <- as.character(feature[[1]])

if (anyNA(features) || any(features == "") || anyDuplicated(features)) {
  stop("The feature list contains missing, empty, or duplicated names.")
}

############################################################
# 1. Shengjing cohort: RFS
############################################################

mat <- read.csv(
  "D:/Protein-Recurrence/data/protein_expr.csv",
  row.names = 1,
  check.names = FALSE
)

sample <- read.table(
  "D:/蛋白质组/protein/clinic_OS_RFS.txt",
  sep = "\t",
  header = TRUE
)

sample <- sample[
  sample$Type %in% c("serous", "endometr", "clear"),
  c(1, 9, 11)
]

names(sample)[1] <- "ProtienID"

# Divide by 30 only if the original time unit is days.
sample[, 3] <- sample[, 3] / 30

check_features(features, rownames(mat), "Shengjing expression data")

mat_Feature <- as.data.frame(
  t(mat[features, , drop = FALSE]),
  check.names = FALSE
)

mat_Feature$ProtienID <- rownames(mat_Feature)

surv_file <- merge(
  sample,
  mat_Feature,
  by = "ProtienID",
  all = FALSE
)

self_rfs <- run_median_cox(
  surv_file = surv_file,
  legend_title = "Self (RFS)",
  pdf_file = "Self_RFS.pdf",
  csv_file = "Self_RFS_median_group.csv",
  palette = c("#798A76", "#A67D7D"),
  xlab = "Time (months)"
)

############################################################
# 2. Shengjing cohort: OS
############################################################

sample <- read.table(
  "D:/蛋白质组/protein/clinic_OS_RFS.txt",
  sep = "\t",
  header = TRUE
)

sample <- sample[
  sample$Type %in% c("serous", "endometr", "clear"),
  c(1, 4, 5)
]

names(sample)[1] <- "ProtienID"

# Divide by 30 only if the original time unit is days.
sample[, 3] <- sample[, 3] / 30

surv_file <- merge(
  sample,
  mat_Feature,
  by = "ProtienID",
  all = FALSE
)

self_os <- run_median_cox(
  surv_file = surv_file,
  legend_title = "Self (OS)",
  pdf_file = "Self_OS.pdf",
  csv_file = "Self_OS_median_group.csv",
  palette = c("#83939E", "#C2A992"),
  xlab = "Time (months)"
)

############################################################
# 3. CPTAC cohort: RFS
############################################################

survival_data <- read.table(
  "D:/Protein-Recurrence/data/CPTAC/survival.txt",
  header = TRUE,
  sep = "\t"
)[, c(1, 6, 5)]

names(survival_data) <- c("ProtienID", "OS", "OS.time")
survival_data <- na.omit(survival_data)

expr <- read.table(
  "D:/Protein-Recurrence/data/CPTAC/expr.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

expr[expr == "NaN"] <- 0

check_features(features, rownames(expr), "CPTAC expression data")

CPTAC_Feature <- as.data.frame(
  t(expr[features, , drop = FALSE]),
  check.names = FALSE
)

CPTAC_Feature$ProtienID <- rownames(CPTAC_Feature)

surv_file <- merge(
  survival_data,
  CPTAC_Feature,
  by = "ProtienID",
  all = FALSE
)

cptac_rfs <- run_median_cox(
  surv_file = surv_file,
  legend_title = "CPTAC (RFS)",
  pdf_file = "CPTAC_RFS.pdf",
  csv_file = "CPTAC_RFS_median_group.csv",
  palette = c("#798A76", "#A67D7D"),
  xlab = "Time"
)

############################################################
# 4. CPTAC cohort: OS
############################################################

survival_data <- read.table(
  "D:/Protein-Recurrence/data/CPTAC/survival.txt",
  header = TRUE,
  sep = "\t"
)[, c(1, 9, 8)]

names(survival_data) <- c("ProtienID", "OS", "OS.time")
survival_data <- na.omit(survival_data)

surv_file <- merge(
  survival_data,
  CPTAC_Feature,
  by = "ProtienID",
  all = FALSE
)

cptac_os <- run_median_cox(
  surv_file = surv_file,
  legend_title = "CPTAC (OS)",
  pdf_file = "CPTAC_OS.pdf",
  csv_file = "CPTAC_OS_median_group.csv",
  palette = c("#83939E", "#C2A992"),
  xlab = "Time"
)

############################################################
# 5. PXD033169 serum cohort: RFS
############################################################

survival_data <- read.table(
  "D:/Protein-Recurrence/data/High-Grade Serous Ovarian Cancer+RFS/survival.txt",
  header = TRUE,
  sep = "\t"
)[, c(1, 5, 4)]

names(survival_data) <- c("ProtienID", "OS", "OS.time")

expr <- read.table(
  "D:/Protein-Recurrence/data/High-Grade Serous Ovarian Cancer+RFS/expr.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

expr[is.na(expr)] <- 0

available_features <- intersect(features, rownames(expr))
missing_features <- setdiff(features, rownames(expr))

message(
  "PXD033169 proteins unavailable: ",
  paste(missing_features, collapse = ", ")
)

if (length(available_features) < 8) {
  stop(
    "PXD033169 has fewer than eight available proteins; ",
    "cannot reproduce the original eighth-column removal."
  )
}

serum_Feature <- as.data.frame(
  t(expr[available_features, , drop = FALSE]),
  check.names = FALSE
)

# Preserve the original code's removal of the eighth protein column.
message(
  "PXD033169: removing the eighth available protein: ",
  colnames(serum_Feature)[8]
)

serum_Feature <- serum_Feature[, -8, drop = FALSE]
serum_Feature$ProtienID <- rownames(serum_Feature)

surv_file <- merge(
  survival_data,
  serum_Feature,
  by = "ProtienID",
  all = FALSE
)

pxd033169_rfs <- run_median_cox(
  surv_file = surv_file,
  legend_title = "PXD033169 (RFS)",
  pdf_file = "PXD033169_RFS.pdf",
  csv_file = "PXD033169_RFS_median_group.csv",
  palette = c("#798A76", "#A67D7D"),
  xlab = "Time"
)

############################################################
# 6. PXD010372 cohort: RFS
############################################################

survival_data <- read.table(
  "D:/Protein-Recurrence/data/Cell/survival.txt",
  header = TRUE,
  sep = "\t"
)[, c(1, 4, 3)]

names(survival_data) <- c("ProtienID", "OS", "OS.time")
survival_data <- na.omit(survival_data)

expr <- read.table(
  "D:/Protein-Recurrence/data/Cell/expr.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)

expr[expr == "NaN"] <- 0

# Average measurements with the same gene name.
expr <- aggregate(
  expr[, 2:27],
  by = list(expr$`Gene names`),
  FUN = mean
)

rownames(expr) <- expr$Group.1
expr <- expr[, -1, drop = FALSE]

check_features(features, rownames(expr), "PXD010372 expression data")

Cell_Feature <- as.data.frame(
  t(expr[features, , drop = FALSE]),
  check.names = FALSE
)

Cell_Feature$ProtienID <- rownames(Cell_Feature)

surv_file <- merge(
  survival_data,
  Cell_Feature,
  by = "ProtienID",
  all = FALSE
)

# Preserve the original cohort-specific scaling.
surv_file[, -c(1:3)] <- scale(surv_file[, -c(1:3)])

# Divide by 30 only if the original time unit is days.
surv_file$OS.time <- surv_file$OS.time / 30

pxd010372_rfs <- run_median_cox(
  surv_file = surv_file,
  legend_title = "PXD010372 (RFS)",
  pdf_file = "PXD010372_RFS.pdf",
  csv_file = "PXD010372_RFS_median_group.csv",
  palette = c("#798A76", "#A67D7D"),
  xlab = "Time (months)"
)

############################################################
# 7. PXD010372 cohort: OS
############################################################

survival_data <- read.table(
  "D:/Protein-Recurrence/data/Cell/survival.txt",
  header = TRUE,
  sep = "\t"
)[, c(1, 6, 5)]

names(survival_data) <- c("ProtienID", "OS", "OS.time")
survival_data <- na.omit(survival_data)

surv_file <- merge(
  survival_data,
  Cell_Feature,
  by = "ProtienID",
  all = FALSE
)

# Preserve the original cohort-specific scaling.
surv_file[, -c(1:3)] <- scale(surv_file[, -c(1:3)])

# Divide by 30 only if the original time unit is days.
surv_file$OS.time <- surv_file$OS.time / 30

pxd010372_os <- run_median_cox(
  surv_file = surv_file,
  legend_title = "PXD010372 (OS)",
  pdf_file = "PXD010372_OS.pdf",
  csv_file = "PXD010372_OS_median_group.csv",
  palette = c("#83939E", "#C2A992"),
  xlab = "Time (months)"
)

############################################################
# Optional: inspect median cutoffs
############################################################

median_cutoffs <- data.frame(
  cohort_endpoint = c(
    "Self_RFS",
    "Self_OS",
    "CPTAC_RFS",
    "CPTAC_OS",
    "PXD033169_RFS",
    "PXD010372_RFS",
    "PXD010372_OS"
  ),
  median_cutoff = c(
    self_rfs$cutoff,
    self_os$cutoff,
    cptac_rfs$cutoff,
    cptac_os$cutoff,
    pxd033169_rfs$cutoff,
    pxd010372_rfs$cutoff,
    pxd010372_os$cutoff
  )
)

print(median_cutoffs)

write.csv(
  median_cutoffs,
  "median_cutoffs.csv",
  row.names = FALSE
)