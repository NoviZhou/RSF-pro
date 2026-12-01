############################################################
# Train a multivariable Cox model in the Shengjing RFS cohort
# and apply the fixed model to other cohorts and endpoints.
############################################################

library(survival)
library(survminer)

############################################################
# 1. Paths and output directory
############################################################

output_dir <- "D:/Protein-Recurrence/4.ML/fixed_cox_results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

protein_file <- "D:/Protein-Recurrence/data/protein_expr.csv"

clinical_file <- "D:/蛋白质组/protein/clinic_OS_RFS.txt"

feature_file <- "D:/Protein-Recurrence/4.ML/Lasso+RSF.csv"

cptac_survival_file <-
  "D:/Protein-Recurrence/data/CPTAC/survival.txt"

cptac_expression_file <-
  "D:/Protein-Recurrence/data/CPTAC/expr.txt"

cell_survival_file <-
  "D:/Protein-Recurrence/data/Cell/survival.txt"

cell_expression_file <-
  "D:/Protein-Recurrence/data/Cell/expr.txt"

serum_survival_file <-
  "D:/Protein-Recurrence/data/High-Grade Serous Ovarian Cancer+RFS/survival.txt"

serum_expression_file <-
  "D:/Protein-Recurrence/data/High-Grade Serous Ovarian Cancer+RFS/expr.txt"

############################################################
# 2. Read the selected protein list
############################################################

feature <- read.csv(
  feature_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# The first column must contain the selected protein names.
features <- trimws(as.character(feature[[1]]))

if (length(features) == 0 ||
    anyNA(features) ||
    any(features == "") ||
    anyDuplicated(features)) {
  stop("Check the first column of the feature file.")
}

message("Number of selected proteins: ", length(features))
print(features)

############################################################
# 3. Helper functions
############################################################

# Read a numeric expression matrix:
# rows = proteins, columns = samples.
read_expression_matrix <- function(file) {
  expr <- read.table(
    file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    row.names = 1
  )

  expr
}

# Match the exact training proteins and merge with survival data.
# No cohort-specific scaling or missing-protein substitution.
prepare_cohort <- function(
  survival_data,
  expression,
  features,
  cohort_name
) {
  if (!all(c("ProtienID", "event", "time") %in%
           names(survival_data))) {
    stop(cohort_name, ": survival columns are not correctly named.")
  }

  if (anyDuplicated(rownames(expression))) {
    stop(cohort_name, ": duplicated protein names in expression data.")
  }

  if (anyDuplicated(colnames(expression))) {
    stop(cohort_name, ": duplicated sample IDs in expression data.")
  }

  missing_features <- setdiff(features, rownames(expression))

  if (length(missing_features) > 0) {
    stop(
      cohort_name,
      ": cannot apply the fixed model. Missing proteins: ",
      paste(missing_features, collapse = ", ")
    )
  }

  expression <- expression[features, , drop = FALSE]

  # Convert expression values to numeric.
  expression <- as.data.frame(
    lapply(
      expression,
      function(x) suppressWarnings(as.numeric(as.character(x)))
    ),
    check.names = FALSE
  )

  rownames(expression) <- features

  # Internal variable names avoid problems with special characters
  # in protein names. Their order always follows 'features'.
  expression_t <- as.data.frame(
    t(as.matrix(expression)),
    check.names = FALSE
  )

  colnames(expression_t) <- paste0("protein_", seq_along(features))
  expression_t$ProtienID <- rownames(expression_t)

  survival_data$ProtienID <- as.character(survival_data$ProtienID)

  if (anyNA(survival_data$ProtienID) ||
      anyDuplicated(survival_data$ProtienID)) {
    stop(cohort_name, ": missing or duplicated clinical sample IDs.")
  }

  dat <- merge(
    survival_data,
    expression_t,
    by = "ProtienID",
    all = FALSE
  )

  if (nrow(dat) == 0) {
    stop(cohort_name, ": no matching sample IDs.")
  }

  dat$event <- suppressWarnings(as.numeric(as.character(dat$event)))
  dat$time <- suppressWarnings(as.numeric(as.character(dat$time)))

  protein_cols <- paste0("protein_", seq_along(features))

  valid <- is.finite(dat$event) &
    is.finite(dat$time) &
    apply(
      is.finite(as.matrix(dat[, protein_cols, drop = FALSE])),
      1,
      all
    )

  if (any(!valid)) {
    message(
      cohort_name, ": removing ", sum(!valid),
      " samples with missing or non-finite values."
    )
  }

  dat <- dat[valid, , drop = FALSE]

  if (nrow(dat) == 0) {
    stop(cohort_name, ": no complete samples remain.")
  }

  if (!all(dat$event %in% c(0, 1))) {
    stop(cohort_name, ": event must be coded 0 or 1.")
  }

  if (any(dat$time < 0)) {
    stop(cohort_name, ": negative follow-up times detected.")
  }

  dat
}

# Calculate scores with the fixed training model, then plot KM curves.
evaluate_fixed_model <- function(
  dat,
  model,
  cutoff,
  cohort_name,
  file_prefix,
  palette,
  xlab = "Time"
) {
  # reference = "zero" gives the uncentered linear predictor,
  # consistently in training and other cohorts.
  dat$protein_risk_score <- as.numeric(
    predict(
      model,
      newdata = dat,
      type = "lp",
      reference = "zero"
    )
  )

  if (any(!is.finite(dat$protein_risk_score))) {
    stop(cohort_name, ": non-finite risk scores.")
  }

  dat$group <- factor(
    ifelse(dat$protein_risk_score <= cutoff, "low", "high"),
    levels = c("low", "high")
  )

  message("\n", cohort_name)
  message("Patients: ", nrow(dat))
  message("Events: ", sum(dat$event == 1))
  message("Fixed training median: ", cutoff)
  print(table(dat$group))

  export_data <- dat[
    ,
    c("ProtienID", "event", "time", "protein_risk_score", "group"),
    drop = FALSE
  ]

  write.csv(
    export_data,
    file.path(output_dir, paste0(file_prefix, "_scores.csv")),
    row.names = FALSE
  )

  group_counts <- table(dat$group)

  if (any(group_counts == 0)) {
    warning(
      cohort_name,
      ": the fixed cutoff produced an empty group; ",
      "scores were saved, but no KM plot was generated."
    )

    return(invisible(list(data = export_data, plot = NULL)))
  }

  if (sum(dat$event == 1) == 0) {
    warning(
      cohort_name,
      ": no events; scores were saved, but no KM plot was generated."
    )

    return(invisible(list(data = export_data, plot = NULL)))
  }

  fit <- survfit(Surv(time, event) ~ group, data = dat)

  logrank <- survdiff(Surv(time, event) ~ group, data = dat)

  p_value <- pchisq(
    logrank$chisq,
    df = length(logrank$n) - 1,
    lower.tail = FALSE
  )

  p_text <- if (is.na(p_value)) {
    "Log-rank p = NA"
  } else if (p_value < 0.001) {
    "Log-rank p < 0.001"
  } else {
    sprintf("Log-rank p = %.3f", p_value)
  }

  # Group HR is estimated by a univariable Cox model.
  # This does not refit or change the protein scoring model.
  group_cox <- tryCatch(
    coxph(Surv(time, event) ~ group, data = dat),
    error = function(e) NULL
  )

  hr_text <- "HR and 95% CI: not estimable"

  if (!is.null(group_cox)) {
    group_summary <- summary(group_cox)
    estimate <- group_summary$conf.int[1, ]

    if (all(is.finite(estimate[c("exp(coef)", "lower .95", "upper .95")])) &&
        all(estimate[c("exp(coef)", "lower .95", "upper .95")] > 0)) {
      hr_text <- sprintf(
        "HR = %.2f\n95%% CI: %.2f - %.2f",
        estimate["exp(coef)"],
        estimate["lower .95"],
        estimate["upper .95"]
      )
    }
  }

  p <- ggsurvplot(
    fit,
    data = dat,
    palette = palette,
    conf.int = FALSE,
    surv.median.line = "hv",
    legend.title = cohort_name,
    legend.labs = c("Low-risk", "High-risk"),
    font.legend = 12,
    pval = paste(p_text, hr_text, sep = "\n"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    xlab = xlab,
    ylab = "Survival probability"
  )

  pdf(
    file.path(output_dir, paste0(file_prefix, "_KM.pdf")),
    width = 6,
    height = 7,
    onefile = FALSE
  )

  tryCatch(print(p), finally = dev.off())

  invisible(list(
    data = export_data,
    km_fit = fit,
    group_cox = group_cox,
    plot = p
  ))
}

# Continue with the remaining cohorts if one cohort cannot be scored.
safe_run <- function(cohort_name, code) {
  tryCatch(
    force(code),
    error = function(e) {
      message("\nSkipped ", cohort_name, ": ", conditionMessage(e))
      NULL
    }
  )
}

############################################################
# 4. Training data: Shengjing RFS
############################################################

mat <- read.csv(
  protein_file,
  row.names = 1,
  check.names = FALSE
)

clinical <- read.table(
  clinical_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)

# Original code: selected columns 1, 9 and 11.
# Confirm that they correspond to ID, RFS event and RFS time.
self_rfs_clinical <- clinical[
  clinical$Type %in% c("serous", "endometr", "clear"),
  c(1, 9, 11),
  drop = FALSE
]

names(self_rfs_clinical) <- c("ProtienID", "event", "time")

# Preserve original conversion. Apply only when source time is in days.
self_rfs_clinical$time <-
  as.numeric(as.character(self_rfs_clinical$time)) / 30

train_data <- prepare_cohort(
  survival_data = self_rfs_clinical,
  expression = mat,
  features = features,
  cohort_name = "Self RFS training cohort"
)

if (sum(train_data$event == 1) == 0) {
  stop("No RFS events in the training cohort.")
}

protein_cols <- paste0("protein_", seq_along(features))

# Fit the multivariable Cox model once.
train_formula <- reformulate(
  protein_cols,
  response = "Surv(time, event)"
)

train_cox <- coxph(
  train_formula,
  data = train_data,
  x = TRUE,
  model = TRUE
)

train_coef <- coef(train_cox)

if (any(!is.finite(train_coef))) {
  stop(
    "Training model has non-estimable coefficients. ",
    "Check collinearity, constant proteins and event counts."
  )
}

print(summary(train_cox))

# Fixed training cutoff.
train_data$protein_risk_score <- as.numeric(
  predict(
    train_cox,
    newdata = train_data,
    type = "lp",
    reference = "zero"
  )
)

train_cutoff <- median(train_data$protein_risk_score)

message("\nTraining median risk-score cutoff: ", train_cutoff)

# Save a readable coefficient table.
coefficient_table <- data.frame(
  protein = features,
  internal_variable = protein_cols,
  coefficient = unname(train_coef[protein_cols])
)

write.csv(
  coefficient_table,
  file.path(output_dir, "training_cox_coefficients.csv"),
  row.names = FALSE
)

# Save the fixed model and cutoff.
# The fitted object may contain patient-level training data.
saveRDS(
  list(
    model = train_cox,
    features = features,
    internal_variables = protein_cols,
    cutoff = train_cutoff
  ),
  file.path(output_dir, "fixed_training_cox_model.rds")
)

############################################################
# 5. Evaluate in the training cohort
############################################################

self_rfs_result <- evaluate_fixed_model(
  dat = train_data,
  model = train_cox,
  cutoff = train_cutoff,
  cohort_name = "Self (RFS)",
  file_prefix = "Self_RFS_training",
  palette = c("#798A76", "#A67D7D"),
  xlab = "Time (months)"
)

############################################################
# 6. Apply the same RFS model to self OS
############################################################

self_os_result <- safe_run("Self OS", {
  # Original code: selected columns 1, 4 and 5.
  # Confirm that they correspond to ID, OS event and OS time.
  self_os_clinical <- clinical[
    clinical$Type %in% c("serous", "endometr", "clear"),
    c(1, 4, 5),
    drop = FALSE
  ]

  names(self_os_clinical) <- c("ProtienID", "event", "time")

  # Preserve original conversion; confirm source unit is days.
  self_os_clinical$time <-
    as.numeric(as.character(self_os_clinical$time)) / 30

  self_os_data <- prepare_cohort(
    survival_data = self_os_clinical,
    expression = mat,
    features = features,
    cohort_name = "Self OS"
  )

  evaluate_fixed_model(
    dat = self_os_data,
    model = train_cox,
    cutoff = train_cutoff,
    cohort_name = "Self (OS)",
    file_prefix = "Self_OS_fixed_RFS_model",
    palette = c("#83939E", "#C2A992"),
    xlab = "Time (months)"
  )
})

############################################################
# 7. CPTAC expression data
############################################################

cptac_expr <- safe_run("CPTAC expression", {
  read_expression_matrix(cptac_expression_file)
})

cptac_clinical <- safe_run("CPTAC clinical data", {
  read.table(
    cptac_survival_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE
  )
})

############################################################
# 8. CPTAC RFS / DFS
############################################################

cptac_rfs_result <- safe_run("CPTAC RFS/DFS", {
  if (is.null(cptac_expr) || is.null(cptac_clinical)) {
    stop("CPTAC input data unavailable.")
  }

  # Original code: ID, event and time from columns 1, 6 and 5.
  # Verify whether the endpoint is RFS or DFS in the source data.
  cptac_rfs_clinical <- cptac_clinical[
    ,
    c(1, 6, 5),
    drop = FALSE
  ]

  names(cptac_rfs_clinical) <- c("ProtienID", "event", "time")

  cptac_rfs_data <- prepare_cohort(
    survival_data = cptac_rfs_clinical,
    expression = cptac_expr,
    features = features,
    cohort_name = "CPTAC RFS/DFS"
  )

  evaluate_fixed_model(
    dat = cptac_rfs_data,
    model = train_cox,
    cutoff = train_cutoff,
    cohort_name = "CPTAC (RFS/DFS)",
    file_prefix = "CPTAC_RFS_DFS_fixed_model",
    palette = c("#798A76", "#A67D7D"),
    xlab = "Time"
  )
})

############################################################
# 9. CPTAC OS
############################################################

cptac_os_result <- safe_run("CPTAC OS", {
  if (is.null(cptac_expr) || is.null(cptac_clinical)) {
    stop("CPTAC input data unavailable.")
  }

  # Original code: ID, event and time from columns 1, 9 and 8.
  cptac_os_clinical <- cptac_clinical[
    ,
    c(1, 9, 8),
    drop = FALSE
  ]

  names(cptac_os_clinical) <- c("ProtienID", "event", "time")

  cptac_os_data <- prepare_cohort(
    survival_data = cptac_os_clinical,
    expression = cptac_expr,
    features = features,
    cohort_name = "CPTAC OS"
  )

  evaluate_fixed_model(
    dat = cptac_os_data,
    model = train_cox,
    cutoff = train_cutoff,
    cohort_name = "CPTAC (OS)",
    file_prefix = "CPTAC_OS_fixed_model",
    palette = c("#83939E", "#C2A992"),
    xlab = "Time"
  )
})

############################################################
# 10. PXD033169 serum cohort: RFS
############################################################

serum_rfs_result <- safe_run("PXD033169 RFS", {
  serum_clinical <- read.table(
    serum_survival_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE
  )[, c(1, 5, 4), drop = FALSE]

  names(serum_clinical) <- c("ProtienID", "event", "time")

  serum_expr <- read_expression_matrix(serum_expression_file)

  # All training proteins must be present.
  # Do not remove the eighth protein or refit a reduced model.
  serum_data <- prepare_cohort(
    survival_data = serum_clinical,
    expression = serum_expr,
    features = features,
    cohort_name = "PXD033169 RFS"
  )

  evaluate_fixed_model(
    dat = serum_data,
    model = train_cox,
    cutoff = train_cutoff,
    cohort_name = "PXD033169 (RFS)",
    file_prefix = "PXD033169_RFS_fixed_model",
    palette = c("#798A76", "#A67D7D"),
    xlab = "Time"
  )
})

############################################################
# 11. PXD010372 expression data
############################################################

cell_expr <- safe_run("PXD010372 expression", {
  expr <- read.table(
    cell_expression_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE
  )

  if (!"Gene names" %in% names(expr) || ncol(expr) < 27) {
    stop("Check the gene-name column and expression columns 2:27.")
  }

  # Preserve the original choice of columns 2:27.
  expression_values <- as.data.frame(
    lapply(
      expr[, 2:27, drop = FALSE],
      function(x) suppressWarnings(as.numeric(as.character(x)))
    ),
    check.names = FALSE
  )

  # Average measurements for the same gene.
  aggregated <- aggregate(
    expression_values,
    by = list(Gene = expr$`Gene names`),
    FUN = mean
  )

  rownames(aggregated) <- aggregated$Gene
  aggregated <- aggregated[, -1, drop = FALSE]

  aggregated
})

cell_clinical <- safe_run("PXD010372 clinical data", {
  read.table(
    cell_survival_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE
  )
})

############################################################
# 12. PXD010372 RFS / DFS
############################################################

cell_rfs_result <- safe_run("PXD010372 RFS/DFS", {
  if (is.null(cell_expr) || is.null(cell_clinical)) {
    stop("PXD010372 input data unavailable.")
  }

  # Original code: ID, event and time from columns 1, 4 and 3.
  cell_rfs_clinical <- cell_clinical[
    ,
    c(1, 4, 3),
    drop = FALSE
  ]

  names(cell_rfs_clinical) <- c("ProtienID", "event", "time")

  # Preserve original conversion; confirm source unit is days.
  cell_rfs_clinical$time <-
    as.numeric(as.character(cell_rfs_clinical$time)) / 30

  cell_rfs_data <- prepare_cohort(
    survival_data = cell_rfs_clinical,
    expression = cell_expr,
    features = features,
    cohort_name = "PXD010372 RFS/DFS"
  )

  evaluate_fixed_model(
    dat = cell_rfs_data,
    model = train_cox,
    cutoff = train_cutoff,
    cohort_name = "PXD010372 (RFS/DFS)",
    file_prefix = "PXD010372_RFS_DFS_fixed_model",
    palette = c("#798A76", "#A67D7D"),
    xlab = "Time (months)"
  )
})

############################################################
# 13. PXD010372 OS
############################################################

cell_os_result <- safe_run("PXD010372 OS", {
  if (is.null(cell_expr) || is.null(cell_clinical)) {
    stop("PXD010372 input data unavailable.")
  }

  # Original code: ID, event and time from columns 1, 6 and 5.
  cell_os_clinical <- cell_clinical[
    ,
    c(1, 6, 5),
    drop = FALSE
  ]

  names(cell_os_clinical) <- c("ProtienID", "event", "time")

  # Preserve original conversion; confirm source unit is days.
  cell_os_clinical$time <-
    as.numeric(as.character(cell_os_clinical$time)) / 30

  cell_os_data <- prepare_cohort(
    survival_data = cell_os_clinical,
    expression = cell_expr,
    features = features,
    cohort_name = "PXD010372 OS"
  )

  evaluate_fixed_model(
    dat = cell_os_data,
    model = train_cox,
    cutoff = train_cutoff,
    cohort_name = "PXD010372 (OS)",
    file_prefix = "PXD010372_OS_fixed_model",
    palette = c("#83939E", "#C2A992"),
    xlab = "Time (months)"
  )
})
