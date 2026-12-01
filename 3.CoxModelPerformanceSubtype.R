mat<-read.csv("H:/Protein-Recurrence/data/protein_expr.csv",row.names = 1)
feature<-read.csv("H:/Protein_MachineL/3.ML/Lasso+RSF.csv")
sample<-read.table("H:/Protein-Recurrence/survival202112.txt",sep="\t",header=T)
sample<-sample[-209,]
library(survival)
library(timeROC)
if (!requireNamespace("timeROC", quietly = TRUE)) {
  install.packages("timeROC")
}

## 前提：时间单位为天；1=复发，0=删失
years <- c(1, 3, 5)
times <- years * 365.25

## ---------- 1. 整理数据 ----------
clin <- as.data.frame(sample, stringsAsFactors = FALSE)
required <- c("samp_id", "Type", "recurrance", "OS.recurrance")

if (!all(required %in% names(clin))) {
  stop("sample缺少必要字段。")
}

clin$samp_id <- trimws(as.character(clin$samp_id))
clin$Type <- tolower(trimws(as.character(clin$Type)))
clin$time <- suppressWarnings(
  as.numeric(as.character(clin$OS.recurrance))
)
clin$event <- suppressWarnings(
  as.numeric(as.character(clin$recurrance))
)

expr <- as.matrix(mat)
if (!is.numeric(expr) ||
    is.null(rownames(expr)) ||
    is.null(colnames(expr))) {
  stop("mat必须是带蛋白行名和样本列名的数值矩阵。")
}

rownames(expr) <- trimws(rownames(expr))
colnames(expr) <- trimws(colnames(expr))

if (anyDuplicated(clin$samp_id) ||
    anyDuplicated(colnames(expr)) ||
    anyDuplicated(rownames(expr))) {
  stop("样本ID或蛋白名称存在重复，请先处理。")
}

genes <- unique(trimws(as.character(feature[[1]])))
genes <- genes[!is.na(genes) & nzchar(genes)]
if (!length(genes)) stop("feature为空。")

missing_genes <- setdiff(genes, rownames(expr))
if (length(missing_genes)) {
  stop("mat缺少蛋白：", paste(missing_genes, collapse = ", "))
}

## 精确匹配样本，并去除无效生存记录
keep <- clin$samp_id %in% colnames(expr) &
  is.finite(clin$time) & clin$time > 0 &
  !is.na(clin$event) & clin$event %in% c(0, 1)

dat <- clin[keep, , drop = FALSE]
if (!nrow(dat)) stop("没有有效匹配样本。")

X <- t(expr[genes, dat$samp_id, drop = FALSE])
stopifnot(identical(rownames(X), dat$samp_id))

## 去除任一入模蛋白表达缺失/非有限的样本
complete <- rowSums(!is.finite(X)) == 0
dat <- dat[complete, , drop = FALSE]
X <- X[complete, , drop = FALSE]

if (!nrow(dat)) stop("没有表达完整的样本。")

vars <- paste0("protein_", seq_along(genes))
colnames(X) <- vars
dat <- cbind(dat, as.data.frame(X))

constant <- vapply(
  dat[, vars, drop = FALSE],
  function(z) length(unique(z)) < 2,
  logical(1)
)
if (any(constant)) {
  stop("无变异蛋白：", paste(genes[constant], collapse = ", "))
}

message("样本数：", nrow(dat),
        "；事件数：", sum(dat$event),
        "；入模蛋白数：", length(genes))

if (sum(dat$event) <= length(genes)) {
  stop("事件数不超过蛋白数，不宜强行拟合此普通多因素Cox模型。")
}
if (sum(dat$event) / length(genes) < 10) {
  warning("事件数相对入模蛋白数较少，存在过拟合风险。")
}

## ---------- 2. 全队列拟合一次多因素Cox ----------
formula_cox <- reformulate(
  vars, response = "Surv(time, event)"
)

fit_warnings <- character()

cox_fit <- withCallingHandlers(
  coxph(
    formula_cox,
    data = dat,
    ties = "efron",
    x = TRUE,
    y = TRUE,
    singular.ok = FALSE
  ),
  warning = function(w) {
    fit_warnings <<- c(fit_warnings, conditionMessage(w))
  }
)

if (any(!is.finite(coef(cox_fit))) ||
    any(grepl("infinite|converg|iterations",
              fit_warnings, ignore.case = TRUE))) {
  stop("Cox拟合可能不稳定或未收敛，请先检查模型。")
}

## 高LP表示高复发风险；各亚组不重新拟合
dat$Cox_LP <- as.numeric(
  predict(cox_fit, newdata = dat,
          type = "lp", reference = "zero")
)

## 多因素Cox结果保留在内存，不导出
s <- summary(cox_fit)
cox_result <- data.frame(
  Feature = genes,
  Coefficient = as.numeric(coef(cox_fit)),
  HR = s$conf.int[, "exp(coef)"],
  CI_lower = s$conf.int[, "lower .95"],
  CI_upper = s$conf.int[, "upper .95"],
  P_value = s$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)

## ---------- 3. 全队列和各亚型计算时间依赖AUC ----------
types <- sort(unique(
  dat$Type[!is.na(dat$Type) & nzchar(dat$Type)]
))

groups <- c(
  list(Overall = seq_len(nrow(dat))),
  setNames(lapply(types, function(z) which(dat$Type == z)), types)
)

calc_auc <- function(group, idx) {
  d <- dat[idx, , drop = FALSE]
  
  cases <- vapply(times, function(t) {
    sum(d$time <= t & d$event == 1)
  }, integer(1))
  
  controls <- vapply(times, function(t) {
    sum(d$time > t)
  }, integer(1))
  
  res <- data.frame(
    Subtype = group,
    N = nrow(d),
    Events = sum(d$event),
    Year = years,
    Cases_by_time = cases,
    Controls_after_time = controls,
    AUC = NA_real_,
    CI_lower = NA_real_,
    CI_upper = NA_real_,
    Status = "Not estimable"
  )
  
  eligible <- cases > 0 & controls > 0
  if (!any(eligible) || length(unique(d$Cox_LP)) < 2) {
    return(res)
  }
  
  run_roc <- function(iid) {
    timeROC::timeROC(
      T = d$time,
      delta = d$event,
      marker = d$Cox_LP,
      cause = 1,
      weighting = "marginal",
      times = times[eligible],
      iid = iid
    )
  }
  
  roc <- tryCatch(run_roc(TRUE), error = function(e) e)
  if (inherits(roc, "error")) {
    roc <- tryCatch(run_roc(FALSE), error = function(e) e)
  }
  
  if (inherits(roc, "error")) {
    res$Status[eligible] <- paste(
      "Failed:", conditionMessage(roc)
    )
    return(res)
  }
  
  ## 按时间匹配，兼容timeROC自动添加0时间点
  pos <- match(times[eligible], roc$times)
  res$AUC[eligible] <- as.numeric(roc$AUC[pos])
  
  ## 点态近似95%CI，不包含模型开发的不确定性
  if (!is.null(roc$inference$vect_sd_1)) {
    se <- as.numeric(roc$inference$vect_sd_1[pos])
    a <- res$AUC[eligible]
    res$CI_lower[eligible] <- pmax(0, a - qnorm(0.975) * se)
    res$CI_upper[eligible] <- pmin(1, a + qnorm(0.975) * se)
  }
  
  for (j in which(eligible)) {
    res$Status[j] <- if (!is.finite(res$AUC[j])) {
      "Not estimable"
    } else if (!is.finite(res$CI_lower[j]) ||
               !is.finite(res$CI_upper[j])) {
      "AUC estimated; CI unavailable"
    } else {
      "OK"
    }
    
    ## 仅作稀疏数据提醒，并非通用有效性阈值
    if (cases[j] < 5 || controls[j] < 5) {
      res$Status[j] <- paste(
        res$Status[j], "Sparse cases/controls",
        sep = "; "
      )
    }
  }
  
  res
}

## 详细结果保留在内存
auc_long <- do.call(
  rbind,
  lapply(names(groups), function(g) {
    calc_auc(g, groups[[g]])
  })
)
rownames(auc_long) <- NULL

auc_long$AUC_95CI <- ifelse(
  !is.finite(auc_long$AUC),
  "Not estimable",
  ifelse(
    is.finite(auc_long$CI_lower) &
      is.finite(auc_long$CI_upper),
    sprintf("%.3f (%.3f–%.3f)",
            auc_long$AUC,
            auc_long$CI_lower,
            auc_long$CI_upper),
    sprintf("%.3f (CI unavailable)", auc_long$AUC)
  )
)

## 最终汇总表，同时保留各时间点计算状态
auc_summary <- reshape(
  auc_long[, c("Subtype", "N", "Events",
               "Year", "AUC_95CI", "Status")],
  idvar = c("Subtype", "N", "Events"),
  timevar = "Year",
  direction = "wide"
)

names(auc_summary) <- sub(
  "^AUC_95CI\\.([135])$", "AUC_\\1year_95CI",
  names(auc_summary)
)
names(auc_summary) <- sub(
  "^Status\\.([135])$", "Status_\\1year",
  names(auc_summary)
)
rownames(auc_summary) <- NULL

## ---------- 4. 仅导出最终汇总表 ----------
print(auc_summary)
library(timeROC)

out_dir <- "H:/Protein_MachineL/3.ML/TimeROC_by_histology"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

for (type in c("clear", "endometr", "serous")) {
  
  d <- dat[which(dat$Type == type), ]
  
  roc <- timeROC(
    T = d$time,
    delta = d$event,
    marker = d$Cox_LP,
    cause = 1,
    weighting = "marginal",
    times = c(1, 3, 5) * 365.25,
    ROC = TRUE,
    iid = FALSE
  )
  
  pdf(
    file = file.path(out_dir, paste0("ROC_", type, ".pdf")),
    width = 6,
    height = 6
  )
  
  plot(
    roc, time = 365.25,
    col = "#5D8282", lwd = 2,
    title = FALSE
  )
  
  plot(
    roc, time = 3 * 365.25,
    col = "#D98571", lwd = 2,
    add = TRUE
  )
  
  plot(
    roc, time = 5 * 365.25,
    col = "#E4AF63", lwd = 2,
    add = TRUE
  )
  
  title(main = paste0(type, ": time-dependent ROC"))
  abline(0, 1, lty = 2, col = "grey60")
  
  pos <- match(c(1, 3, 5) * 365.25, roc$times)
  
  legend(
    "bottomright",
    legend = paste0(
      c(1, 3, 5), "-year AUC = ",
      sprintf("%.3f", roc$AUC[pos])
    ),
    col = c( "#5D8282", "#D98571", "#E4AF63"),
    lwd = 2,
    bty = "n"
  )
  
  dev.off()
}
## ==========================================================
## 接在原代码第2部分之后运行
## 需要已存在：dat、cox_fit、formula_cox
##
## dat需包含：Type、time、event及模型所需的蛋白变量
## time单位：天；event：1=事件，0=删失
## 适用于无竞争风险、普通未加权Cox模型
##
## 固定模型评价：全队列及各亚型，不在亚型内重新拟合
## 内部验证：仅全队列，重复固定蛋白名单后的Cox拟合
## 不包含此前Lasso/RSF特征筛选
## ==========================================================

library(survival)
library(timeROC)

years <- c(1, 3, 5)
times <- years * 365.25

set.seed(20261119)

# 测试运行时可先改为50；正式分析再恢复
B_ci <- 1000L
B_internal <- 500L

out_dir <- "H:/Protein_MachineL/3.ML/TimeROC_by_histology"
csv_dir <- file.path(out_dir, "CSV_results")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

## ==========================================================
## 0. 基本检查
## ==========================================================

stopifnot(
  all(c("Type", "time", "event") %in% names(dat)),
  nrow(dat) > 1L,
  is.numeric(dat$time),
  all(is.finite(dat$time)),
  all(dat$time >= 0),
  !anyNA(dat$event),
  all(dat$event %in% c(0, 1))
)

# 本代码假定每行是一位独立患者
# 若同一患者有多行记录，需要改用患者级/聚类bootstrap
dat$Type <- as.character(dat$Type)

## ==========================================================
## 1. 通用计算方法
## ==========================================================

# Cox模型指定时间点的绝对事件概率
predict_risk <- function(fit, newdata, horizon) {
  bh <- survival::basehaz(fit, centered = TRUE)
  
  # 不强行外推到训练随访范围之外
  if (!nrow(bh) || max(bh$time) < horizon) {
    return(rep(NA_real_, nrow(newdata)))
  }
  
  k <- which(bh$time <= horizon)
  H0 <- if (length(k)) bh$hazard[max(k)] else 0
  
  # centered=TRUE与reference="sample"配套使用
  lp <- as.numeric(
    predict(
      fit, newdata = newdata,
      type = "lp", reference = "sample"
    )
  )
  
  p <- if (H0 == 0) {
    rep(0, length(lp))
  } else {
    -expm1(-H0 * exp(lp))
  }
  
  p[!is.finite(p)] <- NA_real_
  pmin(1, pmax(0, p))
}

# 删失生存函数G(u)
censor_survival <- function(d, x, left = FALSE) {
  sf <- survival::survfit(
    survival::Surv(time, 1 - event) ~ 1,
    data = d
  )
  
  vapply(x, function(u) {
    k <- if (left) {
      which(sf$time < u)
    } else {
      which(sf$time <= u)
    }
    
    if (!length(k)) {
      1
    } else {
      as.numeric(sf$surv[max(k)])
    }
  }, numeric(1))
}

# IPCW Brier：p为事件概率
brier_ipcw <- function(d, p, horizon) {
  if (length(p) != nrow(d) ||
      any(!is.finite(p))) {
    return(NA_real_)
  }
  
  cases <- d$event == 1 & d$time <= horizon
  controls <- d$time > horizon
  
  # 保守要求：评价时间点之后仍有随访支持
  if (!any(controls)) return(NA_real_)
  
  g_event <- censor_survival(
    d, d$time[cases], left = TRUE
  )
  g_t <- censor_survival(d, horizon)
  
  if ((length(g_event) &&
       any(!is.finite(g_event) | g_event <= 1e-8)) ||
      !is.finite(g_t) || g_t <= 1e-8) {
    return(NA_real_)
  }
  
  contribution <- numeric(nrow(d))
  contribution[cases] <-
    (1 - p[cases])^2 / g_event
  contribution[controls] <-
    p[controls]^2 / g_t
  
  # 时间点前删失患者的直接贡献为0，由IPCW处理
  mean(contribution)
}

# 指定时间点的timeAUC
auc_at <- function(d, marker, horizon, iid = FALSE) {
  empty <- list(
    AUC = NA_real_, SE = NA_real_, ROC = NULL
  )
  
  cases <- sum(d$event == 1 & d$time <= horizon)
  controls <- sum(d$time > horizon)
  
  if (length(marker) != nrow(d) ||
      cases == 0 || controls == 0 ||
      any(!is.finite(marker)) ||
      length(unique(marker)) < 2) {
    return(empty)
  }
  
  obj <- tryCatch(
    timeROC::timeROC(
      T = d$time,
      delta = d$event,
      marker = marker,
      cause = 1,
      weighting = "marginal",
      times = horizon,
      ROC = TRUE,
      iid = iid
    ),
    error = function(e) NULL
  )
  
  if (is.null(obj)) return(empty)
  
  pos <- match(horizon, obj$times)
  if (is.na(pos)) return(empty)
  
  se <- NA_real_
  if (iid && !is.null(obj$inference$vect_sd_1)) {
    se <- as.numeric(obj$inference$vect_sd_1[pos])
  }
  
  list(
    AUC = as.numeric(obj$AUC[pos]),
    SE = se,
    ROC = obj
  )
}

percentile_ci <- function(z) {
  z <- z[is.finite(z)]
  
  # 计算保护，不表示20次足以用于正式推断
  if (length(z) < 20L) {
    return(c(NA_real_, NA_real_))
  }
  
  as.numeric(quantile(z, c(0.025, 0.975)))
}

mean_valid <- function(z) {
  z <- z[is.finite(z)]
  if (!length(z)) NA_real_ else mean(z)
}

## ==========================================================
## 2. 固定当前模型，生成风险评分及1、3、5年概率
## ==========================================================

dat$Cox_LP <- as.numeric(
  predict(
    cox_fit, newdata = dat,
    type = "lp", reference = "zero"
  )
)

for (j in seq_along(years)) {
  risk_col <- paste0("Risk_", years[j], "year")
  surv_col <- paste0("Survival_", years[j], "year")
  
  dat[[risk_col]] <- predict_risk(
    cox_fit, dat, times[j]
  )
  dat[[surv_col]] <- 1 - dat[[risk_col]]
  
  if (any(!is.finite(dat[[risk_col]]))) {
    warning(
      years[j],
      "年预测概率存在NA：请检查模型或训练随访支持。"
    )
  }
}

## ==========================================================
## 3. 全队列及各亚型：固定评分bootstrap
##    同一次患者抽样同时评价1、3、5年
##    不重新拟合，不能校正模型开发过拟合
## ==========================================================

types <- sort(unique(
  dat$Type[!is.na(dat$Type) & nzchar(dat$Type)]
))

groups <- c(
  list(Overall = seq_len(nrow(dat))),
  setNames(
    lapply(types, function(z) which(dat$Type == z)),
    types
  )
)

group_results <- list()
bootstrap_results <- list()
roc_objects <- list()

for (g in names(groups)) {
  message("固定模型评价：", g)
  d <- dat[groups[[g]], , drop = FALSE]
  
  # bootstrap重复 × 时间点 × 指标
  boot <- array(
    NA_real_,
    dim = c(B_ci, length(years), 2L),
    dimnames = list(
      NULL, as.character(years), c("AUC", "Brier")
    )
  )
  
  if (nrow(d) >= 2L) {
    for (b in seq_len(B_ci)) {
      idx <- sample.int(
        nrow(d), nrow(d), replace = TRUE
      )
      db <- d[idx, , drop = FALSE]
      
      for (j in seq_along(years)) {
        risk_col <- paste0("Risk_", years[j], "year")
        
        boot[b, j, "AUC"] <- auc_at(
          db, db$Cox_LP, times[j]
        )$AUC
        
        boot[b, j, "Brier"] <- brier_ipcw(
          db, db[[risk_col]], times[j]
        )
      }
    }
  }
  
  bootstrap_results[[g]] <- boot
  roc_objects[[g]] <- list()
  rows <- list()
  
  for (j in seq_along(years)) {
    y <- years[j]
    t <- times[j]
    risk_col <- paste0("Risk_", y, "year")
    
    a <- auc_at(d, d$Cox_LP, t, iid = TRUE)
    
    # 若影响函数计算失败，尝试只计算AUC
    if (is.null(a$ROC)) {
      a <- auc_at(d, d$Cox_LP, t, iid = FALSE)
    }
    
    # 使用单元素list保留NULL时间点
    roc_objects[[g]][as.character(y)] <- list(a$ROC)
    
    if_ci <- c(NA_real_, NA_real_)
    if (is.finite(a$AUC) && is.finite(a$SE)) {
      if_ci <- pmin(
        1,
        pmax(
          0,
          a$AUC + c(-1, 1) * qnorm(0.975) * a$SE
        )
      )
    }
    
    auc_ci <- percentile_ci(boot[, j, "AUC"])
    brier_ci <- percentile_ci(boot[, j, "Brier"])
    
    cases <- sum(d$event == 1 & d$time <= t)
    controls <- sum(d$time > t)
    
    status <- if (!is.finite(a$AUC)) {
      "AUC not estimable"
    } else if (cases < 5 || controls < 5) {
      "Sparse cases/controls"
    } else {
      "OK"
    }
    
    rows[[j]] <- data.frame(
      Group = g,
      Year = y,
      N = nrow(d),
      Total_events = sum(d$event == 1),
      Events_by_time = cases,
      Followed_beyond_time = controls,
      Censored_by_time = sum(
        d$event == 0 & d$time <= t
      ),
      AUC = a$AUC,
      AUC_IF_CI_lower = if_ci[1],
      AUC_IF_CI_upper = if_ci[2],
      AUC_boot_CI_lower = auc_ci[1],
      AUC_boot_CI_upper = auc_ci[2],
      AUC_boot_valid = sum(
        is.finite(boot[, j, "AUC"])
      ),
      AUC_boot_failed = sum(
        !is.finite(boot[, j, "AUC"])
      ),
      Brier = brier_ipcw(d, d[[risk_col]], t),
      Brier_boot_CI_lower = brier_ci[1],
      Brier_boot_CI_upper = brier_ci[2],
      Brier_boot_valid = sum(
        is.finite(boot[, j, "Brier"])
      ),
      Brier_boot_failed = sum(
        !is.finite(boot[, j, "Brier"])
      ),
      Status = status,
      row.names = NULL
    )
  }
  
  group_results[[g]] <- do.call(rbind, rows)
}

metrics_all <- do.call(rbind, group_results)
rownames(metrics_all) <- NULL

metrics_1year <- subset(metrics_all, Year == 1)
metrics_3year <- subset(metrics_all, Year == 3)
metrics_5year <- subset(metrics_all, Year == 5)

print(metrics_all)

if (any(
  metrics_all$AUC_boot_failed > 0.2 * B_ci |
  metrics_all$Brier_boot_failed > 0.2 * B_ci
)) {
  warning(
    "部分分组/时间点超过20%的bootstrap无法估计。",
    "请检查失败次数及病例、对照和随访支持。"
  )
}

## ==========================================================
## 4. 每组一张PDF：叠加1、3、5年ROC
## ==========================================================

colors <- c("#5D8282", "#D98571", "#E4AF63")

for (g in names(groups)) {
  available <- which(vapply(
    seq_along(years),
    function(j) {
      obj <- roc_objects[[g]][[as.character(years[j])]]
      if (is.null(obj)) return(FALSE)
      
      pos <- match(times[j], obj$times)
      if (is.na(pos)) return(FALSE)
      
      is.finite(obj$AUC[pos])
    },
    logical(1)
  ))
  
  if (!length(available)) {
    message(g, "：AUC不可估计，跳过ROC PDF。")
    next
  }
  
  safe_name <- gsub("[^A-Za-z0-9_-]", "_", g)
  
  pdf(
    file.path(
      out_dir,
      paste0("ROC_1_3_5year_", safe_name, ".pdf")
    ),
    width = 6, height = 6
  )
  
  first <- TRUE
  labels <- character()
  
  for (j in available) {
    obj <- roc_objects[[g]][[as.character(years[j])]]
    
    if (first) {
      plot(
        obj, time = times[j],
        col = colors[j], lwd = 2,
        title = FALSE
      )
      first <- FALSE
    } else {
      plot(
        obj, time = times[j],
        col = colors[j], lwd = 2, add = TRUE
      )
    }
    
    rr <- metrics_all[
      metrics_all$Group == g &
        metrics_all$Year == years[j], ,
      drop = FALSE
    ]
    
    lab <- sprintf(
      "%d-year AUC = %.3f", years[j], rr$AUC
    )
    
    if (all(is.finite(c(
      rr$AUC_boot_CI_lower, rr$AUC_boot_CI_upper
    )))) {
      lab <- paste0(
        lab,
        sprintf(
          " (%.3f-%.3f)",
          rr$AUC_boot_CI_lower,
          rr$AUC_boot_CI_upper
        )
      )
    }
    
    labels <- c(labels, lab)
  }
  
  title(main = paste0(g, ": time-dependent ROC"))
  abline(0, 1, lty = 2, col = "grey60")
  
  legend(
    "bottomright",
    legend = labels,
    col = colors[available],
    lwd = 2, bty = "n", cex = 0.8
  )
  
  dev.off()
}

## ==========================================================
## 5. 各组、各时间点分组KM校准图
##    描述性表观校准，非偏倚校正校准
## ==========================================================

calibration_tables <- list()

for (g in names(groups)) {
  d <- dat[groups[[g]], , drop = FALSE]
  safe_name <- gsub("[^A-Za-z0-9_-]", "_", g)
  
  for (j in seq_along(years)) {
    y <- years[j]
    t <- times[j]
    p <- d[[paste0("Risk_", y, "year")]]
    key <- paste(g, y, sep = "_")
    
    K <- min(4L, floor(nrow(d) / 10L))
    
    if (K < 2L || any(!is.finite(p))) {
      message(key, "：样本或预测概率不足，跳过校准。")
      next
    }
    
    breaks <- unique(as.numeric(
      quantile(
        p, probs = seq(0, 1, length.out = K + 1L)
      )
    ))
    
    if (length(breaks) < 3L) {
      message(key, "：预测值分组不足，跳过校准。")
      next
    }
    
    bins <- cut(
      p, breaks = breaks,
      include.lowest = TRUE, labels = FALSE
    )
    
    cal_rows <- list()
    
    for (k in sort(unique(bins))) {
      idx <- which(bins == k)
      z <- d[idx, , drop = FALSE]
      
      observed <- lower <- upper <- NA_real_
      
      # 保守要求：该校准组在评价时点后仍有随访支持
      if (any(z$time > t)) {
        sf <- survival::survfit(
          survival::Surv(time, event) ~ 1,
          data = z,
          conf.type = "log-log"
        )
        
        ss <- summary(sf, times = t, extend = FALSE)
        
        if (length(ss$surv)) {
          observed <- 1 - as.numeric(ss$surv[1])
          lower <- 1 - as.numeric(ss$upper[1])
          upper <- 1 - as.numeric(ss$lower[1])
        }
      }
      
      cal_rows[[length(cal_rows) + 1L]] <- data.frame(
        Group = g,
        Year = y,
        Bin = k,
        N = nrow(z),
        Events_by_time = sum(
          z$event == 1 & z$time <= t
        ),
        Followed_beyond_time = sum(z$time > t),
        Predicted_risk = mean(p[idx]),
        Observed_risk = observed,
        Observed_lower = lower,
        Observed_upper = upper
      )
    }
    
    tab <- do.call(rbind, cal_rows)
    calibration_tables[[key]] <- tab
    
    ok <- is.finite(tab$Predicted_risk) &
      is.finite(tab$Observed_risk)
    
    if (sum(ok) < 2L) {
      message(key, "：可估计校准组不足，跳过PDF。")
      next
    }
    
    pdf(
      file.path(
        out_dir,
        paste0(
          "Calibration_", y, "year_", safe_name, ".pdf"
        )
      ),
      width = 6, height = 6
    )
    
    plot(
      tab$Predicted_risk[ok],
      tab$Observed_risk[ok],
      xlim = c(0, 1), ylim = c(0, 1),
      xlab = paste0(
        "Predicted ", y, "-year event probability"
      ),
      ylab = paste0(
        "Observed ", y, "-year event probability (KM)"
      ),
      main = paste0(g, ": ", y, "-year calibration"),
      pch = 19, col = colors[j]
    )
    
    abline(0, 1, lty = 2, col = "grey60")
    
    ci_ok <- ok &
      is.finite(tab$Observed_lower) &
      is.finite(tab$Observed_upper)
    
    segments(
      x0 = tab$Predicted_risk[ci_ok],
      y0 = tab$Observed_lower[ci_ok],
      x1 = tab$Predicted_risk[ci_ok],
      y1 = tab$Observed_upper[ci_ok],
      col = colors[j]
    )
    
    text(
      tab$Predicted_risk[ok],
      tab$Observed_risk[ok],
      labels = paste0("n=", tab$N[ok]),
      pos = 4, cex = 0.75
    )
    
    dev.off()
  }
}

## ==========================================================
## 6. 全队列bootstrap内部验证
##    每次重新拟合当前Cox，再评价1、3、5年
## ==========================================================

safe_refit <- function(db) {
  bad_warning <- FALSE
  
  fit <- tryCatch(
    withCallingHandlers(
      survival::coxph(
        formula_cox,
        data = db,
        ties = "efron",
        x = TRUE, y = TRUE,
        singular.ok = FALSE
      ),
      warning = function(w) {
        if (grepl(
          "infinite|converg|iterations",
          conditionMessage(w), ignore.case = TRUE
        )) {
          bad_warning <<- TRUE
        }
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) NULL
  )
  
  if (is.null(fit) || bad_warning ||
      any(!is.finite(coef(fit)))) {
    return(NULL)
  }
  
  fit
}

evaluate_fit <- function(fit, d, horizon) {
  lp <- tryCatch(
    as.numeric(
      predict(
        fit, newdata = d,
        type = "lp", reference = "sample"
      )
    ),
    error = function(e) rep(NA_real_, nrow(d))
  )
  
  p <- tryCatch(
    predict_risk(fit, d, horizon),
    error = function(e) rep(NA_real_, nrow(d))
  )
  
  c(
    AUC = auc_at(d, lp, horizon)$AUC,
    Brier = brier_ipcw(d, p, horizon)
  )
}

message("开始全队列1、3、5年bootstrap内部验证……")

apparent <- matrix(
  NA_real_, nrow = length(years), ncol = 2,
  dimnames = list(
    as.character(years), c("AUC", "Brier")
  )
)

for (j in seq_along(years)) {
  apparent[j, ] <- evaluate_fit(
    cox_fit, dat, times[j]
  )
}

internal_boot <- array(
  NA_real_,
  dim = c(B_internal, length(years), 4L),
  dimnames = list(
    NULL,
    as.character(years),
    c(
      "AUC_boot_train", "AUC_original_test",
      "Brier_boot_train", "Brier_original_test"
    )
  )
)

for (b in seq_len(B_internal)) {
  idx <- sample.int(
    nrow(dat), nrow(dat), replace = TRUE
  )
  db <- dat[idx, , drop = FALSE]
  
  fb <- safe_refit(db)
  if (is.null(fb)) next
  
  for (j in seq_along(years)) {
    train_perf <- evaluate_fit(fb, db, times[j])
    test_perf <- evaluate_fit(fb, dat, times[j])
    
    internal_boot[b, j, ] <- c(
      train_perf["AUC"],
      test_perf["AUC"],
      train_perf["Brier"],
      test_perf["Brier"]
    )
  }
  
  if (b %% 50L == 0L) {
    message("内部验证已完成：", b, "/", B_internal)
  }
}

internal_rows <- list()

for (j in seq_along(years)) {
  # AUC越高越好：训练 - 测试
  auc_optimism <-
    internal_boot[, j, "AUC_boot_train"] -
    internal_boot[, j, "AUC_original_test"]
  
  # Brier越低越好：测试 - 训练
  brier_optimism <-
    internal_boot[, j, "Brier_original_test"] -
    internal_boot[, j, "Brier_boot_train"]
  
  oa <- mean_valid(auc_optimism)
  ob <- mean_valid(brier_optimism)
  
  internal_rows[[j]] <- data.frame(
    Year = years[j],
    Metric = c("AUC", "Brier"),
    Apparent = c(
      apparent[j, "AUC"],
      apparent[j, "Brier"]
    ),
    Estimated_optimism = c(oa, ob),
    Optimism_corrected = c(
      apparent[j, "AUC"] - oa,
      apparent[j, "Brier"] + ob
    ),
    Valid_bootstrap = c(
      sum(is.finite(auc_optimism)),
      sum(is.finite(brier_optimism))
    ),
    Failed_bootstrap = c(
      sum(!is.finite(auc_optimism)),
      sum(!is.finite(brier_optimism))
    ),
    row.names = NULL
  )
}

internal_validation <- do.call(rbind, internal_rows)
rownames(internal_validation) <- NULL
print(internal_validation)

if (any(
  internal_validation$Valid_bootstrap <
  0.8 * B_internal
)) {
  warning(
    "内部验证部分时间点超过20%的重复无法估计。",
    "请检查模型稳定性和随访支持，并报告失败次数。"
  )
}

## ==========================================================
## 7. 导出汇总指标及内部验证CSV
## ==========================================================

write.csv(
  metrics_all,
  file.path(csv_dir, "Metrics_all_1_3_5year.csv"),
  row.names = FALSE, na = ""
)

write.csv(
  metrics_1year,
  file.path(csv_dir, "Metrics_1year.csv"),
  row.names = FALSE, na = ""
)

write.csv(
  metrics_3year,
  file.path(csv_dir, "Metrics_3year.csv"),
  row.names = FALSE, na = ""
)

write.csv(
  metrics_5year,
  file.path(csv_dir, "Metrics_5year.csv"),
  row.names = FALSE, na = ""
)

write.csv(
  internal_validation,
  file.path(csv_dir, "Bootstrap_internal_validation.csv"),
  row.names = FALSE, na = ""
)

## ==========================================================
## 8. 导出所有校准数据CSV
## ==========================================================

# 即使所有分组都无法校准，也导出带表头的空表
calibration_all <- data.frame(
  Group = character(),
  Year = numeric(),
  Bin = integer(),
  N = integer(),
  Events_by_time = integer(),
  Followed_beyond_time = integer(),
  Predicted_risk = numeric(),
  Observed_risk = numeric(),
  Observed_lower = numeric(),
  Observed_upper = numeric()
)

if (length(calibration_tables)) {
  calibration_all <- do.call(rbind, calibration_tables)
  rownames(calibration_all) <- NULL
}

write.csv(
  calibration_all,
  file.path(csv_dir, "Calibration_all_1_3_5year.csv"),
  row.names = FALSE, na = ""
)

## ==========================================================
## 9. 导出固定评分bootstrap原始数据CSV
##    每行：分组 × 重复编号 × 时间点
## ==========================================================

fixed_boot_rows <- list()

for (g in names(bootstrap_results)) {
  arr <- bootstrap_results[[g]]
  
  for (j in seq_len(dim(arr)[2])) {
    fixed_boot_rows[[length(fixed_boot_rows) + 1L]] <-
      data.frame(
        Group = g,
        Bootstrap_ID = seq_len(dim(arr)[1]),
        Year = as.numeric(dimnames(arr)[[2]][j]),
        AUC = arr[, j, "AUC"],
        Brier = arr[, j, "Brier"],
        row.names = NULL
      )
  }
}

bootstrap_fixed_all <- do.call(rbind, fixed_boot_rows)
rownames(bootstrap_fixed_all) <- NULL

write.csv(
  bootstrap_fixed_all,
  file.path(csv_dir, "Bootstrap_fixed_predictions_raw.csv"),
  row.names = FALSE, na = ""
)

## ==========================================================
## 10. 导出内部验证bootstrap原始数据CSV
##     每行：重复编号 × 时间点
## ==========================================================

internal_boot_rows <- list()

for (j in seq_len(dim(internal_boot)[2])) {
  internal_boot_rows[[j]] <- data.frame(
    Bootstrap_ID = seq_len(dim(internal_boot)[1]),
    Year = as.numeric(dimnames(internal_boot)[[2]][j]),
    AUC_boot_train =
      internal_boot[, j, "AUC_boot_train"],
    AUC_original_test =
      internal_boot[, j, "AUC_original_test"],
    Brier_boot_train =
      internal_boot[, j, "Brier_boot_train"],
    Brier_original_test =
      internal_boot[, j, "Brier_original_test"],
    AUC_optimism =
      internal_boot[, j, "AUC_boot_train"] -
      internal_boot[, j, "AUC_original_test"],
    Brier_optimism =
      internal_boot[, j, "Brier_original_test"] -
      internal_boot[, j, "Brier_boot_train"],
    row.names = NULL
  )
}

internal_boot_all <- do.call(rbind, internal_boot_rows)
rownames(internal_boot_all) <- NULL

write.csv(
  internal_boot_all,
  file.path(csv_dir, "Bootstrap_internal_raw.csv"),
  row.names = FALSE, na = ""
)

## ==========================================================
## 11. 导出每位患者的风险评分及预测概率CSV
## ==========================================================

prediction_cols <- c(
  "samp_id", "Type", "time", "event", "Cox_LP",
  "Risk_1year", "Survival_1year",
  "Risk_3year", "Survival_3year",
  "Risk_5year", "Survival_5year"
)

prediction_cols <- intersect(
  prediction_cols, names(dat)
)

patient_predictions <- data.frame(
  Data_row = seq_len(nrow(dat)),
  dat[, prediction_cols, drop = FALSE],
  row.names = NULL
)

write.csv(
  patient_predictions,
  file.path(csv_dir, "Patient_predictions_1_3_5year.csv"),
  row.names = FALSE, na = ""
)

## ==========================================================
## 12. 导出当前多因素Cox模型结果CSV
##     直接从cox_fit生成，不依赖此前cox_result
## ==========================================================

cox_summary <- summary(cox_fit)

cox_result <- data.frame(
  Variable = rownames(cox_summary$coefficients),
  Coefficient = cox_summary$coefficients[, "coef"],
  HR = cox_summary$conf.int[, "exp(coef)"],
  HR_CI_lower = cox_summary$conf.int[, "lower .95"],
  HR_CI_upper = cox_summary$conf.int[, "upper .95"],
  P_value = cox_summary$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)

write.csv(
  cox_result,
  file.path(csv_dir, "Cox_model_coefficients.csv"),
  row.names = FALSE, na = ""
)

## ==========================================================
## 13. 完成
## ==========================================================

message(
  "PDF保存位置：",
  normalizePath(out_dir, winslash = "/", mustWork = FALSE)
)

message(
  "CSV保存位置：",
  normalizePath(csv_dir, winslash = "/", mustWork = FALSE)
)

# R内存中的主要结果：
# metrics_all              所有分组、所有时间点指标
# metrics_1year             1年指标
# metrics_3year             3年指标
# metrics_5year             5年指标
# calibration_all          全部校准数据
# bootstrap_fixed_all      固定评分bootstrap原始数据
# internal_validation      全队列乐观偏倚校正汇总
# internal_boot_all        内部验证bootstrap原始数据
# patient_predictions      患者级评分和预测概率
# cox_result               当前Cox模型系数、HR和P值