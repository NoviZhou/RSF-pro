## ==========================================================
## CPTAC and Cell Survival Performance and Internal Validation
## 无自定义function；每行一位患者；event必须为0/1；无竞争风险
## 各队列分别拟合Cox，不是同一固定模型的外部验证
## ==========================================================
library(survival)
library(timeROC)
set.seed(20261119)

years <- c(1,3,5); B_ci <- 1000L; B_internal <- 500L
root <- "H:/Protein_MachineL/3.ML/Survival_Performance"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
cptac_divisor <- 12; cell_divisor <- 365.25
colors <- c("#5F8686","#DE7A61","#EDB564")

## 1. 蛋白名单
feature <- read.csv("H:/Protein_MachineL/3.ML/Lasso+RSF.csv",check.names=FALSE)
feature_col <- if("x"%in%names(feature)) "x" else names(feature)[1]
genes <- unique(trimws(as.character(feature[[feature_col]])))
genes <- genes[!is.na(genes)&nzchar(genes)]
if(!length(genes)) stop("蛋白名单为空")
pn <- sprintf("P%03d",seq_along(genes))

## 2. 临床数据
clinical <- list(
  CPTAC=read.table("H:/Protein-Recurrence/data/CPTAC/survival.txt",header=TRUE,sep="\t",check.names=FALSE),
  Cell=read.table("H:/Protein-Recurrence/data/Cell/survival.txt",header=TRUE,sep="\t",check.names=FALSE))

for(n in names(clinical)) {
  column_names <- data.frame(Column_number=seq_along(clinical[[n]]),Column_name=names(clinical[[n]]))
  message(n,"临床列名："); print(column_names)
  write.csv(column_names,file.path(root,paste0(n,"_Clinical_columns.csv")),row.names=FALSE)
}

## 3. CPTAC表达数据；不把缺失值自动替换为0
expression <- list(CPTAC=read.table("H:/Protein-Recurrence/data/CPTAC/expr.txt",header=TRUE,sep="\t",row.names=1,check.names=FALSE))
x <- as.matrix(expression$CPTAC)
expression$CPTAC <- matrix(suppressWarnings(as.numeric(x)),nrow=nrow(x),ncol=ncol(x),dimnames=dimnames(x))

## 4. Cell表达数据；沿用原代码第2:27列作为样本列
cell <- read.table("H:/Protein-Recurrence/data/Cell/expr.txt",header=TRUE,sep="\t",check.names=FALSE)
cell_sample_cols <- 2:27
stopifnot("Gene names"%in%names(cell),all(cell_sample_cols<=ncol(cell)))
gene_names <- as.character(cell[["Gene names"]]); keep <- !is.na(gene_names)&nzchar(gene_names)
x <- as.matrix(cell[keep,cell_sample_cols,drop=FALSE])
x <- matrix(suppressWarnings(as.numeric(x)),nrow=nrow(x),ncol=ncol(x),dimnames=dimnames(x))
gn <- gene_names[keep]; ug <- unique(gn)
cell_expr <- matrix(NA_real_,length(ug),ncol(x),dimnames=list(ug,colnames(x)))

for(k in seq_along(ug)) {
  xx <- x[gn==ug[k],,drop=FALSE]
  cell_expr[k,] <- colMeans(xx,na.rm=TRUE)
}
expression$Cell <- cell_expr

## 5. 终点配置：列号和时间单位沿用原代码，必须核实
## CPTAC：原时间假设为月；Cell：原时间假设为天
cfg <- data.frame(
  Analysis=c("CPTAC_RFS","CPTAC_OS","Cell_RFS","Cell_OS"),
  Cohort=c("CPTAC","CPTAC","Cell","Cell"),Endpoint=rep(c("RFS","OS"),2),
  Event=c(6,9,4,6),Time=c(5,8,3,5),
  Divisor=c(cptac_divisor,cptac_divisor,cell_divisor,cell_divisor))

all_metrics <- list(); all_internal <- list(); all_calibration <- list(); status_rows <- list()

## 6. 逐队列、逐终点分析
for(i in seq_len(nrow(cfg))) {
  cohort <- cfg$Cohort[i]; endpoint <- cfg$Endpoint[i]; key <- cfg$Analysis[i]
  ec <- cfg$Event[i]; tc <- cfg$Time[i]; divisor <- cfg$Divisor[i]
  message("\n开始：",key)
  cd <- file.path(root,key,"CSV"); pd <- file.path(root,key,"PDF")
  dir.create(cd,recursive=TRUE,showWarnings=FALSE); dir.create(pd,recursive=TRUE,showWarnings=FALSE)
  cl <- clinical[[cohort]]; ex <- expression[[cohort]]
  
  if(max(ec,tc)>ncol(cl)) stop(key,"：终点列号超出范围")
  write.csv(data.frame(Endpoint=endpoint,Event_column=names(cl)[ec],Time_column=names(cl)[tc],Time_divisor=divisor),
            file.path(cd,"Endpoint_mapping.csv"),row.names=FALSE)
  
  ids <- as.character(cl[[1]]); keep <- !is.na(ids)&nzchar(ids)
  cl <- cl[keep,,drop=FALSE]; ids <- as.character(cl[[1]])
  if(anyDuplicated(ids)||anyDuplicated(colnames(ex))||anyDuplicated(rownames(ex))) stop(key,"：存在重复ID或蛋白名称")
  missing_genes <- setdiff(genes,rownames(ex))
  
  if(length(missing_genes)) {
    write.csv(data.frame(Missing_protein=missing_genes),file.path(cd,"Missing_proteins.csv"),row.names=FALSE)
    status_rows[[key]] <- data.frame(Analysis=key,Status="Skipped: missing proteins")
    warning(key,"：缺少蛋白，跳过，不自动改变模型"); next
  }
  
  matched <- ids[ids%in%colnames(ex)]; pos <- match(matched,ids)
  d <- data.frame(ProtienID=matched,event=suppressWarnings(as.numeric(as.character(cl[[ec]][pos]))),
                  time=suppressWarnings(as.numeric(as.character(cl[[tc]][pos])))/divisor)
  x <- t(ex[genes,matched,drop=FALSE]); colnames(x) <- pn
  d <- cbind(d,as.data.frame(x))
  if(any(!is.na(d$event)&!(d$event%in%c(0,1)))) stop(key,"：事件列必须编码为0/1")
  keep <- is.finite(d$time)&d$time>=0&!is.na(d$event)&rowSums(!is.finite(as.matrix(d[,pn,drop=FALSE])))==0
  
  write.csv(data.frame(Matched=nrow(d),Excluded=sum(!keep),Analyzed=sum(keep)),file.path(cd,"Data_QC.csv"),row.names=FALSE)
  d <- d[keep,,drop=FALSE]
  
  if(nrow(d)<2||!any(d$event==1)) {
    status_rows[[key]] <- data.frame(Analysis=key,Status="Skipped: insufficient patients/events"); next
  }
  
  ## 7. 原始Cox模型；Cell用训练样本标准化
  mu0 <- rep(0,length(pn)); sd0 <- rep(1,length(pn)); train0 <- d
  if(cohort=="Cell") {
    mu0 <- colMeans(as.matrix(d[,pn,drop=FALSE]))
    for(k in seq_along(pn)) sd0[k] <- sd(d[[pn[k]]])
    if(any(!is.finite(sd0)|sd0<=0)) {
      status_rows[[key]] <- data.frame(Analysis=key,Status="Skipped: zero/invalid protein variance"); next
    }
    train0[,pn] <- sweep(sweep(as.matrix(d[,pn,drop=FALSE]),2,mu0,"-"),2,sd0,"/")
  }
  
  formula_cox <- reformulate(pn,response="Surv(time,event)")
  old_warn <- getOption("warn"); options(warn=2)
  fit0 <- try(coxph(formula_cox,data=train0,ties="efron",singular.ok=FALSE,x=TRUE,y=TRUE),silent=TRUE)
  options(warn=old_warn)
  
  if(inherits(fit0,"try-error")) {
    write.csv(data.frame(Message=as.character(fit0)),file.path(cd,"Model_failure.csv"),row.names=FALSE)
    status_rows[[key]] <- data.frame(Analysis=key,Status="Skipped: Cox fit failed or warned"); next
  }
  if(any(!is.finite(coef(fit0)))) {
    status_rows[[key]] <- data.frame(Analysis=key,Status="Skipped: nonfinite coefficients"); next
  }
  
  saveRDS(list(fit=fit0,center=mu0,scale=sd0,proteins=genes,variables=pn),file.path(root,key,"Cox_model.rds"))
  sm <- summary(fit0)
  write.csv(data.frame(Variable=pn,Protein=genes,Coefficient=sm$coefficients[pn,"coef"],HR=sm$conf.int[pn,"exp(coef)"],
                       HR_CI_lower=sm$conf.int[pn,"lower .95"],HR_CI_upper=sm$conf.int[pn,"upper .95"],
                       P_value=sm$coefficients[pn,"Pr(>|z|)"],Training_center=mu0,Training_scale=sd0),
            file.path(cd,"Cox_coefficients.csv"),row.names=FALSE)
  
  ## 8. 患者预测：LP、1/3/5年事件概率及生存概率
  d$Cox_LP <- as.numeric(predict(fit0,newdata=train0,type="lp",reference="sample"))
  bh0 <- basehaz(fit0,centered=TRUE)
  for(y in years) {
    p <- rep(NA_real_,nrow(d))
    if(nrow(bh0)&&max(bh0$time)>=y) {
      kk <- which(bh0$time<=y); h <- if(length(kk)) bh0$hazard[max(kk)] else 0
      p <- if(h==0) rep(0,nrow(d)) else -expm1(-h*exp(d$Cox_LP))
      p[!is.finite(p)] <- NA_real_; p <- pmin(1,pmax(0,p))
    }
    d[[paste0("Risk_",y,"year")]] <- p; d[[paste0("Survival_",y,"year")]] <- 1-p
  }
  write.csv(d[,setdiff(names(d),pn),drop=FALSE],file.path(cd,"Patient_predictions.csv"),row.names=FALSE,na="")
  
  result_rows <- list(); cal_rows <- list(); roc_rows <- list(); refit_rows <- list(); rocs <- list()
  
  ## 9. 表观性能、固定模型bootstrap CI、全队列内部验证
  for(mode in c("Apparent","Fixed","Internal")) {
    B <- if(mode=="Apparent") 1L else if(mode=="Fixed") B_ci else B_internal
    message(key," / ",mode)
    
    for(b in seq_len(B)) {
      fit <- fit0; mu <- mu0; sdv <- sd0
      db <- if(mode=="Apparent") d else d[sample.int(nrow(d),nrow(d),replace=TRUE),,drop=FALSE]
      
      ## 内部验证：重新拟合Cox；Cell重新计算训练均值和标准差
      if(mode=="Internal") {
        fit_train <- db
        if(cohort=="Cell") {
          mu <- colMeans(as.matrix(db[,pn,drop=FALSE]))
          for(k in seq_along(pn)) sdv[k] <- sd(db[[pn[k]]])
        }
        if(any(!is.finite(sdv)|sdv<=0)) {
          refit_rows[[length(refit_rows)+1]] <- data.frame(Bootstrap_ID=b,Success=FALSE,Message="Invalid variance"); next
        }
        fit_train[,pn] <- sweep(sweep(as.matrix(db[,pn,drop=FALSE]),2,mu,"-"),2,sdv,"/")
        old_warn <- getOption("warn"); options(warn=2)
        fit <- try(coxph(formula_cox,data=fit_train,ties="efron",singular.ok=FALSE,x=TRUE,y=TRUE),silent=TRUE)
        options(warn=old_warn)
        failed <- inherits(fit,"try-error")
        if(!failed) failed <- any(!is.finite(coef(fit)))
        refit_rows[[length(refit_rows)+1]] <- data.frame(Bootstrap_ID=b,Success=!failed,
                                                         Message=if(inherits(fit,"try-error")) as.character(fit) else if(failed) "Nonfinite coefficients" else "")
        if(failed) next
      }
      
      stages <- if(mode=="Internal") c("Train","Test") else mode
      for(stage in stages) {
        z <- if(stage=="Test") d else db
        zz <- z; zz[,pn] <- sweep(sweep(as.matrix(z[,pn,drop=FALSE]),2,mu,"-"),2,sdv,"/")
        lp <- as.numeric(predict(fit,newdata=zz,type="lp",reference="sample"))
        bh <- basehaz(fit,centered=TRUE)
        censor_km <- survfit(Surv(time,1-event)~1,data=z)
        
        for(j in seq_along(years)) {
          y <- years[j]; cases <- z$event==1&z$time<=y; controls <- z$time>y
          a <- se <- bs <- NA_real_; roc <- NULL; p <- rep(NA_real_,nrow(z))
          
          ## 绝对事件风险；不强行外推至训练随访范围之外
          if(nrow(bh)&&max(bh$time)>=y) {
            kk <- which(bh$time<=y); h <- if(length(kk)) bh$hazard[max(kk)] else 0
            p <- if(h==0) rep(0,nrow(z)) else -expm1(-h*exp(lp))
            p[!is.finite(p)] <- NA_real_; p <- pmin(1,pmax(0,p))
          }
          
          ## Time-dependent AUC
          if(any(cases)&&any(controls)&&all(is.finite(lp))&&length(unique(lp))>1) {
            roc <- try(timeROC(T=z$time,delta=z$event,marker=lp,cause=1,weighting="marginal",times=y,ROC=TRUE,iid=mode=="Apparent"),silent=TRUE)
            if(inherits(roc,"try-error")) roc <- try(timeROC(T=z$time,delta=z$event,marker=lp,cause=1,weighting="marginal",times=y,ROC=TRUE,iid=FALSE),silent=TRUE)
            if(!inherits(roc,"try-error")) {
              pos <- match(y,roc$times); a <- as.numeric(roc$AUC[pos])
              if(mode=="Apparent"&&!is.null(roc$inference$vect_sd_1)) se <- as.numeric(roc$inference$vect_sd_1[pos])
            } else roc <- NULL
          }
          
          ## IPCW Brier：事件用G(T-)，时间点之后的对照用G(t)
          if(any(controls)&&all(is.finite(p))) {
            kk <- which(censor_km$time<=y); gt <- if(length(kk)) as.numeric(censor_km$surv[max(kk)]) else 1
            event_idx <- which(cases); ge <- rep(1,length(event_idx))
            for(k in seq_along(event_idx)) {
              kk <- which(censor_km$time<z$time[event_idx[k]])
              if(length(kk)) ge[k] <- as.numeric(censor_km$surv[max(kk)])
            }
            if(is.finite(gt)&&gt>1e-8&&all(is.finite(ge)&ge>1e-8)) {
              v <- numeric(nrow(z)); v[cases] <- (1-p[cases])^2/ge; v[controls] <- p[controls]^2/gt; bs <- mean(v)
            }
          }
          
          result_rows[[length(result_rows)+1]] <- data.frame(Cohort=cohort,Endpoint=endpoint,Mode=mode,Stage=stage,Bootstrap_ID=b,
                                                             Year=y,N=nrow(z),Total_events=sum(z$event==1),Events_by_time=sum(cases),Followed_beyond_time=sum(controls),
                                                             Censored_by_time=sum(z$event==0&z$time<=y),AUC=a,AUC_SE=se,Brier=bs)
          
          if(mode!="Apparent") next
          
          ## 表观ROC坐标
          rocs[as.character(y)] <- list(roc)
          if(!is.null(roc)&&is.finite(a)) {
            pos <- match(y,roc$times)
            roc_rows[[length(roc_rows)+1]] <- data.frame(Year=y,FPR=roc$FP[,pos],TPR=roc$TP[,pos])
          }
          
          ## 分组KM表观校准；每组目标至少约10人，最多4组
          K <- min(4L,floor(nrow(z)/10))
          if(K<2||any(!is.finite(p))) next
          breaks <- unique(as.numeric(quantile(p,seq(0,1,length.out=K+1))))
          if(length(breaks)<3) next
          bins <- cut(p,breaks,include.lowest=TRUE,labels=FALSE); parts <- list()
          
          for(k in sort(unique(bins))) {
            ii <- which(bins==k); cz <- z[ii,,drop=FALSE]; observed <- lower <- upper <- NA_real_
            if(any(cz$time>y)) {
              ss <- summary(survfit(Surv(time,event)~1,data=cz,conf.type="log-log"),times=y,extend=FALSE)
              if(length(ss$surv)) { observed <- 1-as.numeric(ss$surv[1]); lower <- 1-as.numeric(ss$upper[1]); upper <- 1-as.numeric(ss$lower[1]) }
            }
            parts[[length(parts)+1]] <- data.frame(Cohort=cohort,Endpoint=endpoint,Year=y,Bin=k,N=nrow(cz),
                                                   Events_by_time=sum(cz$event==1&cz$time<=y),Followed_beyond_time=sum(cz$time>y),
                                                   Predicted_risk=mean(p[ii]),Observed_risk=observed,Observed_lower=lower,Observed_upper=upper)
          }
          
          tab <- do.call(rbind,parts); cal_rows[[length(cal_rows)+1]] <- tab
          ok <- is.finite(tab$Predicted_risk)&is.finite(tab$Observed_risk)
          if(sum(ok)>=2) {
            pdf(file.path(pd,paste0("Calibration_",y,"year.pdf")),width=6,height=6)
            plot(tab$Predicted_risk[ok],tab$Observed_risk[ok],xlim=c(0,1),ylim=c(0,1),
                 xlab=paste0("Predicted ",y,"-year event probability"),ylab=paste0("Observed ",y,"-year event probability (KM)"),
                 main=paste(key,paste0(y,"-year calibration")),pch=19,col=colors[j])
            abline(0,1,lty=2,col="grey60")
            okci <- ok&is.finite(tab$Observed_lower)&is.finite(tab$Observed_upper)
            segments(tab$Predicted_risk[okci],tab$Observed_lower[okci],tab$Predicted_risk[okci],tab$Observed_upper[okci],col=colors[j])
            text(tab$Predicted_risk[ok],tab$Observed_risk[ok],labels=paste0("n=",tab$N[ok]),pos=4,cex=.75)
            dev.off()
          }
        }
      }
      if(mode!="Apparent"&&b%%100==0) message(key," / ",mode,"：",b,"/",B)
    }
  }
  
  ## 10. 表观AUC、Brier及95% CI汇总
  raw <- do.call(rbind,result_rows); rownames(raw) <- NULL
  metrics <- raw[raw$Mode=="Apparent",c("Cohort","Endpoint","Year","N","Total_events","Events_by_time","Followed_beyond_time","Censored_by_time","AUC","Brier")]
  metrics$AUC_IF_CI_lower <- metrics$AUC_IF_CI_upper <- NA_real_
  metrics$AUC_boot_CI_lower <- metrics$AUC_boot_CI_upper <- NA_real_
  metrics$Brier_boot_CI_lower <- metrics$Brier_boot_CI_upper <- NA_real_
  metrics$AUC_boot_valid <- metrics$AUC_boot_failed <- metrics$Brier_boot_valid <- metrics$Brier_boot_failed <- 0L
  
  for(k in seq_len(nrow(metrics))) {
    y <- metrics$Year[k]; ap <- raw[raw$Mode=="Apparent"&raw$Year==y,,drop=FALSE]
    bt <- raw[raw$Mode=="Fixed"&raw$Year==y,,drop=FALSE]
    av <- bt$AUC[is.finite(bt$AUC)]; bv <- bt$Brier[is.finite(bt$Brier)]
    
    if(is.finite(ap$AUC)&&is.finite(ap$AUC_SE)) {
      ic <- pmin(1,pmax(0,ap$AUC+c(-1,1)*qnorm(.975)*ap$AUC_SE))
      metrics$AUC_IF_CI_lower[k] <- ic[1]; metrics$AUC_IF_CI_upper[k] <- ic[2]
    }
    if(length(av)>=20) { ic <- as.numeric(quantile(av,c(.025,.975))); metrics$AUC_boot_CI_lower[k] <- ic[1]; metrics$AUC_boot_CI_upper[k] <- ic[2] }
    if(length(bv)>=20) { ic <- as.numeric(quantile(bv,c(.025,.975))); metrics$Brier_boot_CI_lower[k] <- ic[1]; metrics$Brier_boot_CI_upper[k] <- ic[2] }
    metrics$AUC_boot_valid[k] <- length(av); metrics$AUC_boot_failed[k] <- B_ci-length(av)
    metrics$Brier_boot_valid[k] <- length(bv); metrics$Brier_boot_failed[k] <- B_ci-length(bv)
  }
  
  ## 11. 1、3、5年ROC叠加图
  available <- integer()
  for(j in seq_along(years)) {
    r <- rocs[[as.character(years[j])]]
    if(!is.null(r)&&is.finite(r$AUC[match(years[j],r$times)])) available <- c(available,j)
  }
  
  if(length(available)) {
    pdf(file.path(pd,"ROC_1_3_5year.pdf"),width=6,height=6)
    first <- TRUE; labels <- character()
    for(j in available) {
      r <- rocs[[as.character(years[j])]]
      if(first) { plot(r,time=years[j],col=colors[j],lwd=2,title=FALSE); first <- FALSE }
      else plot(r,time=years[j],col=colors[j],lwd=2,add=TRUE)
      mt <- metrics[metrics$Year==years[j],,drop=FALSE]
      lab <- sprintf("%d-year AUC = %.3f",years[j],mt$AUC)
      if(all(is.finite(c(mt$AUC_boot_CI_lower,mt$AUC_boot_CI_upper)))) lab <- paste0(lab,sprintf(" (%.3f-%.3f)",mt$AUC_boot_CI_lower,mt$AUC_boot_CI_upper))
      labels <- c(labels,lab)
    }
    abline(0,1,lty=2,col="grey60"); title(main=paste(key,"time-dependent ROC"))
    legend("bottomright",legend=labels,col=colors[available],lwd=2,bty="n",cex=.75)
    dev.off()
  }
  saveRDS(rocs,file.path(root,key,"ROC_objects.rds"))
  
  ## 12. 全队列内部验证：估计乐观偏倚并校正
  internal_rows <- list()
  for(y in years) {
    ap <- raw[raw$Mode=="Apparent"&raw$Year==y,,drop=FALSE]
    tr <- raw[raw$Mode=="Internal"&raw$Stage=="Train"&raw$Year==y,c("Bootstrap_ID","AUC","Brier"),drop=FALSE]
    te <- raw[raw$Mode=="Internal"&raw$Stage=="Test"&raw$Year==y,c("Bootstrap_ID","AUC","Brier"),drop=FALSE]
    pair <- merge(tr,te,by="Bootstrap_ID",suffixes=c("_train","_test"))
    ao <- pair$AUC_train-pair$AUC_test; bo <- pair$Brier_test-pair$Brier_train
    av <- ao[is.finite(ao)]; bv <- bo[is.finite(bo)]
    ma <- if(length(av)) mean(av) else NA_real_; mb <- if(length(bv)) mean(bv) else NA_real_
    
    internal_rows[[length(internal_rows)+1]] <- data.frame(Cohort=cohort,Endpoint=endpoint,Year=y,Metric=c("AUC","Brier"),
                                                           Apparent=c(ap$AUC,ap$Brier),Estimated_optimism=c(ma,mb),Optimism_corrected=c(ap$AUC-ma,ap$Brier+mb),
                                                           Valid_bootstrap=c(length(av),length(bv)),Failed_bootstrap=c(B_internal-length(av),B_internal-length(bv)))
    write.csv(pair,file.path(cd,paste0("Internal_train_test_",y,"year.csv")),row.names=FALSE,na="")
  }
  iv <- do.call(rbind,internal_rows)
  
  ## 13. 分队列CSV导出
  write.csv(metrics,file.path(cd,"Metrics_all_1_3_5year.csv"),row.names=FALSE,na="")
  for(y in years) write.csv(metrics[metrics$Year==y,,drop=FALSE],file.path(cd,paste0("Metrics_",y,"year.csv")),row.names=FALSE,na="")
  write.csv(iv,file.path(cd,"Bootstrap_internal_validation.csv"),row.names=FALSE,na="")
  write.csv(raw,file.path(cd,"All_performance_raw.csv"),row.names=FALSE,na="")
  write.csv(raw[raw$Mode=="Fixed",,drop=FALSE],file.path(cd,"Bootstrap_fixed_predictions_raw.csv"),row.names=FALSE,na="")
  write.csv(raw[raw$Mode=="Internal",,drop=FALSE],file.path(cd,"Bootstrap_internal_raw.csv"),row.names=FALSE,na="")
  if(length(refit_rows)) write.csv(do.call(rbind,refit_rows),file.path(cd,"Bootstrap_refit_log.csv"),row.names=FALSE)
  if(length(roc_rows)) write.csv(do.call(rbind,roc_rows),file.path(cd,"ROC_coordinates.csv"),row.names=FALSE,na="")
  if(length(cal_rows)) {
    cal <- do.call(rbind,cal_rows); all_calibration[[key]] <- cal
    write.csv(cal,file.path(cd,"Calibration_all_1_3_5year.csv"),row.names=FALSE,na="")
  }
  
  all_metrics[[key]] <- metrics; all_internal[[key]] <- iv
  status_rows[[key]] <- data.frame(Analysis=key,Status="Completed")
  print(metrics); print(iv)
  if(any(metrics$AUC_boot_failed>.2*B_ci|metrics$Brier_boot_failed>.2*B_ci)||any(iv$Failed_bootstrap>.2*B_internal))
    warning(key,"：部分bootstrap失败超过20%，请检查并报告失败次数")
}

## 14. 跨队列汇总CSV
if(length(all_metrics)) {
  metrics_all_cohorts <- do.call(rbind,all_metrics); rownames(metrics_all_cohorts) <- NULL
  write.csv(metrics_all_cohorts,file.path(root,"All_cohorts_Metrics_1_3_5year.csv"),row.names=FALSE,na="")
}
if(length(all_internal)) {
  internal_all_cohorts <- do.call(rbind,all_internal); rownames(internal_all_cohorts) <- NULL
  write.csv(internal_all_cohorts,file.path(root,"All_cohorts_Internal_validation.csv"),row.names=FALSE,na="")
}
if(length(all_calibration)) {
  calibration_all_cohorts <- do.call(rbind,all_calibration); rownames(calibration_all_cohorts) <- NULL
  write.csv(calibration_all_cohorts,file.path(root,"All_cohorts_Calibration.csv"),row.names=FALSE,na="")
}
run_status <- do.call(rbind,status_rows); rownames(run_status) <- NULL
write.csv(run_status,file.path(root,"Analysis_run_status.csv"),row.names=FALSE)
print(run_status)
message("输出目录：",normalizePath(root,winslash="/",mustWork=FALSE))
