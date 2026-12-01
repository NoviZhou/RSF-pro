## ==========================================================
## Stage I–III Survival Performance and Internal Validation
## 使用当前环境中的sample、feature、mat；不自定义function
## 排除Stage IV；全队列拟合Cox，各Stage仅评价
## ==========================================================
library(survival)
library(timeROC)
set.seed(20261119)

years <- c(1,3,5); B_ci <- 1000L; B_internal <- 500L
time_divisor <- 365.25
root <- "H:/Protein_MachineL/3.ML/Survival_Performance_Stage_I_II_III"
cd <- file.path(root,"CSV"); pd <- file.path(root,"PDF")
dir.create(cd,recursive=TRUE,showWarnings=FALSE); dir.create(pd,recursive=TRUE,showWarnings=FALSE)
colors <- c("#5F8686","#DE7A61","#EDB564")

## 1. 检查数据和蛋白名单
stopifnot(all(c("samp_id","recurrance","OS.recurrance","stage")%in%names(sample)))
genes <- unique(trimws(as.character(feature$x))); genes <- genes[!is.na(genes)&nzchar(genes)]
if(!length(genes)) stop("蛋白名单为空")
missing_genes <- setdiff(genes,rownames(mat))
if(length(missing_genes)) stop("缺少蛋白：",paste(missing_genes,collapse=", "))
if(anyDuplicated(rownames(mat))||anyDuplicated(colnames(mat))) stop("表达矩阵存在重复蛋白名称或样本ID")
pn <- sprintf("P%03d",seq_along(genes))
write.csv(data.frame(Variable=pn,Protein=genes),file.path(cd,"Protein_mapping.csv"),row.names=FALSE)

## 2. 合并分期，只保留Stage I、II、III
cl <- as.data.frame(sample); cl$samp_id <- as.character(cl$samp_id)
cl$stage_original <- toupper(gsub("[[:space:]]","",as.character(cl$stage)))
cl$Stage <- NA_character_
cl$Stage[cl$stage_original%in%c("I","IA","IB","IC")] <- "I"
cl$Stage[cl$stage_original%in%c("II","IIA","IIB","IIC")] <- "II"
cl$Stage[cl$stage_original%in%c("III","IIIA","IIIB","IIIC")] <- "III"
write.csv(unique(cl[,c("stage_original","Stage")]),file.path(cd,"Stage_mapping.csv"),row.names=FALSE,na="")
write.csv(cl[is.na(cl$Stage),c("samp_id","stage_original"),drop=FALSE],
          file.path(cd,"Excluded_stage_IV_or_unknown.csv"),row.names=FALSE,na="")
original_n <- nrow(cl); excluded_stage_n <- sum(is.na(cl$Stage))
cl <- cl[!is.na(cl$Stage),,drop=FALSE]
print(table(cl$Stage))

## 3. 匹配临床和蛋白数据
keep <- !is.na(cl$samp_id)&nzchar(cl$samp_id); cl <- cl[keep,,drop=FALSE]
if(anyDuplicated(cl$samp_id)) stop("临床表患者ID重复")
ids <- cl$samp_id[cl$samp_id%in%colnames(mat)]; pos <- match(ids,cl$samp_id)
x <- as.matrix(mat[genes,ids,drop=FALSE])
x <- matrix(suppressWarnings(as.numeric(x)),nrow=nrow(x),ncol=ncol(x),dimnames=dimnames(x))
x <- t(x); colnames(x) <- pn
d <- data.frame(samp_id=ids,stage_original=cl$stage_original[pos],Stage=cl$Stage[pos],
                event=suppressWarnings(as.numeric(as.character(cl$recurrance[pos]))),
                time=suppressWarnings(as.numeric(as.character(cl$OS.recurrance[pos])))/time_divisor)
d <- cbind(d,as.data.frame(x))
if(any(!is.na(d$event)&!(d$event%in%c(0,1)))) stop("recurrance必须为0/1")
keep <- is.finite(d$time)&d$time>=0&!is.na(d$event)&rowSums(!is.finite(as.matrix(d[,pn,drop=FALSE])))==0
write.csv(data.frame(Original_N=original_n,Excluded_stage=excluded_stage_n,Stage_I_III_with_ID=nrow(cl),
                     Matched=nrow(d),Excluded_incomplete=sum(!keep),Analyzed=sum(keep)),
          file.path(cd,"Data_QC.csv"),row.names=FALSE)
write.csv(d[!keep,c("samp_id","stage_original","Stage","event","time"),drop=FALSE],
          file.path(cd,"Excluded_incomplete_patients.csv"),row.names=FALSE,na="")
d <- d[keep,,drop=FALSE]
if(nrow(d)<2||!any(d$event==1)) stop("患者不足或无事件")
stage_counts <- as.data.frame(table(factor(d$Stage,levels=c("I","II","III"))))
names(stage_counts) <- c("Stage","Analyzed_N")
write.csv(stage_counts,file.path(cd,"Analyzed_stage_counts.csv"),row.names=FALSE)
print(stage_counts)

## 4. 全队列拟合一次蛋白Cox模型，不包含Stage作为预测变量
formula_cox <- reformulate(pn,response="Surv(time,event)")
old_warn <- getOption("warn"); options(warn=2)
fit0 <- try(coxph(formula_cox,data=d,ties="efron",singular.ok=FALSE,x=TRUE,y=TRUE),silent=TRUE)
options(warn=old_warn)
if(inherits(fit0,"try-error")) {
  write.csv(data.frame(Message=as.character(fit0)),file.path(cd,"Model_failure.csv"),row.names=FALSE)
  stop("Cox拟合失败或出现警告，请查看Model_failure.csv")
}
if(any(!is.finite(coef(fit0)))) stop("Cox系数不稳定")
saveRDS(list(fit=fit0,proteins=genes,variables=pn,time_divisor=time_divisor),file.path(root,"Cox_model.rds"))
sm <- summary(fit0)
write.csv(data.frame(Variable=pn,Protein=genes,Coefficient=sm$coefficients[pn,"coef"],
                     HR=sm$conf.int[pn,"exp(coef)"],HR_CI_lower=sm$conf.int[pn,"lower .95"],
                     HR_CI_upper=sm$conf.int[pn,"upper .95"],P_value=sm$coefficients[pn,"Pr(>|z|)"]),
          file.path(cd,"Cox_coefficients.csv"),row.names=FALSE)

## 5. 全队列患者LP、事件概率及无事件生存概率
d$Cox_LP <- as.numeric(predict(fit0,newdata=d,type="lp",reference="sample"))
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

## 6. 全队列及Stage I、II、III分组
groups <- list(Overall=seq_len(nrow(d)))
for(g in c("I","II","III")) if(any(d$Stage==g)) groups[[paste0("Stage_",g)]] <- which(d$Stage==g)
result_rows <- list(); cal_rows <- list(); roc_rows <- list(); refit_rows <- list()

## 7. 表观评价、固定模型bootstrap CI、全队列内部验证
for(g in names(groups)) {
  dg <- d[groups[[g]],,drop=FALSE]; rocs <- list()
  modes <- if(g=="Overall") c("Apparent","Fixed","Internal") else c("Apparent","Fixed")
  
  for(mode in modes) {
    B <- if(mode=="Apparent") 1L else if(mode=="Fixed") B_ci else B_internal
    message(g," / ",mode)
    
    for(b in seq_len(B)) {
      fit <- fit0
      db <- if(mode=="Apparent") dg else dg[sample.int(nrow(dg),nrow(dg),replace=TRUE),,drop=FALSE]
      
      ## 仅Overall内部验证重新拟合Cox
      if(mode=="Internal") {
        old_warn <- getOption("warn"); options(warn=2)
        fit <- try(coxph(formula_cox,data=db,ties="efron",singular.ok=FALSE,x=TRUE,y=TRUE),silent=TRUE)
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
        lp <- as.numeric(predict(fit,newdata=z,type="lp",reference="sample"))
        bh <- basehaz(fit,centered=TRUE); censor_km <- survfit(Surv(time,1-event)~1,data=z)
        
        for(j in seq_along(years)) {
          y <- years[j]; cases <- z$event==1&z$time<=y; controls <- z$time>y
          a <- se <- bs <- NA_real_; roc <- NULL; p <- rep(NA_real_,nrow(z))
          
          ## 绝对事件风险，不外推至训练随访范围之外
          if(nrow(bh)&&max(bh$time)>=y) {
            kk <- which(bh$time<=y); h <- if(length(kk)) bh$hazard[max(kk)] else 0
            p <- if(h==0) rep(0,nrow(z)) else -expm1(-h*exp(lp))
            p[!is.finite(p)] <- NA_real_; p <- pmin(1,pmax(0,p))
          }
          
          ## Time-dependent AUC
          if(any(cases)&&any(controls)&&all(is.finite(lp))&&length(unique(lp))>1) {
            roc <- try(timeROC(T=z$time,delta=z$event,marker=lp,cause=1,weighting="marginal",
                               times=y,ROC=TRUE,iid=mode=="Apparent"),silent=TRUE)
            if(inherits(roc,"try-error")) roc <- try(timeROC(T=z$time,delta=z$event,marker=lp,cause=1,
                                                             weighting="marginal",times=y,ROC=TRUE,iid=FALSE),silent=TRUE)
            if(!inherits(roc,"try-error")) {
              pos <- match(y,roc$times); a <- as.numeric(roc$AUC[pos])
              if(mode=="Apparent"&&!is.null(roc$inference$vect_sd_1)) se <- as.numeric(roc$inference$vect_sd_1[pos])
            } else roc <- NULL
          }
          
          ## IPCW Brier：当前评价组估计删失分布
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
          
          result_rows[[length(result_rows)+1]] <- data.frame(Group=g,Mode=mode,Evaluation=stage,Bootstrap_ID=b,Year=y,
                                                             N=nrow(z),Total_events=sum(z$event==1),Events_by_time=sum(cases),Followed_beyond_time=sum(controls),
                                                             Censored_by_time=sum(z$event==0&z$time<=y),AUC=a,AUC_SE=se,Brier=bs)
          
          if(mode!="Apparent") next
          
          ## 表观ROC坐标
          rocs[as.character(y)] <- list(roc)
          if(!is.null(roc)&&is.finite(a)) {
            pos <- match(y,roc$times)
            roc_rows[[length(roc_rows)+1]] <- data.frame(Group=g,Year=y,FPR=roc$FP[,pos],TPR=roc$TP[,pos])
          }
          
          ## 分组KM表观校准：最多4组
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
            parts[[length(parts)+1]] <- data.frame(Group=g,Year=y,Bin=k,N=nrow(cz),
                                                   Events_by_time=sum(cz$event==1&cz$time<=y),Followed_beyond_time=sum(cz$time>y),
                                                   Predicted_risk=mean(p[ii]),Observed_risk=observed,Observed_lower=lower,Observed_upper=upper)
          }
          
          tab <- do.call(rbind,parts); cal_rows[[length(cal_rows)+1]] <- tab
          ok <- is.finite(tab$Predicted_risk)&is.finite(tab$Observed_risk)
          if(sum(ok)>=2) {
            pdf(file.path(pd,paste0("Calibration_",g,"_",y,"year.pdf")),width=6,height=6)
            plot(tab$Predicted_risk[ok],tab$Observed_risk[ok],xlim=c(0,1),ylim=c(0,1),
                 xlab=paste0("Predicted ",y,"-year event probability"),ylab=paste0("Observed ",y,"-year event probability (KM)"),
                 main=paste(g,paste0(y,"-year calibration")),pch=19,col=colors[j])
            abline(0,1,lty=2,col="grey60")
            okci <- ok&is.finite(tab$Observed_lower)&is.finite(tab$Observed_upper)
            segments(tab$Predicted_risk[okci],tab$Observed_lower[okci],tab$Predicted_risk[okci],tab$Observed_upper[okci],col=colors[j])
            text(tab$Predicted_risk[ok],tab$Observed_risk[ok],labels=paste0("n=",tab$N[ok]),pos=4,cex=.75); dev.off()
          }
        }
      }
      if(mode!="Apparent"&&b%%100==0) message(g," / ",mode,"：",b,"/",B)
    }
  }
  saveRDS(rocs,file.path(root,paste0("ROC_objects_",g,".rds")))
}

## 8. 汇总AUC、Brier及95% CI
raw <- do.call(rbind,result_rows); rownames(raw) <- NULL
metrics <- raw[raw$Mode=="Apparent",c("Group","Year","N","Total_events","Events_by_time","Followed_beyond_time","Censored_by_time","AUC","Brier")]
metrics$AUC_IF_CI_lower <- metrics$AUC_IF_CI_upper <- NA_real_
metrics$AUC_boot_CI_lower <- metrics$AUC_boot_CI_upper <- NA_real_
metrics$Brier_boot_CI_lower <- metrics$Brier_boot_CI_upper <- NA_real_
metrics$AUC_boot_valid <- metrics$AUC_boot_failed <- metrics$Brier_boot_valid <- metrics$Brier_boot_failed <- 0L

for(k in seq_len(nrow(metrics))) {
  g <- metrics$Group[k]; y <- metrics$Year[k]
  ap <- raw[raw$Mode=="Apparent"&raw$Group==g&raw$Year==y,,drop=FALSE]
  bt <- raw[raw$Mode=="Fixed"&raw$Group==g&raw$Year==y,,drop=FALSE]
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

## 9. 全队列及每个Stage的1、3、5年ROC叠加PDF
for(g in names(groups)) {
  rocs <- readRDS(file.path(root,paste0("ROC_objects_",g,".rds"))); available <- integer()
  for(j in seq_along(years)) {
    r <- rocs[[as.character(years[j])]]
    if(!is.null(r)&&is.finite(r$AUC[match(years[j],r$times)])) available <- c(available,j)
  }
  if(!length(available)) next
  pdf(file.path(pd,paste0("ROC_",g,"_1_3_5year.pdf")),width=6,height=6)
  first <- TRUE; labels <- character()
  for(j in available) {
    r <- rocs[[as.character(years[j])]]
    if(first) { plot(r,time=years[j],col=colors[j],lwd=2,title=FALSE); first <- FALSE }
    else plot(r,time=years[j],col=colors[j],lwd=2,add=TRUE)
    mt <- metrics[metrics$Group==g&metrics$Year==years[j],,drop=FALSE]
    lab <- sprintf("%d-year AUC = %.3f",years[j],mt$AUC)
    if(all(is.finite(c(mt$AUC_boot_CI_lower,mt$AUC_boot_CI_upper)))) lab <- paste0(lab,sprintf(" (%.3f-%.3f)",mt$AUC_boot_CI_lower,mt$AUC_boot_CI_upper))
    labels <- c(labels,lab)
  }
  abline(0,1,lty=2,col="grey60"); title(main=paste(g,"time-dependent ROC"))
  legend("bottomright",legend=labels,col=colors[available],lwd=2,bty="n",cex=.75); dev.off()
}

## 10. 全队列Stage I–III的bootstrap内部验证
internal_rows <- list()
for(y in years) {
  ap <- raw[raw$Mode=="Apparent"&raw$Group=="Overall"&raw$Year==y,,drop=FALSE]
  tr <- raw[raw$Mode=="Internal"&raw$Evaluation=="Train"&raw$Year==y,c("Bootstrap_ID","AUC","Brier"),drop=FALSE]
  te <- raw[raw$Mode=="Internal"&raw$Evaluation=="Test"&raw$Year==y,c("Bootstrap_ID","AUC","Brier"),drop=FALSE]
  pair <- merge(tr,te,by="Bootstrap_ID",suffixes=c("_train","_test"))
  pair$AUC_optimism <- pair$AUC_train-pair$AUC_test
  pair$Brier_optimism <- pair$Brier_test-pair$Brier_train
  av <- pair$AUC_optimism[is.finite(pair$AUC_optimism)]
  bv <- pair$Brier_optimism[is.finite(pair$Brier_optimism)]
  ma <- if(length(av)) mean(av) else NA_real_; mb <- if(length(bv)) mean(bv) else NA_real_
  internal_rows[[length(internal_rows)+1]] <- data.frame(Group="Overall_Stage_I_III",Year=y,Metric=c("AUC","Brier"),
                                                         Apparent=c(ap$AUC,ap$Brier),Estimated_optimism=c(ma,mb),Optimism_corrected=c(ap$AUC-ma,ap$Brier+mb),
                                                         Valid_bootstrap=c(length(av),length(bv)),Failed_bootstrap=c(B_internal-length(av),B_internal-length(bv)))
  write.csv(pair,file.path(cd,paste0("Internal_train_test_",y,"year.csv")),row.names=FALSE,na="")
}
internal_validation <- do.call(rbind,internal_rows)

## 11. CSV导出
write.csv(metrics,file.path(cd,"Stage_Metrics_all_1_3_5year.csv"),row.names=FALSE,na="")
for(y in years) write.csv(metrics[metrics$Year==y,,drop=FALSE],file.path(cd,paste0("Stage_Metrics_",y,"year.csv")),row.names=FALSE,na="")
write.csv(internal_validation,file.path(cd,"Overall_Bootstrap_internal_validation.csv"),row.names=FALSE,na="")
write.csv(raw,file.path(cd,"All_performance_raw.csv"),row.names=FALSE,na="")
write.csv(raw[raw$Mode=="Fixed",,drop=FALSE],file.path(cd,"Bootstrap_fixed_predictions_raw.csv"),row.names=FALSE,na="")
write.csv(raw[raw$Mode=="Internal",,drop=FALSE],file.path(cd,"Bootstrap_internal_raw.csv"),row.names=FALSE,na="")
if(length(refit_rows)) write.csv(do.call(rbind,refit_rows),file.path(cd,"Bootstrap_refit_log.csv"),row.names=FALSE)
if(length(roc_rows)) write.csv(do.call(rbind,roc_rows),file.path(cd,"ROC_coordinates.csv"),row.names=FALSE,na="")
if(length(cal_rows)) write.csv(do.call(rbind,cal_rows),file.path(cd,"Stage_Calibration_all_1_3_5year.csv"),row.names=FALSE,na="")

print(metrics); print(internal_validation)
if(any(metrics$AUC_boot_failed>.2*B_ci|metrics$Brier_boot_failed>.2*B_ci)||any(internal_validation$Failed_bootstrap>.2*B_internal))
  warning("部分bootstrap失败超过20%，请检查事件数、样本量和随访支持，并报告失败次数")
message("输出目录：",normalizePath(root,winslash="/",mustWork=FALSE))