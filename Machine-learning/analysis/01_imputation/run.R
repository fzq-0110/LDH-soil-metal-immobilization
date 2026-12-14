# Extracted from the executed server 01 script. See docs/provenance.md.
runtime <- Sys.getenv("LDH_RUNTIME_FILE")
if (!file.exists(runtime)) stop("Set LDH_RUNTIME_FILE to the bundled runtime.")
source(runtime, encoding = "UTF-8")

METAL <- LDH_getenv("LDH_METAL", "as")
RESULT_ROOT <- LDH_getenv("LDH_OUTPUT_ROOT", "results")
input_file <- Sys.getenv("LDH_INPUT_FILE")
sheet_name <- LDH_getenv("LDH_SHEET", "Sheet1")
OUTCOME_COL <- LDH_getenv("LDH_OUTCOME", "RR")
ARTICLE_COL <- LDH_getenv("LDH_ARTICLE_COL", "ID")

SENS <- list(
  enabled = TRUE,
  output_dir = file.path(RESULT_ROOT, "Imputation_Sensitivity", METAL),
  outcome = OUTCOME_COL,            # 由顶部 OUTCOME_COL 控制
  article_col = ARTICLE_COL,        # 由顶部 ARTICLE_COL 控制
  predictor_allowlist = c(
    "Synthesis_Method", "Intercalated_Ions", "Composite_Material_Type",
    "Divalent_Cation", "Trivalent_Cation", "Divalent_Trivalent",
    "Interlayer_Anion_Type", "Specific_Surface_Area", "Pore_Volume",
    "Average_Pore_Diameter", "Interlayer_Spacing", "Material_Concentration",
    "Initial_Concentration", "Initial_pH", "Experimental_Temperature",
    "Competing_Ions", "Reaction_Time", "Soil_Moisture"),
  # 除 18 个候选预测因子外，原始响应、CK/T、文献信息都不能作为 ML 自变量
  exclude_predictors = c("ID", "Article_ID", "First Author", "Location",
                         "HMs", "n", "ck", "ck_sd", "t", "t_sd", "DOI",
                         "RR", "IE", "Material", "Medium", "Case_ID",
                         "ValidationFlag", "Sample_ID", "Record_ID", "vi"),
  methods = c("hierarchical_author", "hierarchical_noauthor",
              "median_mode", "mean_mode", "mice_pmm"),
  run_complete_case_all = TRUE,
  run_key_observed_only = TRUE,
  key_observed_features = c("Average_Pore_Diameter", "Pore_Volume", "Initial_pH"),
  model_for_check = "rf",             # "rf" 或 "enet"；固定算法比较插补方法
  cv_folds = 5L,
  cv_repeats = 3L,
  bootstrap_B = 1000L,
  rf_trees = 500L,
  mice_maxit = 5L,
  # TRUE 只用来快速检验代码是否能跑，不能作为论文最终结果
  quick_check = LDH_flag("LDH_QUICK_CHECK", FALSE),
  seed = 20261121L
)
if (SENS$quick_check) {
  SENS$cv_repeats <- 1L
  SENS$bootstrap_B <- 50L
  SENS$rf_trees <- 100L
}

slog <- function(...) {
  msg <- paste0(..., collapse = "")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", msg, "\n", sep = "")
  if (dir.exists(SENS$output_dir))
    cat(msg, "\n", file=file.path(SENS$output_dir, "run_log.txt"), append=TRUE)
}

snum <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[!is.finite(x)] <- NA_real_
  x
}

smetric <- function(y, p) {
  ok <- is.finite(y) & is.finite(p)
  y <- as.numeric(y[ok]); p <- as.numeric(p[ok])
  if (length(y) < 2L) return(c(R2=NA_real_, RMSE=NA_real_, MAE=NA_real_))
  den <- sum((y - mean(y))^2)
  c(R2=if (den > 1e-12) 1 - sum((y-p)^2)/den else NA_real_,
    RMSE=sqrt(mean((y-p)^2)), MAE=mean(abs(y-p)))
}

# 空字符串也按缺失处理；非有限数值一律置为 NA，不直接改动用户原文件
sclean <- function(x) {
  x <- as.data.frame(x, check.names=FALSE, stringsAsFactors=FALSE)
  for (nm in names(x)) {
    if (is.factor(x[[nm]])) x[[nm]] <- as.character(x[[nm]])
    if (is.character(x[[nm]])) {
      z <- trimws(x[[nm]])
      z[z %in% c("", "NA", "N/A", "NaN", "NULL")] <- NA_character_
      x[[nm]] <- z
    }
    if (is.numeric(x[[nm]])) x[[nm]][!is.finite(x[[nm]])] <- NA_real_
  }
  x
}

smode <- function(x) {
  z <- as.character(x[!is.na(x)])
  if (!length(z)) return("Unknown")
  names(sort(table(z), decreasing=TRUE))[1]
}

# 训练集分组统计，应用到训练与新文献；未知文献/未知组回退到训练集全局值
sgroup_fill <- function(train, valid, feature, by) {
  if (!all(c(feature, by) %in% names(train))) return(list(train=train, valid=valid))
  ok <- !is.na(train[[feature]])
  for (b in by) ok <- ok & !is.na(train[[b]])
  if (!any(ok)) return(list(train=train, valid=valid))
  makekey <- function(dat) {
    out <- rep(NA_character_, nrow(dat))
    complete <- stats::complete.cases(dat[, by, drop=FALSE])
    if (any(complete))
      out[complete] <- do.call(paste, c(dat[complete,by,drop=FALSE], sep="\037"))
    out
  }
  keys <- makekey(train)
  tab <- split(train[[feature]][ok], keys[ok])
  look <- vapply(tab, stats::median, numeric(1), na.rm=TRUE)
  apply_one <- function(d) {
    idx <- which(is.na(d[[feature]]))
    if (length(idx)) {
      z <- unname(look[makekey(d)[idx]])
      good <- !is.na(z) & is.finite(z)
      if (any(good)) d[[feature]][idx[good]] <- z[good]
    }
    d
  }
  list(train=apply_one(train), valid=apply_one(valid))
}

# 使用训练集计算的一套规则插补，无论折内还是全量对照都复用该函数。
# MICE 使用 mice(ignore=...) 避免验证集参与插补模型系数估计；
# 仅对 NUMERIC PREDICTORS 做 PMM，分类变量使用训练众数。
sfit_apply <- function(train, valid=NULL, method, seed) {
  if (!method %in% SENS$methods) stop("未知插补方法: ",method)
  single <- is.null(valid)
  train <- sclean(train)
  if (single) valid <- train[FALSE,,drop=FALSE] else valid <- sclean(valid)
  stopifnot(identical(names(train), names(valid)))
  numeric_cols <- names(train)[vapply(train,is.numeric,logical(1))]
  categorical_cols <- setdiff(names(train), numeric_cols)
  # 插补只处理预测变量以及分组所需的分类信息，不改目标或文献编号
  blocked <- unique(c(SENS$exclude_predictors, SENS$outcome,
                      SENS$article_col, "First Author", "ID", "Article_ID"))
  num <- intersect(setdiff(numeric_cols, blocked),SENS$predictor_allowlist)
  cat_features <- intersect(setdiff(categorical_cols, blocked),SENS$predictor_allowlist)
  # 只对用于分组的 Material 和 First Author 做临时众数补齐：
  # 其他元信息保持不变，最终输出也不会被修改。
  group_keys <- intersect(c("Material", "Synthesis_Method", "First Author",
                             "Divalent_Cation", "Trivalent_Cation"), names(train))
  for (nm in unique(c(cat_features, group_keys))) {
    if (!is.character(train[[nm]])) next
    mv <- smode(train[[nm]])
    train[[nm]][is.na(train[[nm]])] <- mv
    if (nrow(valid)) valid[[nm]][is.na(valid[[nm]])] <- mv
  }
  # 删除训练集全缺失的预测变量：不能凭空假定缺失孔径为0
  all_na <- num[vapply(train[num],function(z) all(is.na(z)),logical(1))]
  if (length(all_na)) {
    slog("训练集中完全缺失的变量暂不插补：", paste(all_na,collapse=", "))
    num <- setdiff(num,all_na)
  }
  if (method == "mice_pmm" && length(num) < 2L &&
      anyNA(train[,num,drop=FALSE])) stop("MICE/PMM 至少需要2个数值型候选特征")
  if (method == "mice_pmm" && length(num) > 1L &&
      (any(vapply(train[num], anyNA, logical(1))) ||
       (nrow(valid)>0L && any(vapply(valid[num],anyNA,logical(1))))) ) {
    if (!requireNamespace("mice",quietly=TRUE)) stop("缺少 mice 包")
    train_n <- train[,num,drop=FALSE]
    valid_n <- valid[,num,drop=FALSE]
    both <- rbind(train_n,valid_n)
    # 对训练信息不足的列，PMM不可可靠估计；明确报错而不是伪装为MICE
    bad <- num[vapply(train_n,function(z) sum(!is.na(z))<4L,logical(1))]
    if (length(bad)) stop("MICE 的训练集有效值少于4个：",paste(bad,collapse=", "))
    pm <- mice::make.predictorMatrix(both)
    diag(pm) <- 0
    # 排除训练集中常量变量作为 PMM 的预测器
    const <- num[vapply(train_n,function(z) length(unique(z[!is.na(z)]))<2L,logical(1))]
    if (length(const)) pm[,const] <- 0
    meth <- setNames(rep("",length(num)),num)
    has_missing <- num[vapply(both,anyNA,logical(1))]
    meth[has_missing] <- "pmm"
    suppressWarnings({
      imp <- mice::mice(both, method=meth, predictorMatrix=pm,
                        ignore=c(rep(FALSE,nrow(train)),rep(TRUE,nrow(valid))),
                        m=1L, maxit=SENS$mice_maxit, seed=as.integer(seed),
                        printFlag=FALSE, remove.collinear=FALSE,
                        remove.constant=FALSE)
    })
    completed <- mice::complete(imp,1L)
    train[,num] <- completed[seq_len(nrow(train)),num,drop=FALSE]
    if (nrow(valid)) valid[,num] <- completed[nrow(train)+seq_len(nrow(valid)),num,drop=FALSE]
  } else if (method %in% c("hierarchical_author", "hierarchical_noauthor")) {
    physical <- intersect(c("Specific_Surface_Area", "Pore_Volume",
                            "Average_Pore_Diameter", "Interlayer_Spacing"),num)
    for (nm in physical) {
      z <- sgroup_fill(train,valid,nm,c("Material","Synthesis_Method"))
      train <- z$train;valid <- z$valid
    }
    if (method == "hierarchical_author") {
      experimental <- intersect(c("Material_Concentration", "Initial_Concentration",
                                  "Initial_pH", "Experimental_Temperature",
                                  "Reaction_Time", "Soil_Moisture"),num)
      for (nm in experimental) {
        z <- sgroup_fill(train,valid,nm,"First Author")
        train <- z$train;valid <- z$valid
      }
    }
    if ("Divalent_Trivalent" %in% num) {
      z <- sgroup_fill(train,valid,"Divalent_Trivalent",
                       c("Divalent_Cation","Trivalent_Cation"))
      train <- z$train;valid <- z$valid
    }
  }
  # 以上分组/PMM未解决的缺失：仅用原训练集可见的统计量回退。
  for (nm in num) {
    if (!anyNA(train[[nm]]) && (!nrow(valid) || !anyNA(valid[[nm]]))) next
    observed <- sclean(train)[[nm]]
    fval <- if(method == "mean_mode") mean(observed,na.rm=TRUE) else
      stats::median(observed,na.rm=TRUE)
    if (!is.finite(fval)) stop("变量无可用训练数据: ",nm)
    train[[nm]][is.na(train[[nm]])] <- fval
    if (nrow(valid)) valid[[nm]][is.na(valid[[nm]])] <- fval
  }
  # 不改动 ID、结果、CK、重复数等元数据原值
  list(train=train,valid=valid,all_na=all_na)
}

# 生成模型数据：在训练折学习分类水平；未知分类映射为 Other；
# 所有数值列中位数和哑变量均来自训练折，不从验证折估计编码。
sdesign <- function(tr,va, features) {
  ntr <- nrow(tr); nva <- nrow(va)
  A <- list(); B <- list()
  for (nm in features) {
    a <- tr[[nm]]; b <- va[[nm]]
    if (is.numeric(a)) {
      if (all(is.na(a))) next
      if (anyNA(a) || anyNA(b)) stop("设计矩阵仍有 NA：",nm)
      A[[nm]] <- as.numeric(a); B[[nm]] <- as.numeric(b)
    } else {
      a <- as.character(a); b <- as.character(b)
      levels_train <- sort(unique(a[!is.na(a)]))
      levels_train <- unique(c(levels_train,"Other"))
      a[!(a %in% levels_train)] <- "Other"
      b[!(b %in% levels_train)] <- "Other"
      for (lev in levels_train) {
        new_nm <- make.names(paste(nm,lev,sep="__"))
        A[[new_nm]] <- as.integer(a == lev)
        B[[new_nm]] <- as.integer(b == lev)
      }
    }
  }
  if (!length(A)) stop("没有可建模的特征")
  xtr <- as.data.frame(A,check.names=FALSE)
  xva <- as.data.frame(B,check.names=FALSE)
  names(xtr) <- make.unique(names(xtr)); names(xva) <- names(xtr)
  keep <- vapply(xtr,function(z) length(unique(z))>1L,logical(1))
  if (!any(keep)) stop("全部预测变量在训练折均为常数")
  X <- as.matrix(xtr[,keep,drop=FALSE]); V <- as.matrix(xva[,keep,drop=FALSE])
  storage.mode(X) <- "double";storage.mode(V) <- "double"
  list(train=X,valid=V)
}

sfolds <- function(ids,k,seed) {
  ids <- as.character(ids)
  ids[is.na(ids)] <- ""
  if (any(ids == "")) stop("Article_ID 有缺失或空值，不能进行文献级CV")
  groups <- unique(ids)
  if (length(groups) < 4L) stop("独立文献不足4篇，分组CV不稳定")
  k <- min(as.integer(k),length(groups)-1L)
  set.seed(seed)
  groups <- sample(groups)
  counts <- table(factor(ids,levels=groups))
  ord <- order(as.integer(counts),decreasing=TRUE)
  fold <- integer(length(groups)); load <- rep(0L,k)
  for (i in ord) {
    j <- which.min(load)
    fold[i] <- j
    load[j] <- load[j] + as.integer(counts[i])
  }
  names(fold) <- groups
  unname(fold[ids])
}

spredict <- function(X,V,y,seed) {
  if (SENS$model_for_check == "rf") {
    if (!requireNamespace("randomForest",quietly=TRUE))
      stop("缺少 randomForest；运行 install.packages('randomForest')")
    set.seed(seed)
    fit <- randomForest::randomForest(x=X,y=y,ntree=SENS$rf_trees,
                                     mtry=max(1L,floor(sqrt(ncol(X)))))
    return(as.numeric(stats::predict(fit,newdata=V)))
  }
  if (SENS$model_for_check == "enet") {
    if (!requireNamespace("glmnet",quietly=TRUE))
      stop("缺少 glmnet；运行 install.packages('glmnet')")
    # 固定alpha/lambda：这是插补方案的控制变量对比，而非正式模型调优
    fit <- glmnet::glmnet(x=X,y=y,alpha=0.5,lambda=0.01,
                          standardize=TRUE,intercept=TRUE)
    return(as.numeric(stats::predict(fit,newx=V,s=0.01)))
  }
  stop("model_for_check 只支持 rf 或 enet")
}

sbootstrap <- function(pred_df,B,seed) {
  groups <- unique(as.character(pred_df$Article_ID))
  if (length(groups)<4L) return(data.frame())
  set.seed(seed)
  mat <- matrix(NA_real_,nrow=B,ncol=3,dimnames=list(NULL,c("R2","RMSE","MAE")))
  for (i in seq_len(B)) {
    drawn <- sample(groups,length(groups),replace=TRUE)
    sel <- unlist(lapply(drawn,function(g) which(pred_df$Article_ID==g)),use.names=FALSE)
    mat[i,] <- smetric(pred_df$Observed[sel],pred_df$Predicted[sel])
  }
  do.call(rbind,lapply(colnames(mat), function(nm) {
    v <- mat[,nm]; v <- v[is.finite(v)]
    data.frame(Metric=nm,B_valid=length(v),
               CI_low=if(length(v)) unname(stats::quantile(v,.025)) else NA_real_,
               CI_high=if(length(v)) unname(stats::quantile(v,.975)) else NA_real_)
  }))
}

# 导出文件：所有数字来自实际运行，绝不把失败的 MICE 静默当中位数
sexport <- function(path,sheets) {
  sheets <- sheets[vapply(sheets,function(z) is.data.frame(z)&&ncol(z)>0,logical(1))]
  if (!length(sheets)) return(invisible(NULL))
  names(sheets) <- make.unique(substr(names(sheets),1L,31L))
  openxlsx::write.xlsx(sheets,file=path,overwrite=TRUE)
  slog("导出：",path)
}

run_imputation_sensitivity <- function(raw_data) {
  if (!SENS$enabled) return(invisible(NULL))
  dir.create(SENS$output_dir,recursive=TRUE,showWarnings=FALSE)
  LDH_init_cache(SENS$output_dir, input_file, list(SENS=SENS,archive="01_foldwise_imputation_sensitivity",
                  sheet=sheet_name,outcome=OUTCOME_COL,article=ARTICLE_COL))
  d <- sclean(raw_data)
  if (!SENS$outcome %in% names(d)) stop("未找到结果列：",SENS$outcome)
  if (!SENS$article_col %in% names(d)) stop("未找到文献列：",SENS$article_col)
  d[[SENS$outcome]] <- snum(d[[SENS$outcome]])
  # 只用原始数据报告缺失；输入已插补则无法恢复 NA
  miss <- data.frame(Variable=names(d),
                     Missing_N=vapply(d,function(z) sum(is.na(z)),integer(1)),
                     N=nrow(d),stringsAsFactors=FALSE)
  miss$Missing_Pct <- 100 * miss$Missing_N / miss$N
  miss$Type <- vapply(d,function(z)class(z)[1],character(1))
  miss <- miss[order(-miss$Missing_Pct),]
  y <- d[[SENS$outcome]]
  if (all(!is.na(d))) warning("输入数据没有缺失值，无法进行真实插补敏感性分析")
  if (sum(!is.finite(y))>0L) slog("因变量有缺失，模型对照时将排除相应行；不会插补IE/RR")
  sexport(file.path(SENS$output_dir,"01_Missingness.xlsx"),list(Missingness=miss))

  methods <- unique(SENS$methods)
  errors <- list()
  if (!SENS$model_for_check %in% c("rf","enet")) stop("无效的模型族")
  ok <- is.finite(d[[SENS$outcome]]) & !is.na(d[[SENS$article_col]]) &
        trimws(as.character(d[[SENS$article_col]]))!=""
  d <- d[ok,,drop=FALSE]
  if(length(unique(d[[SENS$article_col]]))<4L)
    stop("独立文献不足4篇，无法开展文献级交叉验证")
  # 仅允许候选预测因子，防止 ID/CK/t/响应变量派生列进入模型
  predictors <- intersect(SENS$predictor_allowlist,names(d))
  predictors <- setdiff(predictors,c(SENS$exclude_predictors,SENS$outcome,SENS$article_col))
  predictors <- predictors[vapply(d[predictors],function(z)is.numeric(z)||is.character(z),logical(1))]
  predictors <- predictors[vapply(d[predictors],function(z)any(!is.na(z)),logical(1))]
  if(!length(predictors)) stop("没有符合条件的候选预测因子")
  slog("固定模型：",SENS$model_for_check,"；文献数：",
       length(unique(d[[SENS$article_col]])),"；观测数：",nrow(d))
  slog("候选变量：",paste(predictors,collapse=", "))

  cv_methods <- c(methods,
                  if (SENS$run_key_observed_only) "key_observed_only",
                  if (SENS$run_complete_case_all) "complete_case_all")
  # Each (repeat, fold, imputation strategy) is independent once folds are fixed.
  # Explicit per-task seeds maintain reproducibility irrespective of scheduling.
  fold_assignments <- lapply(seq_len(SENS$cv_repeats),function(rp)
    sfolds(d[[SENS$article_col]],SENS$cv_folds,SENS$seed+rp))
  tasks <- expand.grid(Repeat=seq_len(SENS$cv_repeats),
                       Fold=seq_len(min(SENS$cv_folds,length(unique(d[[SENS$article_col]]))-1L)),
                       Method=cv_methods,stringsAsFactors=FALSE)
  tasks <- tasks[vapply(seq_len(nrow(tasks)),function(i)
    tasks$Fold[i] %in% fold_assignments[[tasks$Repeat[i]]],logical(1)),,drop=FALSE]
  task_error <- function(rp,k,met,stage,msg) list(
    error=data.frame(Stage=paste0(stage,"_repeat",rp,"_fold",k),Method=met,
                     Error=msg,stringsAsFactors=FALSE),metric=NULL,pred=NULL)
  compute_one <- function(rp,k,met) {
    assignment <- fold_assignments[[rp]]
    tr_idx <- which(assignment!=k);va_idx <- which(assignment==k)
    train <- d[tr_idx,,drop=FALSE];valid <- d[va_idx,,drop=FALSE]
    tr_work <- train;va_work <- valid
    if (met %in% c("key_observed_only", "complete_case_all")) {
      require_features <- if (met=="complete_case_all") predictors else
        intersect(SENS$key_observed_features,predictors)
      if (!length(require_features)) return(task_error(rp,k,met,"filter",
        "没有找到关键变量，无法执行观测值子集分析"))
      tr_work <- train[stats::complete.cases(train[,require_features,drop=FALSE]),,drop=FALSE]
      va_work <- valid[stats::complete.cases(valid[,require_features,drop=FALSE]),,drop=FALSE]
      if (nrow(tr_work)<10L || nrow(va_work)<2L ||
          length(unique(tr_work[[SENS$article_col]]))<3L)
        return(task_error(rp,k,met,"filter","完整病例不足；该检验未通过"))
    }
    base_method <- if (met %in% c("key_observed_only","complete_case_all"))
      "median_mode" else met
    ans <- tryCatch(sfit_apply(tr_work,va_work,method=base_method,
                   seed=SENS$seed+rp*1000L+k*100L+match(met,cv_methods)),
                   error=function(e)e)
    if (inherits(ans,"error")) return(task_error(rp,k,met,"impute",conditionMessage(ans)))
    available <- setdiff(predictors,ans$all_na)
    ds <- tryCatch(sdesign(ans$train,ans$valid,available),error=function(e)e)
    if (inherits(ds,"error")) return(task_error(rp,k,met,"design",conditionMessage(ds)))
    pr <- tryCatch(spredict(ds$train,ds$valid,
               y=as.numeric(tr_work[[SENS$outcome]]),
               seed=SENS$seed+rp*1000L+k),error=function(e)e)
    if (inherits(pr,"error")) return(task_error(rp,k,met,"fit",conditionMessage(pr)))
    obs <- as.numeric(va_work[[SENS$outcome]])
    m <- smetric(obs,pr)
    list(error=NULL,
      metric=data.frame(Method=met,Repeat=rp,Fold=k,
        N_Train_Article=length(unique(tr_work[[SENS$article_col]])),
        N_Valid_Article=length(unique(va_work[[SENS$article_col]])),
        N_Train=nrow(tr_work),N_Valid=nrow(va_work),
        R2=m[["R2"]],RMSE=m[["RMSE"]],MAE=m[["MAE"]]),
      pred=data.frame(Method=met,Repeat=rp,Fold=k,
        Article_ID=as.character(va_work[[SENS$article_col]]),
        Row_ID=as.integer(rownames(va_work)),Observed=obs,Predicted=pr))
  }
  run_task <- function(i) {
    rp <- tasks$Repeat[i];k <- tasks$Fold[i];met <- tasks$Method[i]
    key <- sprintf("cv_r%02d_f%02d_%s",rp,k,met)
    tryCatch(LDH_cache_eval(key,compute_one(rp,k,met),
      validate=function(x)is.list(x)&&is.null(x$error)&&
        is.data.frame(x$metric)&&is.data.frame(x$pred)),
      error=function(e)task_error(rp,k,met,"task",conditionMessage(e)))
  }
  jobs <- seq_len(nrow(tasks))
  workers <- min(length(jobs),LDH_int("LDH_WORKERS",4L))
  can_fork <- identical(Sys.info()[["sysname"]],"Linux") &&
    LDH_flag("LDH_PARALLEL_IMPUTATION",TRUE) && workers>1L
  slog("插补CV任务总数: ",length(jobs),"；Fork并行：",can_fork,
       "；进程数：",if(can_fork)workers else 1L)
  if (can_fork) {
    task_results <- parallel::mclapply(jobs,run_task,mc.cores=workers,
                                      mc.preschedule=FALSE,mc.set.seed=FALSE)
  } else task_results <- lapply(jobs,run_task)
  all_pred <- lapply(task_results,function(z)if(is.list(z))z$pred else NULL)
  all_pred <- Filter(Negate(is.null),all_pred)
  fold_metrics <- lapply(task_results,function(z)if(is.list(z))z$metric else NULL)
  fold_metrics <- Filter(Negate(is.null),fold_metrics)
  for (z in task_results) if (is.list(z) && !is.null(z$error))
    errors[[length(errors)+1L]] <- z$error
  slog("文献分组插补敏感性 CV 所有任务完成，已分任务缓存")
  fdf <- if(length(fold_metrics))do.call(rbind,fold_metrics) else data.frame()
  pdf <- if(length(all_pred))do.call(rbind,all_pred) else data.frame()
  summary <- list();boots <- list()
  if (nrow(pdf)) {
    for (method in unique(pdf$Method)) {
      for (rp in sort(unique(pdf$Repeat))) {
        z <- pdf[pdf$Method==method & pdf$Repeat==rp,,drop=FALSE]
        # 不完整折不得与完整模型直接比较，应在表中报告完整覆盖率
        m <- smetric(z$Observed,z$Predicted)
        summary[[length(summary)+1L]] <- data.frame(
          Method=method,Repeat=rp,N_Predictions=nrow(z),
          N_Articles=length(unique(z$Article_ID)),
          Coverage_Pct=100*nrow(z)/nrow(d),
          R2=m[["R2"]],RMSE=m[["RMSE"]],MAE=m[["MAE"]])
      }
      # Cluster bootstrap 使用第一轮完整 OOF 预测；此处评估固定算法与插补策略
      z <- pdf[pdf$Method==method & pdf$Repeat==1L,,drop=FALSE]
      if(nrow(z)==nrow(d) && length(unique(z$Row_ID))==nrow(d)) {
        b <- sbootstrap(z,SENS$bootstrap_B,SENS$seed)
        if(nrow(b)) {b$Method <- method; boots[[length(boots)+1L]] <- b}
      }
    }
  }
  sumdf <- if(length(summary))do.call(rbind,summary) else data.frame()
  bootdf <- if(length(boots))do.call(rbind,boots) else data.frame()
  sexport(file.path(SENS$output_dir,"04_Foldwise_ArticleGrouped_ML_Sensitivity.xlsx"),
          list(Fold_Metrics=fdf,Repeated_Pooled_Metrics=sumdf,
               Article_Cluster_Bootstrap=bootdf,OOF_Predictions=pdf))
  if (nrow(sumdf)) {
    tmp <- aggregate(sumdf[,c("R2","RMSE","MAE"),drop=FALSE],
                     by=list(Method=sumdf$Method),FUN=function(z)mean(z,na.rm=TRUE))
    tmp$Min_Coverage_Pct <- vapply(tmp$Method,function(m)
      min(sumdf$Coverage_Pct[sumdf$Method==m]),numeric(1))
    sexport(file.path(SENS$output_dir,"05_ML_Sensitivity_Summary.xlsx"),list(Summary=tmp))
    if (requireNamespace("ggplot2",quietly=TRUE)) {
      p <- ggplot2::ggplot(sumdf,ggplot2::aes(x=Method,y=RMSE)) +
        ggplot2::geom_boxplot(outlier.shape=NA,fill="grey85") +
        ggplot2::geom_point(position=ggplot2::position_jitter(width=.1,height=0),size=2) +
        ggplot2::coord_flip() + ggplot2::theme_bw(base_size=11) +
        ggplot2::labs(x="Imputation strategy",y="Grouped OOF RMSE",
                      title="Sensitivity to missing-data handling")
      ggplot2::ggsave(file.path(SENS$output_dir,"06_Imputation_Sensitivity_RMSE.png"),
                      p,width=9,height=5,dpi=300)
      ggplot2::ggsave(file.path(SENS$output_dir,"06_Imputation_Sensitivity_RMSE.pdf"),
                      p,width=9,height=5)
    }
  }
  if (length(errors)) sexport(file.path(SENS$output_dir,"07_Errors.xlsx"),
                              list(Errors=do.call(rbind,errors)))
  writeLines(c(
    "插补敏感性分析说明 / Notes",
    "1. 该入口直接从未插补数据进行文献分组验证。",
    "2. Foldwise CV 的每一折只从训练论文估计分组中位数/全局统计量/PMM。",
    "3. MICE 使用 ignore=TRUE 标记验证行；单次完成数据不等于按 Rubin 规则汇总多重插补模型。",
    "4. 该模块的 RF/ENET 是固定超参数参考模型，仅隔离研究插补策略的敏感性。",
    "   不能替代正式模型的嵌套CV、贝叶斯调参、SHAP和独立测试评估。",
    "5. hierarchical_author 仍然可能引入作者特异结构，应以 noauthor/median 作稳健对照。",
    "6. 由原始 CK、t、SD、ID 等推导或识别结果的信息不参与机器学习预测。",
    "7. 对于训练折完全缺失的特征，模型舍弃该列并记录；不能无依据地置零。",
    "7a. complete_case_all 为所有预测因子完整病例，key_observed_only 仅要求APD/PV/pH原始观测。",
    "7b. 两种完整病例子集可能数量不同，查看 Coverage_Pct，不能与全样本R2直接作配对检验。",
    "8. 请提供已确定纳入范围的原始工作簿。",
    "9. 插补后分布的改变不是插补正确性的直接证据；应结合后续模型性能和缺失机制讨论。",
    "10. 第一轮OOF文献聚类Bootstrap反映预测误差的不确定性，不能代替多次重新调参的Bootstrap。"
  ),con=file.path(SENS$output_dir,"README_Results.txt"))
  capture.output(utils::sessionInfo(),file=file.path(SENS$output_dir,"sessionInfo.txt"))
  invisible(list(missingness=miss,model_predictions=pdf,
                 model_summary=sumdf,errors=errors))
}

sensitivity_results <- run_imputation_sensitivity(readxl::read_excel(input_file, sheet = sheet_name))
