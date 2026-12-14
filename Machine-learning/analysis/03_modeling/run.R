# ============================================================================
# LDHs ML MAJOR REVISION | VERSION A: article-grouped, fold-local preprocessing
# Based on 代码-0111-导出10折交叉验证数据-0608-1115.txt
# IMPORTANT: Supply the UNIMPUTED soil-only As/Cd/Pb training dataset.
# The 21 co-contamination cases and ALL observations from their 17 source
# publications must already be removed. NO validation-case withholding here.
# Fitted imputers/encoders/scalers and all tuning are strictly inside CV folds.
# R 4.4+ recommended. Each metal runs separately, as in the original code.
# ============================================================================

# Server runtime helpers (use run_server.sh, or set LDH_RUNTIME_FILE manually).
runtime_file <- Sys.getenv("LDH_RUNTIME_FILE", unset="")
if (!nzchar(runtime_file)) {
  script_args <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
  runtime_file <- file.path(if (length(script_args)) dirname(normalizePath(sub("^--file=", "", script_args[1]), mustWork=FALSE)) else getwd(), "server_runtime.R")
}
if (!file.exists(runtime_file)) stop("找不到 server_runtime.R: ",runtime_file)
source(runtime_file, encoding="UTF-8")

# --------------------------- USER SETTINGS / 用户自定义路径 ------------------
METAL <- LDH_getenv("LDH_METAL", "as")            # 分别运行 as / cd / pb
INPUT_ROOT <- LDH_getenv("LDH_INPUT_ROOT", file.path(getwd(), "data"))
RESULT_ROOT <- LDH_getenv("LDH_OUTPUT_ROOT", file.path(getwd(), "results"))
CFG <- list(
  # [输入] 未插补 Soil-only 数据，而不是 0-插补/ 中的已插补文件
  input_file = LDH_getenv("LDH_INPUT_FILE", file.path(INPUT_ROOT, paste0(METAL,"-soil_only.xlsx"))),
  sheet_name = LDH_getenv("LDH_SHEET", "Sheet1"),            # 可改成 1 或其他工作表名称
  # [输出] 严格版结果独立文件夹，避免覆盖旧流程输出
  output_dir = file.path(RESULT_ROOT, METAL),
  outcome = LDH_getenv("LDH_OUTCOME", "RR"),                  # 输入是 IE 列则改成 "IE"
  article_col = LDH_getenv("LDH_ARTICLE_COL", "ID"),             # 独立论文编号；必须在原始Excel中存在
  exclude_cols = c("ID", "Article_ID", "First Author", "Location", "HMs",
                   "n", "ck", "ck_sd", "t", "t_sd", "DOI", "Medium",
                   "IE", "RR", "Case_ID", "ValidationFlag"),
  forced_predictors = c("Experimental_Temperature", "Competing_Ions"),
  test_group_fraction = 0.20,
  inner_folds = 5,
  outer_folds = 5,
  outer_repeats = 3,
  models = c("Elastic_Net", "Random_Forest", "XGBoost", "LightGBM",
             "GBDT", "SVM_RBF", "MARS", "KNN", "GPR_Radial", "Linear_Regression"),
  selection_metric = "RMSE",       # 由交叉验证选模型，不按独立测试集R2选
  bayes_init_points = 6,
  bayes_iterations = 12,
  bootstrap_B = 2000,
  run_nested = TRUE, run_bootstrap = TRUE, run_learning_curve = TRUE,
  run_null_test = TRUE, run_imputation_sensitivity = TRUE,
  permutation_B = 499,
  permutation_mode = "within_article",
  learning_fractions = c(.35, .50, .65, .80, 1),
  learning_repeats = 5,
  imp_repeats = 30,
  compute_shap = TRUE,
  shap_background_n = 100, shap_explain_n = 100, shap_nsim = 40,
  sensitivity_methods = c("median", "mean", "knn"),
  sensitivity_key_vars = c("Average_Pore_Diameter", "Pore_Volume", "Initial_pH"),
  run_mice_sensitivity = FALSE,
  mice_m = 5,
  mice_maxit = 10,
  seed = 42,
  quick_check = LDH_flag("LDH_QUICK_CHECK", FALSE)  # 正式FALSE；测试时用LDH_QUICK_CHECK=1
)
# ---------------------------------------------------------------------------
if (CFG$quick_check) {
  CFG$outer_repeats <- 1; CFG$outer_folds <- 3; CFG$inner_folds <- 3
  CFG$bayes_init_points <- 2; CFG$bayes_iterations <- 2
  CFG$bootstrap_B <- 50; CFG$permutation_B <- 19
  CFG$learning_repeats <- 1; CFG$imp_repeats <- 3
}
# ----------------------------------------------------------------------------
# Preserve analysis settings, but enable reproducible caret resampling and cache.
# LDH_PARALLEL=1 / LDH_WORKERS=4; native threading is controlled by shell.

req <- c("readxl", "writexl", "caret", "recipes", "rBayesianOptimization",
         "randomForest", "xgboost", "gbm", "glmnet", "earth", "kernlab",
         "kknn", "ggplot2", "dplyr", "tidyr")
missing_pkgs <- req[!vapply(req, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_pkgs)) stop("Install required R packages: ", paste(missing_pkgs, collapse=", "))
if ("LightGBM" %in% CFG$models && !requireNamespace("lightgbm", quietly=TRUE)) {
  warning("LightGBM is unavailable; it will be SKIPPED, not silently replaced.")
  CFG$models <- setdiff(CFG$models, "LightGBM")
}
set.seed(CFG$seed)
dir.create(CFG$output_dir, recursive=TRUE, showWarnings=FALSE)
LDH_init_cache(CFG$output_dir, CFG$input_file, CFG)
LDH_start_parallel()
log_file <- file.path(CFG$output_dir, "analysis_log.txt")
logmsg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse=""))
  cat(z, "\n"); cat(z, "\n", file=log_file, append=TRUE)
}
write_csv <- function(x, name) utils::write.csv(x, file.path(CFG$output_dir, name), row.names=FALSE, na="")
write_plot <- function(p, name, w=8, h=5) {
  ggplot2::ggsave(file.path(CFG$output_dir, paste0(name,".png")), p, width=w, height=h, dpi=300)
  ggplot2::ggsave(file.path(CFG$output_dir, paste0(name,".pdf")), p, width=w, height=h)
}
metric <- function(y, p) {
  ok <- is.finite(y) & is.finite(p); y <- as.numeric(y[ok]); p <- as.numeric(p[ok])
  if (!length(y)) return(c(R2=NA_real_, RMSE=NA_real_, MAE=NA_real_))
  sst <- sum((y-mean(y))^2)
  c(R2=if (sst > 1e-12) 1-sum((y-p)^2)/sst else NA_real_,
    RMSE=sqrt(mean((y-p)^2)), MAE=mean(abs(y-p)))
}
# Publication-balanced deterministic folds; all rows from same Article_ID stay together.
make_folds <- function(id, k, seed) {
  id <- as.character(id); groups <- unique(id)
  if (length(groups) < 3) stop("Need at least 3 independent publications")
  k <- min(k, length(groups))
  set.seed(seed); groups <- sample(groups)
  ng <- as.integer(table(factor(id, levels=groups)))
  ord <- order(ng, decreasing=TRUE)
  loads <- rep(0L,k); assignments <- integer(length(groups))
  for (j in ord) { f <- which.min(loads); assignments[j] <- f; loads[f] <- loads[f]+ng[j] }
  names(assignments) <- groups
  lapply(seq_len(k), function(f) which(id %in% names(assignments)[assignments==f]))
}
make_control <- function(id, k, seed) {
  fo <- make_folds(id,k,seed)
  idx_out <- lapply(fo, as.integer)
  idx <- lapply(fo, function(x) setdiff(seq_along(id),x))
  names(idx) <- names(idx_out) <- paste0("PublicationFold",seq_along(fo))
  caret::trainControl(method="cv", index=idx, indexOut=idx_out,
     returnResamp="final", savePredictions="final",
     allowParallel=(requireNamespace("foreach", quietly=TRUE) && foreach::getDoParWorkers()>1L),
     seeds=LDH_cv_seeds(length(fo),seed+31000L),
     summaryFunction=function(data, lev=NULL, model=NULL) {
       # Self-contained: PSOCK worker does not need a global metric() helper.
       obs <- as.numeric(data$obs); pred <- as.numeric(data$pred)
       keep <- is.finite(obs) & is.finite(pred);obs <- obs[keep];pred <- pred[keep]
       den <- sum((obs-mean(obs))^2)
       c(RMSE=sqrt(mean((obs-pred)^2)),
         Rsquared=if(is.finite(den) && den>1e-12)1-sum((obs-pred)^2)/den else NA_real_,
         MAE=mean(abs(obs-pred)))
     })
}
# This unprepped recipe is re-prepped by caret separately in EVERY resample.
mk_recipe <- function(df, strategy="median") {
  rec <- recipes::recipe(stats::as.formula(paste(CFG$outcome,"~ .")), data=df)
  rec <- recipes::step_string2factor(rec, recipes::all_nominal_predictors())
  rec <- recipes::step_unknown(rec, recipes::all_nominal_predictors(), new_level="Missing")
  rec <- recipes::step_novel(rec, recipes::all_nominal_predictors(), new_level="Novel")
  rec <- recipes::step_other(rec, recipes::all_nominal_predictors(), threshold=.01, other="Other")
  if (strategy=="median") rec <- recipes::step_impute_median(rec, recipes::all_numeric_predictors())
  else if (strategy=="mean") rec <- recipes::step_impute_mean(rec, recipes::all_numeric_predictors())
  else if (strategy=="knn") rec <- recipes::step_impute_knn(rec, recipes::all_predictors(), neighbors=5)
  else stop("Unknown imputation strategy: ",strategy)
  rec <- recipes::step_normalize(rec, recipes::all_numeric_predictors())
  rec <- recipes::step_dummy(rec, recipes::all_nominal_predictors(), one_hot=TRUE)
  recipes::step_zv(rec, recipes::all_predictors())
}
caret_methods <- c(Elastic_Net="glmnet", Random_Forest="rf", XGBoost="xgbTree",
                  GBDT="gbm", SVM_RBF="svmRadial", MARS="earth",
                  KNN="knn", GPR_Radial="gaussprRadial", Linear_Regression="lm")
model_args <- function(name) {
  if (name=="Random_Forest") return(list(ntree=500, importance=TRUE))
  if (name=="XGBoost") return(list(verbosity=0, lambda=1, alpha=.5, nthread=1L))
  if (name=="GBDT") return(list(verbose=FALSE, distribution="gaussian"))
  list()
}
# BOpt always evaluates candidates using the SAME grouped inner folds and
# a recipe that is fitted solely within each inner training fold.
train_caret_model <- function(name, df, groups, seed, strategy="median",
                              fixed_tune=NULL, use_bayes=TRUE, k=CFG$inner_folds) {
  stopifnot(name %in% names(caret_methods))
  control <- if (!is.null(fixed_tune) || (name=="Linear_Regression" && !use_bayes))
    caret::trainControl(method="none") else make_control(groups,k,seed)
  method <- unname(caret_methods[name]); recipe <- mk_recipe(df,strategy)
  extras <- model_args(name)
  fit_once <- function(grid=NULL, tuneLength=NULL, trControl=control) {
    args <- c(list(x=recipe, data=df, method=method, trControl=trControl,
                   metric="RMSE", maximize=FALSE), extras)
    if (!is.null(grid)) args$tuneGrid <- grid
    if (!is.null(tuneLength)) args$tuneLength <- tuneLength
    do.call(caret::train,args)
  }
  if (!is.null(fixed_tune)) {
    return(fit_once(grid=if (name=="Linear_Regression") NULL else fixed_tune,
                    trControl=caret::trainControl(method="none")))
  }
  if (use_bayes && name %in% c("Random_Forest","XGBoost")) {
    p_est <- ncol(df)-1L
    # Model-matrix feature count may be higher; validation catches invalid mtry.
    if (name=="Random_Forest") {
      bounds <- list(mtry=c(1,max(2,min(60,4*p_est))))
      objective <- function(mtry) {
        g <- data.frame(mtry=max(1L,as.integer(round(mtry))))
        fit <- tryCatch(fit_once(grid=g), error=function(e) NULL)
        score <- if (is.null(fit)) -1e5 else -min(fit$results$RMSE,na.rm=TRUE)
        list(Score=if (is.finite(score)) score else -1e5)
      }
    } else {
      bounds <- list(max_depth=c(2,8), eta=c(.02,.25), gamma=c(0,3),
                     colsample_bytree=c(.6,1), min_child_weight=c(1,10),
                     subsample=c(.6,1))
      objective <- function(max_depth,eta,gamma,colsample_bytree,min_child_weight,subsample) {
        grid <- data.frame(nrounds=150L,max_depth=as.integer(round(max_depth)),eta=eta,
                           gamma=gamma,colsample_bytree=colsample_bytree,
                           min_child_weight=min_child_weight,subsample=subsample)
        fit <- tryCatch(fit_once(grid=grid),error=function(e) NULL)
        score <- if (is.null(fit)) -1e5 else -min(fit$results$RMSE,na.rm=TRUE)
        list(Score=if(is.finite(score)) score else -1e5)
      }
    }
    opt <- tryCatch(rBayesianOptimization::BayesianOptimization(
      FUN=objective,bounds=bounds,init_points=CFG$bayes_init_points,
      n_iter=CFG$bayes_iterations,acq="ucb",verbose=0),error=function(e) {
        logmsg("BOpt failure for ",name,": ",conditionMessage(e)); NULL
      })
    if (!is.null(opt)) {
      p <- opt$Best_Par
      grid <- if (name=="Random_Forest") data.frame(mtry=as.integer(round(p[["mtry"]])))
      else data.frame(nrounds=150L,max_depth=as.integer(round(p[["max_depth"]])),
                      eta=p[["eta"]],gamma=p[["gamma"]],
                      colsample_bytree=p[["colsample_bytree"]],
                      min_child_weight=p[["min_child_weight"]],subsample=p[["subsample"]])
      fit <- fit_once(grid=grid); attr(fit,"BayesHistory") <- opt$History
      return(fit)
    }
  }
  if (name=="Elastic_Net") return(fit_once(grid=expand.grid(alpha=c(0,.25,.5,.75,1),
                                                             lambda=10^seq(-3,0,length.out=15))))
  if (name=="Linear_Regression") return(fit_once())
  if (name=="MARS") return(fit_once(grid=expand.grid(degree=c(1,2),nprune=c(5,10,20,30))))
  fit_once(tuneLength=6)
}
# LightGBM is handled explicitly, using the same strict within-fold recipe.
# No lgb.cv(nfold=...) is used because that would split observations, not articles.
lgb_fixed_fit <- function(df, params, nrounds, strategy="median",seed=42) {
  pre <- recipes::prep(mk_recipe(df,strategy), training=df, retain=TRUE)
  x <- recipes::bake(pre,new_data=df)
  feature_names <- setdiff(names(x), CFG$outcome)
  mat <- as.matrix(x[,feature_names,drop=FALSE]); storage.mode(mat) <- "double"
  set.seed(seed)
  booster <- lightgbm::lgb.train(params=params,
       data=lightgbm::lgb.Dataset(mat,label=df[[CFG$outcome]]),
       nrounds=nrounds,verbose=-1)
  structure(list(booster=booster,prep=pre,features=feature_names,
                 params=params,nrounds=nrounds),class="LDH_LGB")
}
predict_fit <- function(fit, newdata) {
  if (inherits(fit,"LDH_LGB")) {
    x <- recipes::bake(fit$prep,new_data=newdata)
    m <- as.matrix(x[,fit$features,drop=FALSE]); storage.mode(m) <- "double"
    return(as.numeric(predict(fit$booster,m)))
  }
  as.numeric(stats::predict(fit,newdata=newdata))
}
lgb_tune <- function(df,groups,seed,strategy="median",k=CFG$inner_folds,
                     fixed=NULL) {
  if (!is.null(fixed)) return(lgb_fixed_fit(df,fixed$params,fixed$nrounds,strategy,seed))
  folds <- make_folds(groups,k,seed)
  # Cache only within the current optimization: the training/validation split
  # and fold-local recipe do not depend on Bayesian candidate hyperparameters.
  # Data never cross folds. This avoids repeating MICE/recipe/dummy/scale work.
  lgb_folds <- lapply(seq_along(folds), function(j) {
    va <- folds[[j]]; tr <- setdiff(seq_len(nrow(df)),va)
    training_df <- df[tr,,drop=FALSE];validation_df <- df[va,,drop=FALSE]
    pre <- recipes::prep(mk_recipe(training_df,strategy),training=training_df,retain=TRUE)
    baked_train <- recipes::bake(pre,new_data=training_df)
    baked_valid <- recipes::bake(pre,new_data=validation_df)
    vars <- setdiff(names(baked_train),CFG$outcome)
    xm <- as.matrix(baked_train[,vars,drop=FALSE]); storage.mode(xm) <- "double"
    vm <- as.matrix(baked_valid[,vars,drop=FALSE]); storage.mode(vm) <- "double"
    list(data=lightgbm::lgb.Dataset(xm,label=training_df[[CFG$outcome]],free_raw_data=FALSE),
         xvalid=vm,yvalid=validation_df[[CFG$outcome]],fold_seed=seed+j)
  })
  objective <- function(num_leaves,learning_rate,min_data_in_leaf,feature_fraction,
                        bagging_fraction,lambda_l2,nrounds) {
    p <- list(objective="regression", metric="l2",verbosity=-1,
              num_leaves=as.integer(round(num_leaves)),learning_rate=learning_rate,
              min_data_in_leaf=as.integer(round(min_data_in_leaf)),
              feature_fraction=feature_fraction,bagging_fraction=bagging_fraction,
              bagging_freq=1L,lambda_l2=lambda_l2,feature_pre_filter=FALSE,
              num_threads=1L)
    nr <- as.integer(round(nrounds))
    losses <- numeric(length(folds))
    for (j in seq_along(lgb_folds)) {
      fold_data <- lgb_folds[[j]]
      fit <- tryCatch({
        set.seed(fold_data$fold_seed)
        lightgbm::lgb.train(params=p,data=fold_data$data,nrounds=nr,verbose=-1)
      }, error=function(e) NULL)
      if (is.null(fit)) return(list(Score=-1e5))
      pr <- tryCatch(as.numeric(predict(fit,fold_data$xvalid)),error=function(e) NA_real_)
      losses[j] <- metric(fold_data$yvalid,pr)["RMSE"]
    }
    score <- -mean(losses)
    list(Score=if(is.finite(score))score else -1e5)
  }
  opt <- rBayesianOptimization::BayesianOptimization(
    FUN=objective,bounds=list(num_leaves=c(7,63),learning_rate=c(.02,.15),
       min_data_in_leaf=c(5,30),feature_fraction=c(.65,1),
       bagging_fraction=c(.65,1),lambda_l2=c(0,5),nrounds=c(80,400)),
    init_points=CFG$bayes_init_points,n_iter=CFG$bayes_iterations,verbose=0)
  p <- opt$Best_Par
  params <- list(objective="regression",metric="l2",verbosity=-1,
       num_leaves=as.integer(round(p[["num_leaves"]])),learning_rate=p[["learning_rate"]],
       min_data_in_leaf=as.integer(round(p[["min_data_in_leaf"]])),
       feature_fraction=p[["feature_fraction"]],bagging_fraction=p[["bagging_fraction"]],
       bagging_freq=1L,lambda_l2=p[["lambda_l2"]],feature_pre_filter=FALSE,num_threads=1L)
  fit <- lgb_fixed_fit(df,params,as.integer(round(p[["nrounds"]])),strategy,seed)
  attr(fit,"BayesHistory") <- opt$History
  # CV score from the tuned point, only inner folds; NO independent test used.
  attr(fit,"InnerRMSE") <- -opt$Best_Value
  fit
}
select_train <- function(df,ids,seed,strategy="median",models=CFG$models,k=CFG$inner_folds) {
  fits <- list(); rows <- list(); failures <- list()
  for (i in seq_along(models)) {
    name <- models[[i]]
    logmsg("  candidate ",name,"; strategy=",strategy)
    fit <- tryCatch({
      if (name=="LightGBM") lgb_tune(df,ids,seed,strategy,k)
      else train_caret_model(name,df,ids,seed,strategy,k=k)
    },error=function(e) { failures[[name]] <<- conditionMessage(e); NULL })
    if (is.null(fit)) next
    cv <- if (name=="LightGBM") attr(fit,"InnerRMSE") else min(fit$results$RMSE,na.rm=TRUE)
    if (!is.finite(cv)) next
    fits[[name]] <- fit
    rows[[name]] <- data.frame(Model=name,CV_RMSE=cv,CV_R2=if(name=="LightGBM")NA_real_ else fit$results$Rsquared[which.min(fit$results$RMSE)])
  }
  if (!length(rows)) stop("Every candidate failed: ",paste(unlist(failures),collapse="; "))
  scores <- do.call(rbind,rows); scores <- scores[order(scores$CV_RMSE),,drop=FALSE]
  list(best_name=scores$Model[1],best_fit=fits[[scores$Model[1]]],scores=scores,
       fits=fits,failures=failures)
}
refit_fixed <- function(name,df,selected_fit,seed,strategy="median") {
  if (name=="LightGBM") return(lgb_tune(df,rep("single",nrow(df)),seed,strategy,
                                         fixed=list(params=selected_fit$params,nrounds=selected_fit$nrounds)))
  train_caret_model(name,df,rep("single",nrow(df)),seed,strategy,
                    fixed_tune=if (name=="Linear_Regression") NULL else selected_fit$bestTune,
                    use_bayes=FALSE)
}

# ------------------------------ DATA ----------------------------------------
logmsg("Version A initiated; validation cases are assumed already removed")
logmsg("[路径确认] INPUT: ",CFG$input_file," ; OUTPUT: ",CFG$output_dir)
if (!file.exists(CFG$input_file)) stop("A版原始数据不存在：",CFG$input_file)
raw <- as.data.frame(readxl::read_excel(CFG$input_file,sheet=CFG$sheet_name),check.names=FALSE)
if (!CFG$outcome %in% names(raw)) stop("Missing outcome column ",CFG$outcome)
if (!CFG$article_col %in% names(raw)) stop("Missing Article_ID column ",CFG$article_col)
raw[[CFG$outcome]] <- suppressWarnings(as.numeric(raw[[CFG$outcome]]))
valid <- is.finite(raw[[CFG$outcome]]) & !is.na(raw[[CFG$article_col]]) & nzchar(trimws(as.character(raw[[CFG$article_col]])))
raw <- raw[valid,,drop=FALSE]
ids <- as.character(raw[[CFG$article_col]])
if (length(unique(ids)) < 8) stop("Fewer than 8 Article_IDs: repeated nested CV and holdout are too unstable")
all_predictors <- setdiff(names(raw),unique(c(CFG$exclude_cols, CFG$outcome)))
if (!length(all_predictors)) stop("No predictors left; inspect exclude_cols")
X <- raw[,all_predictors,drop=FALSE]
for (nm in names(X)) if (is.character(X[[nm]])) {
  X[[nm]][trimws(X[[nm]]) %in% c("","NA","N/A","null","NULL")] <- NA_character_
}
for (nm in names(X)) if (is.numeric(X[[nm]])) X[[nm]][!is.finite(X[[nm]])] <- NA_real_
df <- X; df[[CFG$outcome]] <- raw[[CFG$outcome]]
missing_report <- data.frame(Variable=names(X), N_Missing=vapply(X,function(z)sum(is.na(z)),integer(1)),
                             MissingPct=100*vapply(X,function(z)mean(is.na(z)),numeric(1)))
write_csv(missing_report,"00_Missingness_before_imputation.csv")
# Group holdout is DIFFERENT from excluding the 21 validation cases.
set.seed(CFG$seed)
unique_ids <- sample(unique(ids)); ntest <- max(2,floor(length(unique_ids)*CFG$test_group_fraction))
test_ids <- unique_ids[seq_len(ntest)]
ix_test <- ids %in% test_ids
train_df <- df[!ix_test,,drop=FALSE]; train_id <- ids[!ix_test]
test_df <- df[ix_test,,drop=FALSE]; test_id <- ids[ix_test]
# All-missing predictors in the TRAINING partition are removed, not globally inferred.
allmiss <- names(train_df)[vapply(train_df,function(z)all(is.na(z)),logical(1))]
allmiss <- setdiff(allmiss,CFG$outcome)
if (length(allmiss)) {
  logmsg("Dropped all-missing train predictors: ",paste(allmiss,collapse=", "))
  train_df <- train_df[,!names(train_df)%in%allmiss,drop=FALSE]
  test_df <- test_df[,names(train_df),drop=FALSE]
}
write_csv(data.frame(Article_ID=ids,Role=ifelse(ix_test,"Independent_test","Development")),"01_Article_Group_Assignments.csv")
write_csv(data.frame(Variable=setdiff(names(train_df),CFG$outcome)),"01_Training_Features.csv")
logmsg("Observations train/test ",nrow(train_df),"/",nrow(test_df),
       "; independent articles train/test ",length(unique(train_id)),"/",length(unique(test_id)))
if (length(unique(test_id)) < 5) logmsg("WARNING: <5 holdout articles; bootstrap CIs and test R2 may be unstable")

# --------------------- PRIMARY NESTED GROUP CV -------------------------------
if (CFG$run_nested) {
outer_results <- list(); outer_predictions <- list(); chosen <- character()
for (rep in seq_len(CFG$outer_repeats)) {
  folds <- make_folds(train_id,CFG$outer_folds,CFG$seed+rep*1000)
  for (j in seq_along(folds)) {
    va <- folds[[j]]; tr <- setdiff(seq_len(nrow(train_df)),va)
    if (length(unique(train_id[tr])) < 3) next
    logmsg("NESTED outer repeat ",rep," fold ",j)
    nm <- paste0("rep",rep,"_fold",j)
    fold_result <- LDH_cache_eval(paste0("nested_",nm), {
      s <- tryCatch(select_train(train_df[tr,,drop=FALSE],train_id[tr],CFG$seed+rep*100+j),
                    error=function(e) {logmsg("Nested fold failed: ",conditionMessage(e));NULL})
      if (is.null(s)) NULL else {
        p <- predict_fit(s$best_fit,train_df[va,,drop=FALSE]);m <- metric(train_df[[CFG$outcome]][va],p)
        list(
          score=data.frame(Repeat=rep,Fold=j,Model=s$best_name,
            Ntrain=length(tr),Nvalid=length(va),NtrainArticles=length(unique(train_id[tr])),
            NvalidArticles=length(unique(train_id[va])),R2=m["R2"],RMSE=m["RMSE"],MAE=m["MAE"]),
          predictions=data.frame(Repeat=rep,Fold=j,Article_ID=train_id[va],
            Obs=as.numeric(train_df[[CFG$outcome]][va]),Pred=p,Model=s$best_name),
          chosen=s$best_name)
      }
    }, validate=function(x) is.list(x) && all(c("score","predictions","chosen") %in% names(x)))
    if (is.null(fold_result)) next
    outer_results[[nm]] <- fold_result$score
    outer_predictions[[nm]] <- fold_result$predictions
    chosen <- c(chosen,fold_result$chosen)
  }
}
if (!length(outer_results)) stop("All nested folds failed; review analysis_log.txt")
outer_metrics <- do.call(rbind,outer_results); outer_preds <- do.call(rbind,outer_predictions)
write_csv(outer_metrics,"02_NestedCV_OuterFold_Metrics.csv")
write_csv(outer_preds,"02_NestedCV_OuterFold_Predictions.csv")
write_csv(as.data.frame(table(Model=chosen)),"02_Model_Selection_Frequency.csv")
}

# -------------------- FINAL DEVELOPMENT SELECTION ----------------------------
logmsg("Selecting FINAL model on development publications only")
selected <- LDH_cache_eval("final_development_model_selection",
  select_train(train_df,train_id,CFG$seed+9000),
  validate=function(x) {
    if (!is.list(x) || is.null(x$best_fit) || is.null(x$best_name)) return(FALSE)
    p <- tryCatch(predict_fit(x$best_fit,train_df[1,,drop=FALSE]), error=function(e) NA_real_)
    length(p)==1L && is.finite(p)
  })
write_csv(selected$scores,"03_All_Models_Grouped_CV_Comparison.csv")
write_csv(data.frame(Model=names(selected$failures),Error=unlist(selected$failures)),
          "03_Model_Failures.csv")
for (nm in names(selected$fits)) {
  history <- attr(selected$fits[[nm]],"BayesHistory")
  if (!is.null(history)) write_csv(as.data.frame(history),paste0("03_BayesHistory_",nm,".csv"))
}
model_name <- selected$best_name; model <- selected$best_fit
logmsg("Selected model (training CV): ",model_name)
# Test is used ONLY NOW, not for model choice.
ptest <- predict_fit(model,test_df); ptr <- predict_fit(model,train_df)
final_metrics <- rbind(data.frame(Set="Development_fit",t(metric(train_df[[CFG$outcome]],ptr))),
                       data.frame(Set="Independent_Article_Holdout",t(metric(test_df[[CFG$outcome]],ptest))))
write_csv(final_metrics,"04_Final_Train_Test_Metrics.csv")
pred_table <- data.frame(Article_ID=test_id,Observed=test_df[[CFG$outcome]],Predicted=ptest,
                         Error=ptest-test_df[[CFG$outcome]])
write_csv(pred_table,"04_Independent_Test_Predictions.csv")
saveRDS(list(model=model,model_name=model_name,config=CFG,predictors=setdiff(names(train_df),CFG$outcome)),
        file.path(CFG$output_dir,"04_Final_Model_Bundle.rds"))

# ------------------- ARTICLE BOOTSTRAP OF HOLDOUT METRICS --------------------
bootstrap_metrics <- function(y,p,id,B,seed) {
  a <- unique(id); set.seed(seed)
  z <- replicate(B, {
    picks <- sample(a,length(a),replace=TRUE)
    ix <- unlist(lapply(picks,function(g) which(id==g)),use.names=FALSE)
    metric(y[ix],p[ix])
  })
  t(apply(z,1,function(x) c(Estimate=NA_real_,CI025=if(sum(is.finite(x))>10)
    unname(stats::quantile(x,.025,na.rm=TRUE)) else NA_real_,
    CI975=if(sum(is.finite(x))>10)unname(stats::quantile(x,.975,na.rm=TRUE))else NA_real_,
    B_valid=sum(is.finite(x)))))
}
if (CFG$run_bootstrap) {
boot <- as.data.frame(bootstrap_metrics(test_df[[CFG$outcome]],ptest,test_id,CFG$bootstrap_B,CFG$seed+2))
boot$Metric <- rownames(boot); boot$Estimate <- metric(test_df[[CFG$outcome]],ptest)[boot$Metric]
write_csv(boot,"05_ArticleCluster_Bootstrap_95CI.csv")
}

# -------------------------- LEARNING CURVES ---------------------------------
# Learning curves use fixed model/tuning selected within development data;
# they are diagnostic curves, NOT additional independent model-selection tests.
if (CFG$run_learning_curve) {
learning_rows <- list(); article_pool <- unique(train_id)
for (frac in CFG$learning_fractions) for (r in seq_len(CFG$learning_repeats)) {
  n_groups <- max(4,min(length(article_pool),ceiling(frac*length(article_pool))))
  set.seed(CFG$seed+round(frac*10000)+r)
  subset_groups <- sample(article_pool,n_groups)
  sub_idx <- which(train_id %in% subset_groups)
  sub_df <- train_df[sub_idx,,drop=FALSE]; sub_id <- train_id[sub_idx]
  fds <- make_folds(sub_id,min(3,n_groups),CFG$seed+r)
  for (j in seq_along(fds)) {
    va <- fds[[j]]; tr <- setdiff(seq_len(nrow(sub_df)),va)
    one_curve <- LDH_cache_eval(sprintf("learning_f%04d_r%02d_f%02d",round(frac*1000),r,j), {
      fit <- tryCatch(refit_fixed(model_name,sub_df[tr,,drop=FALSE],model,
                                  CFG$seed+r+j),error=function(e) NULL)
      if (is.null(fit)) NULL else {
        pt <- predict_fit(fit,sub_df[tr,,drop=FALSE]);pv <- predict_fit(fit,sub_df[va,,drop=FALSE])
        data.frame(Fraction=frac,NArticles=n_groups,
          Repeat=r,Fold=j,TrainRMSE=metric(sub_df[[CFG$outcome]][tr],pt)["RMSE"],
          ValRMSE=metric(sub_df[[CFG$outcome]][va],pv)["RMSE"],
          TrainR2=metric(sub_df[[CFG$outcome]][tr],pt)["R2"],
          ValR2=metric(sub_df[[CFG$outcome]][va],pv)["R2"])
      }
    }, validate=function(x) is.data.frame(x) && nrow(x)==1L)
    if (!is.null(one_curve)) learning_rows[[length(learning_rows)+1L]] <- one_curve
  }
}
if (length(learning_rows)) {
  learning_df <- do.call(rbind,learning_rows)
  write_csv(learning_df,"06_LearningCurve_PublicationGrouped_Data.csv")
  plot_df <- tidyr::pivot_longer(learning_df,c("TrainRMSE","ValRMSE"),names_to="Series",values_to="RMSE")
  pp <- ggplot2::ggplot(plot_df,ggplot2::aes(NArticles,RMSE,color=Series))+
        ggplot2::stat_summary(fun=mean,geom="line",linewidth=1)+
        ggplot2::stat_summary(fun.data=ggplot2::mean_se,geom="errorbar",width=.3)+
        ggplot2::geom_point(alpha=.15)+ggplot2::theme_classic()+
        ggplot2::labs(x="Independent training publications",y="RMSE (IE/RR)",title=paste("Learning curve:",model_name))
  write_plot(pp,"06_Learning_Curve")
}
}

# -------------------- GROUP-CONDITIONAL NULL TEST ----------------------------
# within_article: permute outcomes WITHIN each paper, preserving between-paper
# mean effects. Null = no within-paper rowwise feature/outcome association.
# It does NOT test absence of between-paper predictive associations.
# To test a global no-association null, set permutation_mode='global' and
# explicitly discuss exchangeability limitations for clustered data.
permute_outcome <- function(y,id,mode) {
  if (mode=="global") return(sample(y))
  if (mode!="within_article") stop("Unknown permutation null")
  out <- y
  for (g in unique(id)) { ix <- which(id==g);if (length(ix)>1)out[ix] <- sample(y[ix]) }
  out
}
perm_cv <- function(df,id,name,fitref,B,seed) {
  folds <- make_folds(id,min(CFG$inner_folds,length(unique(id))),seed)
  run_one <- function(yperm) {
    d <- df; d[[CFG$outcome]] <- yperm
    p <- rep(NA_real_,nrow(d))
    for (j in seq_along(folds)) {
      va <- folds[[j]];tr <- setdiff(seq_len(nrow(d)),va)
      fit <- tryCatch(refit_fixed(name,d[tr,,drop=FALSE],fitref,seed+j),error=function(e) NULL)
      if (is.null(fit)) return(NA_real_)
      p[va] <- predict_fit(fit,d[va,,drop=FALSE])
    }
    unname(metric(yperm,p)["R2"])
  }
  observed <- LDH_cache_eval("permutation_observed",run_one(df[[CFG$outcome]]),validate=is.finite)
  null <- vapply(seq_len(B),function(b) {
    LDH_cache_eval(sprintf("permutation_null_%04d",b), {
      # Explicit RNG per permutation ensures restart & worker-count invariance.
      set.seed(seed+200L+b)
      yy <- permute_outcome(df[[CFG$outcome]],id,CFG$permutation_mode)
      run_one(yy)
    }, validate=function(x) length(x)==1L && is.finite(x))
  },numeric(1))
  p <- (1+sum(null>=observed,na.rm=TRUE))/(1+sum(is.finite(null)))
  list(observed=observed,null=null,p=p)
}
if (CFG$run_null_test) {
logmsg("Permutation null test for selected algorithm, fixed hyperparameters")
pv <- perm_cv(train_df,train_id,model_name,model,CFG$permutation_B,CFG$seed+5000)
write_csv(data.frame(Type=c("Observed",rep("Null",length(pv$null))),
                     R2=c(pv$observed,pv$null)),"07_Model_Performance_Null_Permutations.csv")
write_csv(data.frame(Model=model_name,Null=CFG$permutation_mode,
                     ObservedCV_R2=pv$observed,P=pv$p,
                     NValidNull=sum(is.finite(pv$null))),"07_Null_Test_Summary.csv")
plot_perm <- ggplot2::ggplot(data.frame(R2=pv$null),ggplot2::aes(R2))+
  ggplot2::geom_histogram(bins=25,fill="#8CB9CD",color="white")+
  ggplot2::geom_vline(xintercept=pv$observed,linetype="dashed",color="#B34E53")+
  ggplot2::theme_classic()+ggplot2::labs(title=paste("Permutation null:",model_name),x="Grouped CV R2",y="Permutations")
write_plot(plot_perm,"07_Permutation_Null")
}

# ----------------------- IMPUTATION SENSITIVITY ------------------------------
# Refit fixed algorithm/tuning with all imputation operations refitted inside
# each inner CV fold. The independent test is NOT reused for model selection.
if (CFG$run_imputation_sensitivity) {
sens_rows <- list()
for (strat in CFG$sensitivity_methods) {
  folds <- make_folds(train_id,CFG$inner_folds,CFG$seed+1600)
  p <- rep(NA_real_,nrow(train_df))
  for (j in seq_along(folds)) {
    va <- folds[[j]];tr <- setdiff(seq_len(nrow(train_df)),va)
    fit <- tryCatch(refit_fixed(model_name,train_df[tr,,drop=FALSE],model,
                               CFG$seed+j+500,strategy=strat),error=function(e) {
                                 logmsg("Imputation strategy ",strat," failed: ",conditionMessage(e));NULL})
    if (!is.null(fit)) p[va] <- predict_fit(fit,train_df[va,,drop=FALSE])
  }
  m <- metric(train_df[[CFG$outcome]],p)
  sens_rows[[strat]] <- data.frame(Strategy=strat,NObs=sum(is.finite(p)),
                  NArticles=length(unique(train_id[is.finite(p)])),R2=m["R2"],RMSE=m["RMSE"],MAE=m["MAE"])
}
# Key-feature-complete-case check (kept separate because subset may be small).
key_vars <- intersect(CFG$sensitivity_key_vars,names(train_df))
if (length(key_vars)) {
  cc <- stats::complete.cases(train_df[,key_vars,drop=FALSE])
  dcc <- train_df[cc,,drop=FALSE]; icc <- train_id[cc]
  if (length(unique(icc)) >= 5) {
    fds <- make_folds(icc,CFG$inner_folds,CFG$seed+1700); p <- rep(NA_real_,nrow(dcc))
    for (j in seq_along(fds)) {
      va <- fds[[j]];tr <- setdiff(seq_len(nrow(dcc)),va)
      ft <- tryCatch(refit_fixed(model_name,dcc[tr,,drop=FALSE],model,
                                CFG$seed+1000+j),error=function(e)NULL)
      if (!is.null(ft)) p[va] <- predict_fit(ft,dcc[va,,drop=FALSE])
    }
    m <- metric(dcc[[CFG$outcome]],p)
    sens_rows[["KeyVariablesObservedOnly"]] <- data.frame(Strategy="KeyVariablesObservedOnly",
      NObs=sum(is.finite(p)),NArticles=length(unique(icc[is.finite(p)])),
      R2=m["R2"],RMSE=m["RMSE"],MAE=m["MAE"])
  } else logmsg("Key-feature observed-only sensitivity skipped: <5 independent articles")
}
write_csv(do.call(rbind,sens_rows),"08_Imputation_Sensitivity.csv")

# Optional MICE PMM, fitted within each CV fold on predictor-only data.
# mice(ignore=) excludes validation rows from fitting the imputation model.
# This sensitivity propagates m completed datasets across folds; it is NOT
# a formal Rubin pooling of final predictive metrics.
mice_fold <- function(tr,va,m=5,maxit=10,seed=42) {
  predcols <- setdiff(names(tr),CFG$outcome)
  xx <- rbind(tr[,predcols,drop=FALSE],va[,predcols,drop=FALSE])
  for (nm in names(xx)) if (is.character(xx[[nm]])) xx[[nm]] <- as.factor(xx[[nm]])
  suppressWarnings({
    imp <- mice::mice(xx,m=m,maxit=maxit,seed=seed,printFlag=FALSE,
      ignore=c(rep(FALSE,nrow(tr)),rep(TRUE,nrow(va))))
  })
  lapply(seq_len(m),function(j) {
    completed <- mice::complete(imp,action=j)
    dtr <- completed[seq_len(nrow(tr)),,drop=FALSE]
    dva <- completed[nrow(tr)+seq_len(nrow(va)),,drop=FALSE]
    dtr[[CFG$outcome]] <- tr[[CFG$outcome]];dva[[CFG$outcome]] <- va[[CFG$outcome]]
    list(train=dtr,valid=dva)
  })
}
if (CFG$run_mice_sensitivity) {
  if (!requireNamespace("mice",quietly=TRUE)) stop("Install mice for this option")
  fds <- make_folds(train_id,CFG$inner_folds,CFG$seed+1800); predm <- list()
  for (j in seq_along(fds)) {
    va <- fds[[j]];tr <- setdiff(seq_len(nrow(train_df)),va)
    imputations <- tryCatch(mice_fold(train_df[tr,,drop=FALSE],train_df[va,,drop=FALSE],
                            CFG$mice_m,CFG$mice_maxit,CFG$seed+j),error=function(e) {
                            logmsg("MICE failed fold ",j,": ",conditionMessage(e));NULL})
    if (is.null(imputations)) next
    for (i in seq_along(imputations)) {
      z <- imputations[[i]]
      ft <- tryCatch(refit_fixed(model_name,z$train,model,CFG$seed+100*j+i),error=function(e)NULL)
      if (is.null(ft)) next
      p <- predict_fit(ft,z$valid)
      predm[[length(predm)+1]] <- data.frame(Fold=j,Imputation=i,Article_ID=train_id[va],
                   Observed=z$valid[[CFG$outcome]],Predicted=p)
    }
  }
  if (length(predm)) {
    outm <- do.call(rbind,predm);write_csv(outm,"08_MICE_PMM_Foldwise_Predictions.csv")
    perfm <- do.call(rbind,lapply(split(outm,outm$Imputation),function(z)
      data.frame(Imputation=unique(z$Imputation),t(metric(z$Observed,z$Predicted)))))
    write_csv(perfm,"08_MICE_PMM_Performance_by_imputation.csv")
  }
}

}

# -------------------- GROUPED PERMUTATION IMPORTANCE -------------------------
# This is FEATURE importance, not the model-null permutation test above.
# Permute each original feature BEFORE the final recipe's dummy encoding.
base_rmse <- metric(test_df[[CFG$outcome]],ptest)["RMSE"]
imp_rows <- list(); predictor_names <- setdiff(names(test_df),CFG$outcome)
for (v in predictor_names) {
  deltas <- numeric(CFG$imp_repeats)
  for (j in seq_len(CFG$imp_repeats)) {
    set.seed(CFG$seed+10000+j); d <- test_df
    d[[v]] <- sample(d[[v]])
    pp <- tryCatch(predict_fit(model,d),error=function(e)NA_real_)
    deltas[j] <- metric(d[[CFG$outcome]],pp)["RMSE"]-base_rmse
  }
  imp_rows[[v]] <- data.frame(Feature=v,DeltaRMSE=mean(deltas,na.rm=TRUE),SD=sd(deltas,na.rm=TRUE))
}
importance_df <- do.call(rbind,imp_rows)
write_csv(importance_df,"09_OriginalFeature_PermutationImportance.csv")

# ---------------- GROUPED PREDICTOR-CLASS IMPORTANCE -------------------------
# Joint row permutation retains within-class co-dependence.  These groups are
# predefined for sensitivity to correlated predictors, not causal effects.
physics_groups <- list(
  Composition_and_synthesis=c("Synthesis_Method","Intercalated_Ions",
    "Composite_Material_Type","Divalent_Cation","Trivalent_Cation",
    "Divalent_Trivalent","Interlayer_Anion_Type"),
  Pore_architecture=c("Specific_Surface_Area","Pore_Volume",
    "Average_Pore_Diameter","Interlayer_Spacing"),
  Experimental_environment=c("Material_Concentration","Initial_Concentration",
    "Initial_pH","Experimental_Temperature","Competing_Ions",
    "Reaction_Time","Soil_Moisture")
)
physics_groups <- lapply(physics_groups,intersect,y=predictor_names)
physics_groups <- physics_groups[lengths(physics_groups)>0]
grouped_rows <- list()
for (gname in names(physics_groups)) {
  cols <- physics_groups[[gname]]; vals <- numeric(CFG$imp_repeats)
  for (j in seq_len(CFG$imp_repeats)) {
    set.seed(CFG$seed+20000+j)
    d <- test_df; ix <- sample.int(nrow(d))
    d[,cols] <- d[ix,cols,drop=FALSE]   # same row permutation for joint group
    pp <- tryCatch(predict_fit(model,d),error=function(e)rep(NA_real_,nrow(d)))
    vals[j] <- metric(d[[CFG$outcome]],pp)["RMSE"]-base_rmse
  }
  grouped_rows[[gname]] <- data.frame(Group=gname,Variables=paste(cols,collapse="; "),
                DeltaRMSE=mean(vals,na.rm=TRUE),SD=sd(vals,na.rm=TRUE))
}
if (length(grouped_rows)) write_csv(do.call(rbind,grouped_rows),
                                   "09_GroupedPermutation_CorrelatedPredictors.csv")

# -------------------------- GLOBAL SHAP -------------------------------------
# Original feature-level approximate Shapley values; background comes ONLY
# from the development set, explaining up to shap_explain_n held-out rows.
# This is not conditional SHAP: correlated-feature caveat still applies.
if (CFG$compute_shap) {
  if (!requireNamespace("fastshap",quietly=TRUE)) {
    logmsg("fastshap unavailable; install.packages('fastshap') to run SHAP")
  } else {
    xtr <- train_df[,predictor_names,drop=FALSE]
    xte <- test_df[,predictor_names,drop=FALSE]
    set.seed(CFG$seed+1300)
    ix_bg <- sample.int(nrow(xtr),min(nrow(xtr),CFG$shap_background_n))
    ix_ev <- sample.int(nrow(xte),min(nrow(xte),CFG$shap_explain_n))
    wrap <- function(object,newdata) {
      # The target is never used as a predictor. It is appended only to
      # satisfy versions of recipes::bake that check the original schema.
      if (!CFG$outcome %in% names(newdata)) newdata[[CFG$outcome]] <- NA_real_
      predict_fit(object,newdata)
    }
    shap <- tryCatch(fastshap::explain(model,X=xtr[ix_bg,,drop=FALSE],
          newdata=xte[ix_ev,,drop=FALSE],pred_wrapper=wrap,
          nsim=CFG$shap_nsim,adjust=TRUE),error=function(e){
            logmsg("SHAP failed: ",conditionMessage(e));NULL
          })
    if (!is.null(shap)) {
      shap <- as.matrix(shap)
      write_csv(as.data.frame(shap),"10_SHAP_Values_OriginalFeatures.csv")
      imp <- data.frame(Feature=colnames(shap),MeanAbsSHAP=colMeans(abs(shap)))
      imp <- imp[order(-imp$MeanAbsSHAP),,drop=FALSE]
      write_csv(imp,"10_SHAP_MeanAbsoluteImportance.csv")
      saveRDS(list(values=shap,features=xte[ix_ev,,drop=FALSE],background=xtr[ix_bg,,drop=FALSE]),
              file.path(CFG$output_dir,"10_SHAP_Explain_Data.rds"))
      sp <- ggplot2::ggplot(utils::head(imp,20),
                    ggplot2::aes(reorder(Feature,MeanAbsSHAP),MeanAbsSHAP))+
            ggplot2::geom_col(fill="#538BA5")+ggplot2::coord_flip()+
            ggplot2::theme_classic()+
            ggplot2::labs(title=paste("Approximate global SHAP:",model_name),
                          x="Original predictor",y="Mean absolute SHAP (IE/RR)")
      write_plot(sp,"10_SHAP_Importance",8,7)
    }
  }
}

# ----------------------------- PLOTS & AUDIT --------------------------------
plot_pred <- ggplot2::ggplot(pred_table,ggplot2::aes(Observed,Predicted))+
  ggplot2::geom_point(alpha=.7,color="#397A93")+
  ggplot2::geom_abline(slope=1,intercept=0,linetype=2)+
  ggplot2::theme_classic()+ggplot2::labs(title=paste("Held-out publications:",model_name),
                                       x="Observed IE/RR",y="Predicted IE/RR")
write_plot(plot_pred,"04_Test_Predicted_vs_Observed")
if (CFG$run_nested) {
plot_cv <- ggplot2::ggplot(outer_metrics,ggplot2::aes(Model,R2))+
  ggplot2::geom_boxplot(outlier.shape=NA,fill="#A9C6D8")+
  ggplot2::geom_point(position=ggplot2::position_jitter(width=.1),alpha=.6)+
  ggplot2::coord_flip()+ggplot2::theme_classic()+
  ggplot2::labs(title="Repeated nested grouped CV",y="Outer-fold R2")
write_plot(plot_cv,"02_NestedCV_R2")
}
writeLines(capture.output(sessionInfo()),file.path(CFG$output_dir,"sessionInfo.txt"))
writeLines(capture.output(str(CFG)),file.path(CFG$output_dir,"config_snapshot.txt"))
logmsg("DONE. Full model, metrics, CV fold predictions and diagnostics saved.")
LDH_stop_parallel()
