if(.Platform$OS.type=='windows')invisible(try(Sys.setlocale('LC_CTYPE','.UTF-8'),silent=TRUE))
# Run from any directory: Rscript scripts/run.R --stage meta --out results/main
args<-commandArgs(TRUE)
value<-function(flag,default){j<-match(flag,args);if(is.na(j))default else if(j==length(args))stop('Missing value for ',flag)else args[j+1]}
ff<-grep('^--file=',commandArgs(FALSE),value=TRUE)
repo<-if(length(ff))normalizePath(file.path(dirname(sub('^--file=','',ff[1])),'..'),winslash='/',mustWork=TRUE)else normalizePath(getwd(),winslash='/',mustWork=TRUE)
stage<-value('--stage','help');tracks<-strsplit(value('--tracks','A,B,C'),',',fixed=TRUE)[[1]]
stopifnot(all(tracks%in%c('A','B','C')))
if(stage=='help'){
  cat('Stages: qc, screen, cv, model_selection, meta, moderators, soil, bias, influence, sensitivity, loo, independence, stratum_influence, figures, all\n')
  cat('Options: --tracks A,B,C --out results/main --slow\n')
  cat('loo, stratum_influence, and observation-level deletion require --slow.\n')
  if(interactive())stop('Choose a stage using the documented Rscript commands; no analysis was run.')else quit(save='no')
}
if(dir.exists(file.path(repo,'renv','library'))&&requireNamespace('renv',quietly=TRUE))renv::load(project=repo,quiet=TRUE)
for(p in c('metafor','Matrix','digest'))if(!requireNamespace(p,quietly=TRUE))stop('Missing R package ',p,'; see scripts/install_dependencies.R')
out<-value('--out',file.path(repo,'results','main'))
e<-new.env(parent=globalenv())
for(k in c('project','root','input','snapshot','config','active_tracks'))assign(k,NULL,envir=e)
for(f in c('00_setup.R','00_archived_model_helpers.R','05_helpers.R','01_effect_size_variance.R','02_distribution_screen.R','03_model_selection.R','03b_stratum_influence.R','04_meta_analysis.R','05b_joint_contrasts.R','06c_collect_subgroups.R','07_publication_bias.R','08_influence_diagnostics.R','09_sensitivity.R','10_leave_one_source_out.R','11_helpers.R','11_observation_independence.R','12_empirical_cv.R','13_figures.R'))sys.source(file.path(repo,'R',f),envir=e)
e$ldh_initialize(repo,out,tracks)
run_soil<-function(){
  dest<-file.path(e$root,'soil_subgroups')
  for(d in c('data','results','models','logs'))dir.create(file.path(dest,d),recursive=TRUE,showWarnings=FALSE)
  files<-list.files(file.path(repo,'data/input/soil_subgroups'),full.names=TRUE)
  stopifnot(all(file.copy(files,file.path(dest,'data'),overwrite=TRUE)))
  for(t in tracks){z<-new.env(parent=e);z$module_args<-c(dest,t);sys.source(file.path(repo,'R/06_soil_subgroups.R'),envir=z)}
  if('B'%in%tracks){z<-new.env(parent=e);z$module_args<-dest;sys.source(file.path(repo,'R/06b_sparse_B_intervals.R'),envir=z)}
  e$ldh_collect_soil(dest)
}
steps<-if(stage=='all')c('qc','screen','cv','model_selection','meta','moderators','soil','bias','influence','sensitivity','independence','figures',if('--slow'%in%args)c('loo','stratum_influence'))else stage
for(s in steps){
  message('Running ',s)
  if(s%in%c('loo','stratum_influence')&&!'--slow'%in%args)stop('This step refits many models; rerun with --slow.')
  switch(s,
    qc=e$ldh_qc(),screen=e$ldh_distribution_screen(),cv=e$ldh_empirical_cv(),model_selection=e$ldh_model_selection(),meta=e$ldh_meta_analysis(),
    moderators={sys.source(file.path(repo,'R/05_moderators.R'),envir=e);e$ldh_joint_contrasts();e$ldh_medium_context()},
    soil=run_soil(),bias=e$ldh_publication_bias(),influence=e$ldh_influence(),sensitivity=e$ldh_sensitivity(),loo=e$ldh_leave_one_source_out(),
    independence=e$ldh_independence_sensitivity(leave_one_observation='--slow'%in%args),stratum_influence=e$ldh_stratum_influence(),figures=e$ldh_figures(),stop('Unknown stage: ',s))
}
message('Results: ',e$root)
