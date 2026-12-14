if(.Platform$OS.type=='windows')invisible(try(Sys.setlocale('LC_CTYPE','.UTF-8'),silent=TRUE))
# Explicit user-invoked installation; analysis scripts never install packages.
repo<-normalizePath(getwd(),winslash='/',mustWork=TRUE)
if(!file.exists(file.path(repo,'renv.lock')))stop('Run this installer from the repository root.')
if(!requireNamespace('renv',quietly=TRUE))install.packages('renv',repos='https://cloud.r-project.org')
renv::restore(project=repo,lockfile=file.path(repo,'renv.lock'),prompt=TRUE)
