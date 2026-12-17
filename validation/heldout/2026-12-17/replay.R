source("model.R")
args <- commandArgs(TRUE)
source(args[1])
bin <- normalizePath(args[2],mustWork=TRUE)
dest <- args[3]
for (mode in c("exact","default")){
  path <- file.path(dest,mode)
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  for(ver in c("0.14.2","0.12.35")){
    cases <- readRDS(paste0("inputs/",ver))
    for(id in names(cases)){
      call <- c(arguments(cases[[id]]),list(susier_version=ver,exact=mode=="exact",susie_fast=bin))
      result <- observe(susie_fast_rss,call)
      saveRDS(result,file.path(path,id),compress=FALSE)
      cat(mode,id,result$error,"\n")
    }
  }
}
