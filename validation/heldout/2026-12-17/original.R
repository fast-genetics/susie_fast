source("model.R")
a <- commandArgs(TRUE)
ver <- a[1]
if(ver=="0.12.35") library(susieR,lib.loc="/opt/susieR_0.12.35") else library(susieR)
stopifnot(as.character(packageVersion("susieR"))==ver)
cases <- readRDS(paste0("inputs/",ver))
run <- function(i) observe(susie_rss,arguments(cases[[i]]))
for(i in c(1,2,5)) stopifnot(identical(run(i),run(i),num.eq=FALSE,single.NA=FALSE))
cat("Repeat checks passed\n")
for(i in seq_along(cases)) {
  id <- names(cases)[i]
  start <- proc.time()[3]
  result <- run(i)
  saveRDS(result,file.path("answers",id),compress=FALSE)
  cat(id,proc.time()[3]-start,result$error,"\n")
}
