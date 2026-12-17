source("model.R")
a <- commandArgs(TRUE)
source(a[1])
bin <- normalizePath(a[2])
root <- a[3]
for(ver in c("0.14.2","0.12.35")){
  cases <- readRDS(paste0("inputs/",ver))
  for (id in names(cases)){
    x <- readRDS(file.path(root,"default",id))
    y <- readRDS(file.path(root,"exact",id))
    if(!identical(x$coverage,y$coverage,num.eq=FALSE)) {
      own <- vapply(seq_along(x$cs),function(i) sum(x$alpha[x$cs_index[i],x$cs[[i]]]),0)
      stopifnot(identical(as.numeric(x$coverage),own,num.eq=FALSE))
      cat(id,"own coverage verified\n")
    }
  }
}
if(length(a)>3){
  golden <- list.files(a[4],pattern="^case",full.names=TRUE)
  print(sapply(golden,function(g) sqrt(file.size(file.path(g,"ld.f64"))/8)))
  print(sort(unique(vapply(names(cases),function(i) nrow(arguments(cases[[i]])$R),1L))))
}
library(susieR)
for (se in list(c(.1,.2),c(.1,.2,.3,.4),.1,c(.1,.2,.3))){
  args <- list(R=diag(3),bhat=c(.4,.5,-.2),shat=se,n=81)
  print(list(shat=se,stock=tryCatch(do.call(susie_rss,args)$pip,error=conditionMessage),
    port=tryCatch(do.call(susie_fast_rss,c(args,list(susie_fast=bin,exact=TRUE)))$pip,error=conditionMessage)))
}
