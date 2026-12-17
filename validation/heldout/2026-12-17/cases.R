# Prepare once using the 0.14.2 public dataset.
library(susieR)
data(N3finemapping)
set.seed(741826)
dir.create("inputs",showWarnings=FALSE)
dir.create("answers",showWarnings=FALSE)
X <- N3finemapping$X
Y <- N3finemapping$Y[,2]
# Include a second ordering of the individuals and remove a different block on each subsample.
for (i in 1:6) {
  s <- if(i==1) seq_len(nrow(X)) else sample(nrow(X), 574-13*i)
  j <- if(i<=3) seq_len(ncol(X)) else sample(ncol(X),c(53,173,389)[i-3])
  x <- X[s,j]
  y <- Y[s]
  x <- x[,apply(x,2,sd)>0]
  v <- as.vector(cor(x,y))
  z <- v*sqrt((length(s)-2)/(1-v^2))
  saveRDS(list(z=z,R=cor(x),n=length(s)),paste0("inputs/public",i),compress=FALSE)
}
ids <- readLines("base.unphased.vcor1.bin.vars")
m <- length(ids)
ld <- matrix(readBin("base.unphased.vcor1.bin","double",m*m,size=4),m)
d <- read.delim("panel.trait2.sumstats.tsv")
d <- d[match(ids,d$rsid),]
saveRDS(list(z=d$beta/d$standard_error,R=ld,n=533), "inputs/sim",compress=FALSE)
one <- function(x) x[sample.int(length(x),1)]
for(ver in c("0.14.2","0.12.35")){
  calls <- list()
  add <- function(id,src="public4",opts=list(),change="none") {
    calls[[paste0(ver,"-",id)]] <<- list(src=src,opts=opts,change=change)
  }
  add("default","public1")
  add("sim","sim")
  single <- list(L=3, coverage=.84,min_abs_corr=.31,estimate_residual_variance=TRUE,
    estimate_prior_method="EM",max_iter=1,tol=.04,null_weight=.15,refine=TRUE,
    check_prior=FALSE,scaled_prior_variance=.06,estimate_prior_variance=FALSE,
    standardize=FALSE,check_null_threshold=.15,prior_tol=1e-6,z_ld_weight=.03,
    residual_variance=.98)
  for (k in names(single)) add(k,one(c("sim","public4","public5")),single[k])
  for (what in c("beta","scalar_se","weighted","unknown_n","reverse","na_z","zero",
                 "neg_se","na_beta","huge","bad_n","na_ld","small","duplicate","ld_dim",
                 "weights_len","asymmetric","zero_weights","null_bad","singular","prior_vector"))
    add(what, change=what)
  add("simple",opts=list(estimate_prior_method="simple"))
  for(i in 1:240) {
    src <- if(i<=190) paste0("public",sample.int(3,1)) else one(c("sim","public5","public6"))
    opts <- list(L=one(c(3,8,14,20,25)),coverage=one(c(.80,.937,.99)),
                 min_abs_corr=one(c(.1,.45,.75)),max_iter=one(c(3,10,30,60)),
                 tol=one(c(.01,1e-4,1e-6)),refine=runif(1)<.09,
                 estimate_residual_variance=runif(1)<.3,
                 estimate_prior_method=one(c("optim","optim","EM","simple")),
                 check_null_threshold=one(c(.02,.3,0)),scaled_prior_variance=one(c(.05,.3,.7)),
                 null_weight=one(c(0,0,.05)),standardize=one(c(TRUE,FALSE)))
    take <- sample(names(opts),sample(3:10,1))
    add(sprintf("draw%03d",i),src,opts[take],one(c("none","reverse","weighted","beta","none")))
  }
  saveRDS(calls,paste0("inputs/",ver),compress=FALSE)
}
for(v in c("0.14.2","0.12.35")) {
  calls <- readRDS(paste0("inputs/",v))
  writeLines(vapply(names(calls),function(i) paste(i,paste(deparse(calls[[i]],width.cutoff=500),collapse=" ")), ""),paste0("inputs/",v,".txt"))
}
