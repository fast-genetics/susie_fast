arguments <- function(spec){
  x <- readRDS(paste0("inputs/",spec$src))
  p <- length(x$z)
  switch(spec$change,
    beta={x$bhat=x$z/8;x$shat=rep(.125,p);x$z=NULL;x$var_y=1.23},
    scalar_se={x$bhat=x$z/8;x$shat=.125;x$z=NULL},
    weighted={x$prior_weights=seq_len(p)/sum(seq_len(p))},
    unknown_n={x$n=NULL;x$prior_variance=20},
    reverse={x$z=rev(x$z);x$R=x$R[p:1,p:1]},
    na_z={x$z[3]=NA},zero={x$z[]=0},
    neg_se={x$bhat=x$z;x$shat=rep(1,p);x$shat[2]=-.1;x$z=NULL},
    na_beta={x$bhat=x$z;x$bhat[1]=NA;x$shat=rep(1,p);x$z=NULL},
    huge={x$z[8]=49},bad_n={x$n=1},na_ld={x$R[2,4]=NA},
    small={x$R=matrix(1);x$z=4},duplicate={names(x$z)=rep("same",p)},
    ld_dim={x$R=x$R[-1,-1]},weights_len={x$prior_weights=c(.7,.3)},
    asymmetric={x$R[3,1]=-.8},zero_weights={x$prior_weights=rep(0,p)},
    null_bad={x$null_weight=1.2},singular={x$R[,2]=x$R[,1];x$R[2,]=x$R[1,];x$z[2]=x$z[1]},
    prior_vector={x$L=3;x$scaled_prior_variance=c(.09,.12,.18)})
  c(x,spec$opts)
}
observe <- function(fun,args) {
  set.seed(741826)
  value <- tryCatch(suppressMessages(suppressWarnings(do.call(fun,args))),error=function(e) conditionMessage(e))
  if(is.character(value)) return(list(error=value))
  fields <- c("alpha","mu","mu2","lbf_variable","V","KL","lbf","elbo","sigma2",
              "pi","pip","niter","converged","null_index","XtXr","X_column_scale_factors")
  out <- setNames(lapply(fields,function(k) value[[k]]),fields)
  for(k in c("cs_index","coverage","purity","cs")) out[[k]] <- value$sets[[k]]
  out
}
