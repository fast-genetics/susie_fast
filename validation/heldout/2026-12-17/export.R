# Exact round-trip text for parsing by Python (R's decimal reader may round differently).
for(id in list.files("answers",pattern="^(fit|batch)")){
  a <- readRDS(file.path("answers",id))
  if(!is.null(a$fit)) a <- c(a$fit,a[-1])
  for(k in names(a)){
    v <- a[[k]]
    if(k=="cs") v <- sapply(v,paste,collapse=",")
    if(is.matrix(v)) v <- as.vector(t(v))
    if(is.data.frame(v)) v <- as.vector(t(as.matrix(v)))
    if(is.numeric(v)) v <- sprintf("%.17g",v)
    cat(paste(c(id,k,v),collapse="\t"),"\n",sep="")
  }
}
