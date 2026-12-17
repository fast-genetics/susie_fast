# First unequal byte of each field. Preserve shape differences separately.
bytes <- function(x) writeBin(as.double(x),raw(),endian="little")
diffs <- function(ref,got){
  d <- character()
  for(k in union(names(ref),names(got))) {
    a <- ref[[k]]
    b <- got[[k]]
    if(is.null(a) || is.null(b)){
      if(!identical(a,b)) d <- c(d,paste(k,"missing"))
      next
    }
    if(k=="error") {
      if(!identical(a,b)) {
        j <- which(strsplit(a,"")[[1]][seq_len(max(nchar(a),nchar(b)))] != strsplit(b,"")[[1]][seq_len(max(nchar(a),nchar(b)))])
        d <- c(d,paste("error char",if(length(j)) j[1] else min(nchar(a),nchar(b))+1))
      }
      next
    }
    if(!identical(dim(a),dim(b))) d <- c(d,paste(k,"shape"))
    if(k=="cs" && !identical(lengths(a),lengths(b))) d <- c(d,"cs membership boundaries")
    aa <- bytes(unlist(a))
    bb <- bytes(unlist(b))
    if(length(aa)!=length(bb)) d <- c(d,paste(k,"length")) else if(!identical(aa,bb)){
      j <- which(aa!=bb)[1]
      n <- (j-1)%/%8+1
      d <- c(d,sprintf("%s[%d] byte %d %a -> %a",k,n,j,unlist(a)[n],unlist(b)[n]))
    }
  }
  paste(d,collapse=" | ")
}
# Positive control on an in-memory copy of an expected output.
a <- readRDS("answers/0.14.2-sim")
b <- a
x <- bytes(a$alpha)
x[17] <- as.raw(bitwXor(as.integer(x[17]),1L))
b$alpha[] <- readBin(x,"double",length(a$alpha),endian="little")
stopifnot(startsWith(diffs(a,b),"alpha[3] byte 17 "))
args <- commandArgs(TRUE)
for(mode in c("exact","default")) {
  dest <- file.path(args[1],mode)
  for(id in list.files("answers",pattern="^0[.]")){
    ref <- readRDS(file.path("answers",id))
    val <- readRDS(file.path(dest,id))
    exact <- readRDS(file.path(args[1],"exact",id))
    prev <- if(length(args)>1) readRDS(file.path(args[2],mode,id)) else val
    clean <- function(x) {
      if(!is.null(x$error)) x$error <- gsub("[^ ]*/susie_fast_[^/]*/ld.f64","<temp>/ld.f64",x$error)
      x
    }
    cat(mode,id,diffs(ref,val),diffs(clean(exact),clean(val)),diffs(clean(prev),clean(val)),sep="\t")
    cat("\n")
  }
}
