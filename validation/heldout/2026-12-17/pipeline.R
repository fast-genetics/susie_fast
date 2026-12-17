library(susieR)
source("model.R")
set.seed(741826)
writeTSV <- function(x,path) write.table(x,path,quote=FALSE,sep="\t",row.names=FALSE)
cmd <- function(s) stopifnot(system(s)==0)
d <- read.delim("panel.trait2.sumstats.tsv")
flip <- seq(3,nrow(d),5)
d$effect_allele[flip] <- "C"
d$other_allele[flip] <- "A"
d$beta[flip] <- -d$beta[flip]
d$p_value <- "1e-400"
writeTSV(d,"inputs/stats")
cmd("bgzip -c inputs/stats > inputs/stats.gz")
cmd("tabix -f -s1 -b2 -e2 -S1 inputs/stats.gz")
file.copy("inputs/stats.gz.tbi","inputs/cut.gz.tbi",overwrite=TRUE)
writeBin(readBin("inputs/stats.gz","raw",85),"inputs/cut.gz")
writeLines(rev(d$rsid[seq(1,190,2)]),"inputs/ids")
writeLines(c("region_id\tchr\tstart\tend","gap\t1\t20000\t22000","target\t1\t1\t9260"),"inputs/regions")
flags <- "--chr-col chromosome --pos-col base_pair_location --ref-col other_allele --alt-col effect_allele --beta-col beta --se-col standard_error --n-col n --all-variants --n 533 --threads 1"
calls <- c()
add <- function(id,call) calls[id] <<- call
for(i in 1:12) {
  low <- if(i==1) 1 else sample.int(3600,1)
  high <- if(i==1) 9260 else sample(4900:9250,1)
  maf <- if(i==1) .01 else sample(c(0,.04,.09,.15),1)
  extra <- if(i%%3==0) "--extract inputs/ids" else ""
  id <- paste0("ld",i)
  cmd(paste("plink2 --force-intersect --threads 1 --bfile panel --chr 1 --from-bp",low,"--to-bp",high,
            "--maf",maf,extra,"--r-unphased square bin4 ref-based --out",file.path("answers",id)))
  add(id,paste("ld --bfile panel --region",sprintf("1:%d-%d",low,high),"--maf",maf,sub("extract","variants",extra)))
}
ids <- readLines("answers/ld1.unphased.vcor1.bin.vars")
m <- length(ids)
ld <- matrix(readBin("answers/ld1.unphased.vcor1.bin","double",m*m,size=4),m)
stopifnot(identical(ld,readRDS("inputs/sim")$R))
stat <- data.table::fread(text=system("tabix inputs/stats.gz 1:1-9260",intern=TRUE),header=FALSE)
stopifnot(nrow(stat)==197,all(stat$V2==d$base_pair_location))
stat <- stat[match(ids,stat$V9)]
z <- ifelse(stat$V3=="A",1,-1)*stat$V5/stat$V6
# Use dyadic z values to isolate model behaviour from decimal parser corrections.
zs <- round(z*32)/32
writeTSV(data.frame(id=ids,z=zs,p="1e-400"),"inputs/z")
writeTSV(data.frame(id=ids,beta=zs/8,se=.125),"inputs/b")
writeBin(as.vector(ld),"inputs/m.f64")
writeBin(as.vector(ld)[-1],"inputs/cut.f64")
writeTSV(data.frame(id=ids,z=rep(0,m)),"inputs/null")
writeTSV(data.frame(id=ids,beta=zs/8,se=c(0,rep(1,m-1))),"inputs/error")
for(i in 1:14){
  id <- paste0("fit",i)
  table <- c("z","b","null","error")[if(i<=4) i else sample.int(2,1)]
  opts <- if(i<=4) list() else list(L=sample(1:8,1),coverage=sample(c(.85,.91,.975),1),max_iter=sample(c(2,7,40),1))
  args <- if(table %in% c("b","error")) setNames(as.list(read.delim(paste0("inputs/",table))[-1]),c("bhat","shat")) else list(z=if(table=="null") rep(0,m) else zs)
  result <- observe(susie_rss,c(args,list(R=ld,n=533),opts))
  saveRDS(result,file.path("answers",id),compress=FALSE)
  extra <- if(length(opts)) paste("--L",opts$L,"--coverage",opts$coverage,"--max-iter",opts$max_iter) else ""
  add(id,paste("fit --full --ld",if(i==1) "CHAIN" else "inputs/m.f64","--sumstats",paste0("inputs/",table),"--n 533",extra))
}
add("short","fit --ld inputs/cut.f64 --sumstats inputs/z --n 533")
writeLines("reject damaged matrix","answers/short")
for(i in 1:10){
  id <- paste0("batch",i)
  opts <- if(i==1) list() else list(L=sample(2:9,1),coverage=sample(c(.91,.97),1),min_abs_corr=sample(c(.15,.51,.88),1))
  extra <- if(i==1) "" else paste("--L",opts$L,"--coverage",opts$coverage,"--min-abs-corr",opts$min_abs_corr)
  result <- observe(susie_rss,c(list(z=z,R=ld,n=533),opts))
  saveRDS(list(fit=result,ids=ids,n_sumstats=nrow(d),n_panel=nrow(d),n_used=m,n_flipped=sum(stat$V3=="C"),n=533,max_abs_z=max(abs(z)),status=c("ok","too_few_sumstats")),file.path("answers",id),compress=FALSE)
  add(id,paste("finemap --regions inputs/regions --bfile panel --sumstats inputs/stats.gz",flags,extra))
}
add("corrupt",paste("finemap --regions inputs/regions --bfile panel --sumstats inputs/cut.gz",flags))
stopifnot(system("tabix inputs/cut.gz 1:1-9260 >/dev/null")!=0)
writeLines("1 input_error","answers/corrupt")
writeLines(paste(names(calls),trimws(calls),sep="\t"),"inputs/commands")
