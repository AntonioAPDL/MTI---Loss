args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, requireNamespace("posterior",quietly=TRUE))
d <- read.csv(args[[1]],check.names=FALSE)
vars <- setdiff(names(d),c("chain","iteration")); chains<-sort(unique(d$chain))
out<-list()
for(v in vars) {
  a<-sapply(chains,function(k)d[d$chain==k,v])
  stopifnot(ncol(a)==4L)
  probs<-c(.025,.975)
  m<-posterior::mcse_quantile(a,probs=probs)
  q<-quantile(as.vector(a),probs=probs,names=FALSE)
  for(j in seq_along(probs))out[[length(out)+1L]]<-data.frame(variable=v,probability=probs[j],quantile=q[j],mcse=m[j])
}
write.csv(do.call(rbind,out),args[[2]],row.names=FALSE)
