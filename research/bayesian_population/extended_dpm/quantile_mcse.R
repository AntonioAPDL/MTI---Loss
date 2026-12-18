args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, requireNamespace("posterior",quietly=TRUE))
d <- read.csv(args[[1]],check.names=FALSE)
vars <- setdiff(names(d),c("chain","iteration")); chains<-sort(unique(d$chain))
out<-list()
for(v in vars) {
  a<-sapply(chains,function(k)d[d$chain==k,v])
  stopifnot(ncol(a)==4L)
  probs<-c(.025,.975)
  magnitude<-max(abs(a));exponent<-if(magnitude>0)max(-1023,min(1023,-floor(log2(magnitude)))) else 0
  factor<-2^exponent
  raw_m<-posterior::mcse_quantile(a,probs=probs)
  m<-posterior::mcse_quantile(a*factor,probs=probs)/factor
  q<-quantile(as.vector(a),probs=probs,names=FALSE)
  for(j in seq_along(probs))out[[length(out)+1L]]<-data.frame(variable=v,probability=probs[j],quantile=q[j],mcse=m[j],raw_mcse=raw_m[j],scale_exponent=exponent)
}
write.csv(do.call(rbind,out),args[[2]],row.names=FALSE)
