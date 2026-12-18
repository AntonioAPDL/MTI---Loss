args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,requireNamespace("posterior",quietly=TRUE))
d<-read.csv(args[[1]],check.names=FALSE);vars<-setdiff(names(d),c("chain","iteration"));chains<-sort(unique(d$chain));out<-list()
for(v in vars){
 x<-sapply(chains,function(k)d[d$chain==k,v]);stopifnot(ncol(x)==4L,all(is.finite(x)))
 magnitude<-max(abs(x));exponent<-if(magnitude>0)max(-1023,min(1023,-floor(log2(magnitude)))) else 0
 factor<-2^exponent;y<-x*factor
 stopifnot(all(is.finite(y)))
 for(p in c(.05,.95))stopifnot(identical(x<=quantile(x,p),y<=quantile(y,p)))
 constant<-length(unique(as.vector(x)))==1L
 out[[length(out)+1L]]<-data.frame(variable=v,mean=mean(x),sd=sd(as.vector(x)),rhat=if(constant)NA_real_ else posterior::rhat(y),ess_bulk=if(constant)NA_real_ else posterior::ess_bulk(y),ess_tail=if(constant)NA_real_ else posterior::ess_tail(y),mcse_mean=if(constant)NA_real_ else posterior::mcse_mean(y)/factor,scale_exponent=exponent,exact_constant=constant,quantile_indicators_preserved=TRUE)
}
write.csv(do.call(rbind,out),args[[2]],row.names=FALSE)
