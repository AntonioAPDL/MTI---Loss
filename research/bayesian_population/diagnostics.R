args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, requireNamespace("posterior", quietly=TRUE))
d <- read.csv(args[[1]], check.names=FALSE)
chains <- sort(unique(d$chain)); n <- nrow(d)/length(chains)
stopifnot(n==as.integer(n), n>=4, all(table(d$chain)==n))
variables <- setdiff(names(d),c("chain","iteration"))
a <- array(NA_real_,c(n,length(chains),length(variables)),
           dimnames=list(NULL,NULL,variables))
for (j in seq_along(chains)) {
  rows <- d[d$chain==chains[j],]
  stopifnot(identical(as.integer(rows$iteration),seq_len(n)))
  a[,j,] <- as.matrix(rows[,variables,drop=FALSE])
}
s <- posterior::summarise_draws(posterior::as_draws_array(a),
    mean=mean, sd=sd, rhat=posterior::rhat,
    ess_bulk=posterior::ess_bulk, ess_tail=posterior::ess_tail,
    mcse_mean=posterior::mcse_mean)
write.csv(as.data.frame(s),args[[2]],row.names=FALSE)
