# Cross-check the vectorized interpolation against the companion package call.
files <- list.files(commandArgs(TRUE)[1], pattern="\\.txt$", full.names=TRUE)
stopifnot(length(files)==15)
for (f in files) {
  a <- as.matrix(read.table(f))
  for (i in seq_len(nrow(a))) {
    y <- tolerance::nptol.int(a[i,1:500], P=.90, alpha=1-.95, side=2, method="YM")
    stopifnot(isTRUE(all.equal(as.numeric(y[1,3:4]), a[i,501:502], tolerance=1e-11, check.attributes=FALSE)))
  }
}
