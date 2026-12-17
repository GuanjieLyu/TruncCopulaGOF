library(TruncCopulaGOF)

# Instrument both original fitting paths through the public default. A fit
# inside calibration would increase these counts; there are 59 draws per arm.
x <- c(5,33,10,6,2,18,19,7,21,13,36,23,22,12,26,27,
       39,17,4,42,20,14,35,3,28,8,15,1,16,29,9,11)
y <- c(41,50,55,63,34,40,53,58,61,30,38,52,49,31,48,45,
       44,37,62,57,46,32,60,64,51,25,56,54,43,47,24,59)
ns <- asNamespace("TruncCopulaGOF")
counts <- new.env(parent=emptyenv())
counts$hazard <- counts$midpoint <- 0L
old <- options(TruncCopulaGOF.test_fit_counts=counts)
trace("checked_copula_fit",where=ns,print=FALSE,tracer=quote({
    tracker <- getOption("TruncCopulaGOF.test_fit_counts")
    tracker$hazard <- tracker$hazard+1L
}))
trace("midpoint_fit",where=ns,print=FALSE,tracer=quote({
    tracker <- getOption("TruncCopulaGOF.test_fit_counts")
    tracker$midpoint <- tracker$midpoint+1L
}))
set.seed(1971)
before <- .Random.seed
fit <- tryCatch(trunc_copula_gof(x,y,B=59L,seed=731L,
                               family=c("frank","gaussian")),
    finally={
        untrace("checked_copula_fit",where=ns)
        untrace("midpoint_fit",where=ns)
        options(old)
    })
stopifnot(counts$hazard==1L,counts$midpoint==1L,identical(before,.Random.seed),
    all(vapply(fit,inherits,logical(1),"htest")))
for(z in fit)stopifnot(z$diagnostics$score_rank==2L*length(x)-1L,
    z$diagnostics$bootstrap_refits==0L,length(z$replicates)==59L,
    z$p.value==(1+sum(z$replicates>=z$statistic))/60)
