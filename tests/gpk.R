library(kerSeg)
## Independent finite-population reference: enumerate all group labelings.
set.seed(401)
n <- 10L
x <- matrix(rnorm(3*n), n, 3L)
sigma <- sqrt(median(dist(x)^2))
K <- gaussiankernel(x)
mom <- function(g) {
    h <- setdiff(seq_len(n), g)
    c(sum(K[g,g])/(length(g)*(length(g)-1)),
      sum(K[h,h])/(length(h)*(length(h)-1)))
}
moments <- lapply(2:(n-2), function(m) {
    a <- combn(n, m, FUN=mom)
    mu <- rowMeans(a)
    V <- tcrossprod(a-mu)/ncol(a)
    list(mu=mu, V=V)
})
score <- function(g) {
    m <- length(g)
    mv <- moments[[m-1L]]
    v <- mom(g)-mv$mu
    w <- c(m,n-m)/n
    c(GPK=drop(crossprod(v,solve(mv$V,v))),
      ZW=sum(w*v)/sqrt(drop(w %*% mv$V %*% w)))
}
cuts <- 2:(n-2)
cells <- which(outer(seq_len(n), seq_len(n), function(i,j)
    j-i >= 2 & j <= n-2), arr.ind=TRUE)
groups <- list(lapply(cuts,seq_len), lapply(seq_len(nrow(cells)),
    function(k) seq.int(cells[k,1]+1L,cells[k,2])))
run <- function(whichScan, ord, perm=FALSE, B=23L) {
    k <- K[ord,ord]
    if (whichScan==1L) kerseg1(n,k,n0=2,n1=n-2,pval.appr=FALSE,pval.perm=perm,B=B)
    else kerseg2(n,k,l0=2,l1=n-2,pval.appr=FALSE,pval.perm=perm,B=B)
}
eq <- function(a,b) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),
                                                tolerance=1e-8)))
verify <- function(whichScan) {
    B <- 23L
    ord <- seq_len(n)
    g <- groups[[whichScan]]
    oracle <- function(o) vapply(g,function(u) score(o[u]),numeric(2))
    ref <- oracle(ord)
    for (j in seq_along(g)) eq(ref[,j],score(setdiff(ord,g[[j]])))
    seed <- 535L
    set.seed(seed)
    orders <- replicate(B,sample(n),simplify=FALSE)
    expected <- vapply(orders,function(o) max(oracle(o)[1,]),numeric(1))
    set.seed(seed)
    fit <- run(whichScan,ord,TRUE,B)
    loc <- which.max(ref[1,])
    if (whichScan==1L) {
        obs <- fit$stat$GPK$seq[cuts]
        zw <- fit$stat$ZW$seq[cuts]
        eq(fit$tauhat,cuts[loc])
        p <- fit$perm$GKCP
    } else {
        mat <- matrix(fit$stat$GPK$seq,n,byrow=TRUE)
        obs <- mat[cells]
        zw <- fit$stat$ZW$seq[cells]
        eq(fit$tauhat,cells[loc,])
        stopifnot(all(mat[,(n-1):n]==0))
        p <- fit$perm$GKCP$pval
    }
    cat("scan",whichScan,"locations",length(g),"first GPK (package, oracle)",
        obs[1],ref[1,1],"max errors GPK/ZW",max(abs(obs-ref[1,])),
        max(abs(zw-ref[2,])),"offered location",fit$tauhat,"\n")
    eq(obs,ref[1,]); eq(zw,ref[2,]); eq(fit$stat$GPK$Zmax,max(ref[1,]))
    ## The public interface reports a tail fraction, not the permutation maxima.
    ## Check each permutation maximum and ensure the tail comparison is untied.
    observed <- vapply(orders,function(o) run(whichScan,o)$stat$GPK$Zmax,numeric(1))
    eq(observed,expected)
    stopifnot(all(abs(expected-max(ref[1,]))>1e-8))
    eq(p,mean(expected >= max(ref[1,])))
    cat("permutations",B,"p",p,"\n")
}
for (whichScan in 1:2) verify(whichScan)
