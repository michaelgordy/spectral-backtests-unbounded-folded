rscaled_t <- function(nu) {
  if (is.infinite(nu)) {
    return(\(n) rnorm(n))
  } else {
    return(\(n) sqrt((nu-2)/nu)*rt(n, df=nu))
  }
}

rmixt <- function(n=1, mu1 = 1, sigma1 = sqrt(2), sigma2 = sqrt(0.75), w = 0.6, df1=Inf, df2=Inf){
  mu2 <- (-1) * mu1 * w /(1-w)
  sigma <- sqrt(w*(sigma1^2 + mu1^2) + 
                  (1-w)*(sigma2^2 + mu2^2))
  samp1 <- rscaled_t(df1)(n)*sigma1 + mu1
  samp2 <- rscaled_t(df2)(n)*sigma2 + mu2
  chosen <- rbinom(n, 1, w)
  (chosen*samp1 + (1-chosen)*samp2)/sigma
}

rpath_rugarch <- function(n, n_train, dgpspec, custom.dist = list(name = NA, distfit = NA)) {
  Fdgppath <- ugarchpath(dgpspec, n.sim = n_train + n, custom.dist = custom.dist)
  Fdgppath@path$seriesSim # training and testing samples conjoined
}

# Simulate path for generic GARCH-t
# omega is constant in variance equation
# alpha are the ARCH param, i.e., coeff on lagged y
# beta are the GARCH param, i.e., coeff on lagged variance
rpath_garcht <- function(n, omega, alpha, beta, shape, burn = 10) {
  stopifnot(sum(alpha) + sum(beta) < 1)
  y <- h <- rep(0, n + burn)
  epsilon <- sqrt((shape - 2) / shape) * rt(n + burn, shape)
  h[1] <- omega / (1 - sum(alpha) - sum(beta))
  y[1] <- sqrt(h[1]) * epsilon[1]
  for (k in 2:length(y)) {
    h[k] <- omega + alpha * y[k - 1]^2 + beta * h[k - 1]
    y[k] <- sqrt(h[k]) * epsilon[k]
  }
  tail(y, n)
}

# Guts for the rPIT() function with additional information
simgarchPIT <- function(dgpkey, bankdist, baseparam, 
                        skew=1, n_test, n_train) {
  custom.dist <- customDistributions(dgpkey, n_test+n_train)
  FF <- buildF0Fhat(dgpkey, bankdist, baseparam, skew)
  Fhatspec <- FF$Fhat
  Fdgppath <- ugarchpath(FF$F0, n.sim=n_train+n_test,
                         custom.dist=custom.dist)
  alldata <- Fdgppath@path$seriesSim 
  Fhat <- ugarchfit(FF$Fhat, alldata, out.sample=n_test) 
  setfixed(Fhatspec) <- as.list(coef(Fhat))
  filter1 <- ugarchfilter(alldata, spec = Fhatspec)
  # return the PIT
  u <- pit(filter1) |> as.numeric() |> tail(n=n_test) 
  list(pit=u, fitmodel=Fhat, F0=FF$F0, Fhat=FF$Fhat)
}

rPIT <- function(dgpkey, bankdist='std', baseparam, 
                 skew=1, Vmodel='identity', 
                 n_test=25000, n_train=25000) {
  s <- simgarchPIT(dgpkey, bankdist, baseparam, skew, n_test, n_train)
  vtransform_laplace(Vmodel)(s$pit) 
}


# Specifications used for true DGP.
# Unless otherwise stated, distribution model matches A0.
#
# H0est is the null so the bank model only has estimation error
# HT1 differs from A0 only in the kurtosis of the distribution model
# GJR1 is a GJR-GARCH
# Models from Du & Escanciano,
#   DE_H0 is AR(1)-GARCH(1,1) model 
#   DE_A2 is GARCH(1,1)-M
#   DE_A3 is AR(1)-ARCH(2) 


buildparams <- function(distmodel, garchparm) {
  shapelist <- list(std=garchparm$shape_t,
                    sstd=garchparm$shape_t,
                    ged=garchparm$shape_ged)
  list(
    omega = garchparm$omega,   
    alpha1 = garchparm$ar1,   # ARCH term
    beta1 = garchparm$ma1,   # GARCH term
    mu = garchparm$mu,        # Mean of the process
    shape = shapelist[[tolower(distmodel)]]
  )
}

buildspec <- function(dgpkey, distmodel, garchparm=NULL) {
  vmodel_A0 <- list(model = "sGARCH", garchOrder = c(1, 1))
  mmodel_A0 <- list(armaOrder = c(0, 0), include.mean = TRUE)
  A0nullspec <- ugarchspec(
    variance.model = vmodel_A0,
    mean.model = mmodel_A0,
    distribution.model = distmodel,
  )
  # Supply parameters to A0nullspec unless dgp is H0est
  if (toupper(dgpkey) != 'H0EST') {
    params_A0 <- buildparams(distmodel, garchparm)
    if (tolower(distmodel)=='sstd') 
      params_A0$skew = garchparm$skew
    setfixed(A0nullspec) <- params_A0
  }
  
  dgp <- switch(toupper(dgpkey),
                H0 = A0nullspec,  # includes params
                H0EST = A0nullspec,   # does not include params
                A0SKEW = A0nullspec,
                DE_H0 = {
                  deh0spec <- ugarchspec(
                    variance.model = vmodel_A0,
                    mean.model = list(
                      armaOrder = c(1, 0),  # ARMA terms
                      include.mean = TRUE   # Include mean equation
                    ),
                    distribution.model = distmodel
                  )
                  params_A0$ar1 <- 0.05
                  setfixed(deh0spec) <- params_A0
                  deh0spec
                },
                DE_A2 = ugarchspec(
                  variance.model = vmodel_A0,
                  mean.model = list(
                    armaOrder = c(0, 0),  # No ARMA terms
                    archm = TRUE,
                    archpow = 2,
                    include.mean = TRUE   # Include mean equation
                  ),
                  distribution.model = distmodel,
                  fixed.pars = list(
                    omega = 0.01,   # Constant term in variance equation
                    alpha1 = 0.29,  # ARCH term
                    beta1 = 0.7,   # GARCH term
                    mu = 0,        # Mean of the process
                    archm  = 2.5,  # GARCH-in-mean parameter
                    shape = params_A0$shape      # degrees of freedom
                  )
                ),
                DE_A3 = ugarchspec(
                  variance.model = list(
                    model = "sGARCH",     # Standard GARCH model
                    garchOrder = c(2, 0)  # GARCH(1,1)
                  ),
                  mean.model = list(
                    armaOrder = c(1, 0),  # RMA terms
                    include.mean = TRUE   # Include mean equation
                  ),
                  distribution.model = distmodel, 
                  fixed.pars = list(
                    omega = 0.1,   # Constant term in variance equation
                    alpha1 = 0.1,   # ARCH1 term
                    alpha2 = 0.8,   # ARCH2 term
                    mu = 0,        # Mean of the process
                    ar1 = 0.05,     # ar1 coeff in mean model
                    shape = params_A0$shape     # degrees of freedom
                  )
                ),
                GJR1 = ugarchspec(
                  variance.model = list(
                    model = "gjrGARCH",     # Standard GARCH model
                    garchOrder = c(1, 1)  # GARCH(1,1)
                  ),
                  mean.model = mmodel_A0,
                  distribution.model = distmodel,
                  fixed.pars = list(
                    omega = 0.05,   # Constant term in variance equation
                    alpha1 = 0.05,  # ARCH term
                    beta1 = 0.85,   # GARCH term
                    gamma1 = 0.15, 
                    mu = 0,        # Mean of the process
                    shape = params_A0$shape     # degrees of freedom
                  )
                ),
                A0nullspec
  )
}

customDistributions <- function(dgpkey,ntot, nu=c(3,15)) {
  switch(dgpkey,
         mixN = list(name = dgpkey, 
                     distfit = matrix(rmixt(ntot), ncol=1)),
         mixt1 = list(name = dgpkey, 
                      distfit = matrix(rmixt(ntot,df1=nu[1], df2=nu[2]), ncol=1)),
         mixt2 = list(name = dgpkey, 
                      distfit = matrix(rmixt(ntot,df1=nu[2], df2=nu[1]), ncol=1)),
         mixNsym = list(name = dgpkey, 
                        distfit = matrix(rmixt(ntot,mu1=1, sigma1=1, sigma2=1, w=0.5), ncol=1)),
         mixt1sym = list(name = dgpkey, 
                         distfit = matrix(rmixt(ntot,mu1=1, sigma1=1, sigma2=1, w=0.5, df1=nu[1], df2=nu[2]), ncol=1)),
         mixt2sym = list(name = dgpkey, 
                         distfit = matrix(rmixt(ntot, mu1=1, sigma1=1, sigma2=1, w=0.5, df1=nu[2], df2=nu[1]), ncol=1)),
         list(name = NA, distfit = NA))
}


buildF0Fhat <- function(dgpkey, bankdist, baseparam, skew=1) {
  
  if (toupper(dgpkey)=='H0') {
    F0 <- buildspec('H0', bankdist, baseparam) 
    Fhat <- NULL
  } else {
    Fhat <- buildspec('H0est', bankdist)
    setstart(Fhat) <- buildparams(bankdist, baseparam)
    if (toupper(dgpkey)=='H0EST') { 
      F0 <- buildspec('H0', bankdist, baseparam)
    } else {
      if (skew==1) {
        trueinnov <- 'std'
      } else {
        trueinnov <- 'sstd'
        baseparam$skew <- skew
      }
      F0 <- buildspec(dgpkey, trueinnov, baseparam)
    }
  }
  return(list(F0=F0, Fhat=Fhat))
}

doSim_with_summary <- function(varList, doOne, nsims, level) {
  res1 <- doForeach(varList, seed="seq", cluster = NULL,
                    doOne=doOne, block.size = block_size(nsims), 
                    cores = num_cores_safe(),
                    exports = ls(), monitor=FALSE, 
                    extraPkgs = (.packages())) |>
    simsalapar::getArray() |>
    simsalapar::array2df(responseName = "pvalue") 
  
  d <- length(names(res1))-2  # Number of columns to group-by
  ressummary <-  dplyr::group_by(res1, across(all_of(names(res1)[1:d]))) |>
    summarize(bad.na=sum(is.na(pvalue)),
              bad.nan=sum(is.nan(pvalue)),
              bad.condH=sum(pvalue<0, na.rm=TRUE),
              rejectrate=mean(abs(pvalue)<=level, na.rm=TRUE))
  
  list(raw=res1, summary=ressummary)   
}

doSim_seq_only_summary <- function(varList, doOne, nsims, level) {
  res1 <- doLapply(varList, seed="seq",  monitor=FALSE, doOne=doOne) |>
    simsalapar::getArray() |>
    simsalapar::array2df(responseName = "pvalue") 
  
  d <- length(names(res1))-2  # Number of columns to group-by
  dplyr::group_by(res1, across(all_of(names(res1)[1:d]))) |>
    summarize(bad.na=sum(is.na(pvalue)),
              bad.nan=sum(is.nan(pvalue)),
              bad.condH=sum(pvalue<0, na.rm=TRUE),
              rejectrate=sum(abs(pvalue)<=level, na.rm=TRUE))
}

