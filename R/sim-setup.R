# ------------------------------------------------------------------------------
# Functions to set-up simulations across figures and tables. 
# TODO this is merely a subset of the objects stated in the original simulation
#   setup script as I only needed this to run the figures and tables so far. 
# ------------------------------------------------------------------------------

# General functions for the simulation setup for targets
block_size <- function(nsims) max(nsims / 2^5, 1)
alpha_wide <- function(alpha_narrow) 1 - ((1 - alpha_narrow) * 2)
num_cores_safe <- function(.omit=2) 
    as.integer(parallelly::availableCores(omit=.omit))

# Detect a fraction value written in a string within parentheses
# and return it as  a numeric. 
# Example:  FS_char_to_numeric1("abc(4/5)") returns 0.8.
FS_char_to_numeric1 <- function(s) {
  v<-stringr::str_match(s,stringr::regex("\\((?<numer>\\d+)/(?<denom>\\d+)\\)"))
  if (is.na(v[1,1])) {
    return(1)   # default return
  } else {
    return(as.numeric(v[1,"numer"])/as.numeric(v[1,"denom"]))
  }
}

# Function to parse a string of the form "(x1,x2)_(x3,x4)" into list(c(x1,x2), c(x3,x4))
parse_coordinates <- function(input_string) {
  # Extract the two coordinate pairs using regex
  # First, split by the underscore
  pairs <- stringr::str_split(input_string, "_")[[1]]
  
  # For each pair, extract the numbers
  result <- lapply(pairs, function(pair) {
    # Remove parentheses and split by comma
    eval(parse(text=paste0("c", pair)))
  })
  
  return(result)
}

# Function to convert a parameter string into a beta kernel
str_to_BetaKernel <- function(sparm, .kernwindow) {
  param <- parse_coordinates(sparm)
  if (length(param)==1) {
    list(
      name=sparm,
      type='mono',
      nu=nu_beta,
      support=.kernwindow,
      param=param[[1]] )
  } else {
    list(
      name=stringr::str_replace(sparm, "_", "<br>"),
      type='multi',
      nu=nu_beta,
      correlation=rho_beta_beta,
      support=.kernwindow,
      param=param )
  }
}

# Standard "doOne" functions for simsalapar in JFECR0 when there is no v-transform
doOne <- function(n, Fmodel, kernel) {
  PIT <- Fmodel_list()[[Fmodel]](n) |> pnorm() |> pmin(1 - .Machine$double.eps)
  purrr::map_dbl(kernel, ~spectral_Ztest(.x, PIT))
}

## !!! Global vtransform_list !!!
# Same as doOne but with v-transform
doOneV <- function(n, Fmodel, Vmodel='identity', kernel) {
  PIT <- Fmodel_list()[[Fmodel]](n) |> pnorm() |>
    vtransform_laplace(Vmodel)() |> 
    pmin(1 - .Machine$double.eps)
  purrr::map_dbl(kernel, ~spectral_Ztest(.x, PIT))
}

## !!! Global vtransform_list !!!

# JFECR1 takes rugarch specifications instead.
# dgpspec is a complete specification with known coefficients.
# modelspec is a model specification with unknown coefficients.
# Vtransform is a function, not a character string referencing a position in a list.
doOne_rugarchV <- function(n,n_train, dgpspec, modelspec, Vmodel='identity', kernel,
                           custom.dist=list(name=NA, distfit=NA), vtransform_list = NULL) {

  if (isa(dgpspec, "uGARCHspec")) {
    alldata <- rpath_rugarch(n, n_train, dgpspec, custom.dist)
  } else {
    alldata <- dgpspec(n+n_train)
  }
  Vtransform <- vtransform_laplace(Vmodel)
  if (is.null(modelspec)) {
    res <- backtest_rugarchV(n, alldata, dgpspec, Vtransform, kernel, FALSE)
  } else {
    res <- backtest_rugarchV(n, alldata, modelspec, Vtransform, kernel, TRUE)
  }
  return(res)
}


backtest_rugarchV <- function(n, alldata, modelspec, 
                              Vtransform=identity, kernel, 
                              estimate_garch=TRUE) {
  
  pitsign <- 1  # normal convergence
  if (estimate_garch) {
    # Estimate on the training portion
    Fhat <- ugarchfit(modelspec, alldata, out.sample=n) 
    if (is.nan(Fhat@fit$condH)) pitsign <- -1
    setfixed(modelspec) <- as.list(coef(Fhat))
  }
  
  # Now use ugarchfilter and calculate PITs
  PIT <- ugarchfilter(alldata, spec = modelspec) |>
    pit() |> as.numeric() |>
    tail(n=n) |>
    Vtransform() |> 
    pmin(1-.Machine$double.eps)
  
  pitsign*purrr::map_dbl(kernel, ~spectral_Ztest(.x, PIT))
}

# This version accommodates scalar kernel and vector Vmodel
doOne_rugarchV2 <- function(n,n_train, dgpspec, modelspec, Vmodel, 
                        betastr, alpha1,
                        custom.dist=list(name=NA, distfit=NA)) {
  
  if (isa(dgpspec, "uGARCHspec")) {
    alldata <- rpath_rugarch(n, n_train, dgpspec, custom.dist)
  } else {
    alldata <- dgpspec(n+n_train)
  }
  if (is.null(modelspec)) {
    pitraw <- PIT_rugarchV(n, alldata, dgpspec, FALSE)
  } else {
    pitraw <- PIT_rugarchV(n, alldata, modelspec, TRUE)
  }
  pitsign <- (2*all(sign(pitraw)>=0)-1)
  transform_test <- function(vmod) {
    TT <- vtransform_laplace(vmod)
    kern <- str_to_BetaKernel(betastr, 
                              .kernwindow=c(TT(alpha1),1))
    pitV <- TT(abs(pitraw))
    spectral_Ztest(kern, pitV)
  }
  pitsign*purrr::map_dbl(Vmodel,transform_test)
}


PIT_rugarchV <- function(n, alldata, modelspec, estimate_garch) {
  
  pitsign <- 1  # normal convergence
  if (estimate_garch) {
    # Estimate on the training portion
    Fhat <- ugarchfit(modelspec, alldata, out.sample=n) 
    if (is.nan(Fhat@fit$condH)) pitsign <- -1
    setfixed(modelspec) <- as.list(coef(Fhat))
  }
  
  # Now use ugarchfilter and calculate PITs
  PIT <- ugarchfilter(alldata, spec = modelspec) |>
    pit() |> as.numeric() |>
    tail(n=n) |>
    pmin(1-.Machine$double.eps)
  
  return(pitsign*PIT)
  #purrr::map_dbl(kernel, ~spectral_Ztest(.x, PIT))
}
