# ------------------------------------------------------------------------------
# Function(s) to allow the user to call within the R scripts for retrieving
# a list of partially-filled-out functions for transformations. 
# ------------------------------------------------------------------------------

plaplace0 <- function(q) {
  ifelse(q <= 0, 0.5 * exp(sqrt(2) * q), 1 - 0.5 * exp(-sqrt(2) * q))
} 

qlaplace0 <- function(p) {
  ifelse(p <= 1/2, sqrt(0.5) * log(2 * p), -sqrt(0.5) * log(2 * (1 - p)))
}

V_F0 <- function(u, pF0, qF0, delta = 0.5, kappa = 1, xi = 1) {
  suppressWarnings(
    nq <- ifelse(u <= delta, -qF0(0.5 * u / delta), -qF0(0.5 * (1 - u) / (1 - delta)))
  )
  suppressWarnings(
    ifelse(u <= delta, (1 - u) - (1 - delta) * 2 * pF0(-kappa * nq^xi),
           u - delta * 2 * pF0(-(nq / kappa)^(1 / xi)))
  )
}

vtransform_laplace <- function(vkey=NULL) {
  if (is.null(vkey) | vkey=='identity') return(identity)
  vkey <- str_replace_all(vkey," ", "")
  if (vkey=='|1-2u|') {
    vparm <- list(delta=0.5, kappa=1, xi=1)
  } else {
    vparm <- c(eval(parse(text=paste0("list", vkey))),1) |>
      setNames(c('delta', 'kappa', 'xi'))
  }
  purrr::partial(V_F0, !!!c(list(pF0 = plaplace0, qF0 = qlaplace0), vparm)) 
}
