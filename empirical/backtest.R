# Empirical exercises of Section 5.
# From the project root folder, run "source("empirical/backtest.R")
library(targets)

# Load the packages, kernals and parameters used in the simulation exercises
tar_load_globals()
alpha1 <- tar_read(alpha1)
bankdists <- tar_read(bankdists)
kernkeys_mono <- tar_read(kernkeys_mono)
kernkeys_bi <- tar_read(kernkeys_bi)
level <- tar_read(level)
n_testing <- tar_read(n_testing)
betaparamstr <- tar_read(betaparamdefault)
vkeys <- tar_read(vtransform_keys)
outdir <- tar_read(output_tables)

# Load the data
# See README.md on the structure of dflist
dflist <- readRDS("empirical/bloomberg/daily-returns.rds")

# In this part of the code, we divide the time-series into a training sample
# starting at date0 and a training sample comprising the final n_testing 
# observations in the time-series.
date0 <- "2005-01-01"  # first day of training sample

# Function to estimate the parameters of the bank model and (using the estimated
# parameters) obtain PIT values for the testing sample.
returnstoPIT <- function(df, bankdist) {
  bankspec <- ugarchspec(
    variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
    distribution.model = bankdist,
  )
  losses <- df |>
    mutate(date = as.Date(date, format="%Y-%m-%d")) |>
    filter(date >= date0) |>
    tidyr::drop_na() |> 
    pull(daily_return) |> (\(x) -x)()
  
  Fhat <- ugarchfit(bankspec, losses, out.sample=n_testing) 
  setfixed(bankspec) <- as.list(coef(Fhat))
  ugarchfilter(losses, spec = bankspec) |>
    pit() |> as.numeric() |> tail(n=n_testing) 
}

# PIT is a list with two elements, one for STD and one for GED.
PIT <- purrr::map(bankdists, 
                   \(s) purrr::map(dflist, ~returnstoPIT(.x, s))) |>
  purrr::set_names(bankdists)

dotest <- function(bankdist, kernel, ticker) {
  kern <- str_to_BetaKernel(kernel, c(alpha1,1))
  spectralBacktest::spectral_Ztest(kern,
                                   PIT[[bankdist]][[ticker]])
}

dotest_vtransform <- function(bankdist, vkey, ticker) {
  TT <- vtransform_laplace(vkey)
  kern <- str_to_BetaKernel(betaparamstr, 
                            .kernwindow=c(TT(alpha1),1))
  pitV <- TT(abs(PIT[[bankdist]][[ticker]]))
  spectral_Ztest(kern, pitV)
}

gt_pvalues_realdata <- function(df, kerneltype)  {
  
  tabtit <- glue('Backtest p-values of tests based on Beta {kerneltype}kernels.')
  ffsize <- glue("Total sample spans {lubridate::year(date0)}-2025 with final {n_testing} observations reserved as testing sample.")
  ffkernel <- glue("Kernel window is [{alpha1},1].")
  df1 <- df |> dplyr::mutate(bankdist=
                    paste0('Bank model innovations distributed ', 
                           toupper(bankdist))) |>
    dplyr::select(-reject) |>
    tidyr::pivot_wider(names_from = kernel, values_from = pvalue)
    
  gttabl <- gt(df1, groupname_col = "bankdist") |>  
    fmt_percent(columns=where(is.numeric), decimals=2) |>
    cols_label(ticker="") |>
    tab_header(title=tabtit)|>
    tab_footnote(md(paste(tabtit, ffsize, ffkernel, sep=" ")))
  return(gttabl)
}

gt_vtransform_pvalues_realdata <- function(df)  {
  
  tabtit <- glue('Backtest p-values of v-transformed tests.')
  ffsize <- glue("Total sample spans {lubridate::year(date0)}-2025 with final {n_testing} observations reserved as testing sample.")
  betacleanstr <- stringr::str_replace(betaparamstr,"_",",")
  ffkernel <- glue::glue(
    "Beta kernel with parameters ({betacleanstr}) on window [T({alpha1}),1]."
  )
  df1 <- df |> dplyr::mutate(bankdist=
                       paste0('Bank model innovations distributed ', 
                              toupper(bankdist))) |>
    dplyr::select(-reject) |>
    tidyr::pivot_wider(names_from = vkey, values_from = pvalue)
  
  gttabl <- gt(df1, groupname_col = "bankdist") |>  
    fmt_percent(columns=where(is.numeric), decimals=2) |>
    cols_label(ticker="") |>
    tab_header(title=tabtit)|>
    tab_footnote(md(paste(tabtit, ffsize, ffkernel, sep=" ")))
  return(gttabl)
}

dfmono <- tidyr::expand_grid(bankdist=bankdists, 
                             kernel=kernkeys_mono, 
                             ticker=names(PIT[[1]]))
dfmono <- dfmono |> mutate(pvalue = purrr::pmap_dbl(dfmono, dotest),
                           reject = pvalue<=level)
gmono <- gt_pvalues_realdata(dfmono, "mono")
save_gt(gmono, paste0(outdir,'realdata_mono'))

dfbi <- tidyr::expand_grid(bankdist=bankdists, kernel=kernkeys_bi, ticker=names(PIT[[1]]))
dfbi <- dfbi |> mutate(pvalue = purrr::pmap_dbl(dfbi, dotest),
                           reject = pvalue<=level)
gbi <- gt_pvalues_realdata(dfbi, "bi")
save_gt(gbi, paste0(outdir,'realdata_bi'))

# For tests on v-transformed PIT
dfv <- tidyr::expand_grid(bankdist=bankdists, 
                          vkey=vkeys, 
                          ticker=names(PIT[[1]]))
dfv <- dfv |> mutate(pvalue = purrr::pmap_dbl(dfv, dotest_vtransform),
                     reject = pvalue<=level)
gv <- gt_vtransform_pvalues_realdata(dfv)
save_gt(gv, paste0(outdir,'realdata_v'))

