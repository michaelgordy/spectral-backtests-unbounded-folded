# ------------------------------------------------------------------------------
# Functions to generate Scaled-t Table 

sim_rejectrate_scaledt <- 
       function(kernkeys, alpha1, dgpdf, n_sample, nsims, level) {
  
  kernwindow <- c(alpha1,1)
  # bk_list <- purrr::map(kernkeys, ~str_to_BetaKernel(.x,kernwindow)) |>
  #   purrr::set_names(kernkeys)
  
  doscaledt1 <- function(n, dgpkey, kernelkey) {
    bk_list <- purrr::map(kernelkey, ~str_to_BetaKernel(.x,kernwindow)) |>
      purrr::set_names(kernelkey)
    
    PIT <- rscaled_t(dgpkey)(n) |> pnorm() |> pmin(1 - .Machine$double.eps)
    purrr::map_dbl(bk_list, ~spectral_Ztest(.x, PIT))
  }  
  
  varList <-
    varlist( # constructor for an object of class 'varlist'
      n.sim = list(type="N", expr = quote(m), value = nsims),
      n = list(type="frozen", value = c(n_sample)),
      dgpkey=list(type="grid", expr = quote(F), value = dgpdf$dgpkeys),
      kernelkey = list(type="inner",  expr = quote(Kernel), 
                       value=kernkeys))
  
  doForeach(varList, seed="seq", cluster = NULL,
                    doOne=doscaledt1, block.size = block_size(nsims), 
                    cores = num_cores_safe(),
                    exports = ls(), monitor=FALSE, 
                    extraPkgs = (.packages())) |>
    getArray() |>
    apply(1:2, function(p) mean(p<=level, na.rm=TRUE)) |> 
       as_tibble(x, rownames='kernel') |>
       pivot_longer(cols=-kernel, names_to="dgpkeys", values_to="rejectrate") |>
       pivot_wider(names_from=kernel, values_from = rejectrate)
}


gt_rejectrate_scaledt <- function(simres, alpha1, kerneltype, 
                                      dgpdf, n_sample, nsims)  {
  
  tabtit <- glue('Size and power of tests based on Beta {kerneltype}kernels')
  ffsize <- glue("2^{log(nsims,2)} trials each with a backtest sample of length {n_sample}.")
  ffkernel <- glue("Kernel window is [{alpha1},1].")
  if (kerneltype=='mono') {
    headertex <- '$(a,b)$'
  } else {
    #    headertex <- '$\\{(\\betaa_1,\\betab_1), (\\betaa_2,\\betab_2),\\}$'
    headertex <- '$\\{(a_1,b_1), (a_2,b_2),\\}$'
  }
  ffheaders <- glue('Column headers of the form {headertex} represent the parameters of the beta kernel.')

  dgpdf |>
    dplyr::mutate(dgpkeys=as.character(dgpkeys)) |>
    dplyr::left_join(simres) |> 
    dplyr::select(-dgpkeys) |>
    gt() |>
    fmt_percent(columns=where(is.numeric), decimals=1) |>
    fmt_passthrough(columns=c(dispkeys), escape=FALSE) |>
    cols_label(dispkeys="") |>
    cols_label_with(fn=gt::md) |>
    tab_header(title=tabtit)|>
    tab_footnote(md(paste(tabtit, ffsize, ffkernel, ffheaders, sep=" ")))
}

