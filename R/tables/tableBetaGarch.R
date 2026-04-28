# ------------------------------------------------------------------------------
# Functions to generate Beta-Garch Table (order from top to bottom) where the
# size and power of tests are based on beta kernels and the bank model is
# a possibly misspecified GARCH model. 


rejectrate_novtransform <- 
       function(kernkeys, alpha1, dgpdf, bankdists,
                  n_sample, n_pretrain, nsims, baseparam, level) {
  
  kernwindow <- c(alpha1,1)
  # bk_list <- purrr::map(kernkeys, ~str_to_BetaKernel(.x,kernwindow)) |>
  #   purrr::set_names(kernkeys)
  
  dogarch1 <- function(n, bankdist, dgpkey, kernelkey) {
    custom.dist <- customDistributions(dgpkey, n+n_pretrain)
    FF <- buildF0Fhat(dgpkey, bankdist, baseparam,
                      skew=FS_char_to_numeric1(dgpkey))
    bk_list <- purrr::map(kernelkey, ~str_to_BetaKernel(.x,kernwindow)) |>
      purrr::set_names(kernelkey)
    
    doOne_rugarchV(n=n, n_train = n_pretrain,
                   dgpspec=FF$F0, modelspec=FF$Fhat, 
                   kernel=bk_list, 
                   custom.dist=custom.dist) 
  }  
  
  varList <-
    varlist( # constructor for an object of class 'varlist'
      n.sim = list(type="N", expr = quote(m), value = nsims),
      n = list(type="frozen", value = c(n_sample)),
      bankdist = list(type="grid", expr=quote(bankdist), value=bankdists),
      dgpkey=list(type="grid", expr = quote(F), value = dgpdf$dgpkeys),
      kernelkey = list(type="inner",  expr = quote(Kernel), 
                       value=kernkeys))
  
  res1 <- doForeach(varList, seed="seq", cluster = NULL,
                    doOne=dogarch1, block.size = block_size(nsims), 
                    cores = num_cores_safe(),
                    exports = ls(), monitor=FALSE, 
                    extraPkgs = (.packages())) |>
    getArray()
  
  #kernelnames <- purrr::map_chr(bk_list,"name") 
  reconfigtable <- function(x) {
    as_tibble(x, rownames='kernel') |>
      #  mutate(kernel=kernkeys[kernel], .before=1) |> 
      pivot_longer(cols=-kernel, names_to="Parameters", values_to="rejectrate") |>
      pivot_wider(names_from=kernel, values_from = rejectrate) |>
      separate_wider_delim(Parameters,'.',names=c('bankdist','dgpkeys'))
  }
  
  nacheck <-  res1 |> 
    apply(1:3,function(p) sum(is.na(p))) |> 
    reconfigtable()
  nancheck <-  res1 |> 
    apply(1:3,function(p) sum(is.nan(p), na.rm=TRUE)) |> 
    reconfigtable()
  # p will be negated if condH is bad
  condHcheck <-  res1 |> 
    apply(1:3,function(p) sum(p<0, na.rm=TRUE)) |> 
    reconfigtable()
  
  rejrate <- res1 |>
    apply(1:3, function(p) {
      badp <- is.na(p) | is.nan(p)    # to exclude condH issues, OR with (sign(p)==-1)
      mean(abs(p[!badp])<=level)
    }
    ) |>
    reconfigtable()
  
  list(rejrate=rejrate, rawresult=res1, 
       nacheck=nacheck, nancheck=nancheck, condHcheck=condHcheck)
}

sim_rejectrate_novtransform <- 
  function(kernkeys, alpha1, dgpdf, bankdists,
           n_sample, n_pretrain, nsims, baseparam, level) {
    
    # kernwindow <- c(alpha1,1)
    # bk_list <- purrr::map(kernkeys, ~str_to_BetaKernel(.x,kernwindow)) |>
    #   purrr::set_names(kernkeys)
    
    dogarch1 <- function(n, bankdist, dgpkey, kernelkey) {
      custom.dist <- customDistributions(dgpkey, n+n_pretrain)
      FF <- buildF0Fhat(dgpkey, bankdist, baseparam,
                        skew=FS_char_to_numeric1(dgpkey))
      bk_list <- purrr::map(kernelkey, ~str_to_BetaKernel(.x, c(alpha1,1))) |>
        purrr::set_names(kernelkey)
      
      doOne_rugarchV(n=n, n_train = n_pretrain,
                     dgpspec=FF$F0, modelspec=FF$Fhat, 
                     kernel=bk_list, 
                     custom.dist=custom.dist) 
    }  
    
    varList <-
      varlist( # constructor for an object of class 'varlist'
        n.sim = list(type="N", expr = quote(m), value = nsims),
        n = list(type="frozen", value = c(n_sample)),
        bankdist = list(type="grid", expr=quote(bankdist), value=bankdists),
        dgpkey=list(type="grid", expr = quote(F), value = dgpdf$dgpkeys),
        kernelkey = list(type="inner",  expr = quote(Kernel), 
                         value=kernkeys))

    doSim_with_summary(varList, dogarch1, nsims, level)
  }

gt_rejectrate_novtransform <- function(simres, alpha1, kerneltype, 
                                      dgpdf, bankdists,
                                      n_sample, n_pretrain, nsims)  {
  
  tabtit <- glue('Size and power of tests based on Beta {kerneltype}kernels')
  ffsize <- glue("2^{log(nsims,2)} trials each with a backtest sample of length {n_sample} and an estimation pre-sample of length {n_pretrain}.")
  ffkernel <- glue("Kernel window is [{alpha1},1].")
  bankdistnames <- ifelse(bankdists=='std', 'Student-t', toupper(bankdists)) |>
    purrr::set_names(bankdists)
  res <- dplyr::left_join(dgpdf,simres$rejrate) |> 
    dplyr::select(-dgpkeys) 
  
  
  if (length(bankdists)==1) {
    distname <- bankdistnames[res[1,'bankdist']] |> unname()
    gttabl <- select(res, -bankdist) |> gt()
    ffdist <- glue("Bank model innovations distributed {distname}.")
  } else {
    gttabl <- res |> mutate(bankdist=
                              paste0('Bank model innovations distributed ',
                                     bankdistnames[bankdist])) |>
      gt(groupname_col = "bankdist")
    ffdist <- "Alternatives $H_0$ and \\Hnaughthat have same innovation distribution as in bank model."
  }
  
  gttabl |>
    fmt_percent(columns=where(is.numeric), decimals=1) |>
    fmt_passthrough(columns=c(dispkeys), escape=FALSE) |>
    cols_label(dispkeys="") |>
    cols_label_with(fn=gt::md) |>
    tab_header(title=tabtit)|>
    tab_footnote(md(paste(tabtit, ffsize, ffkernel, ffdist, sep=" ")))
}

gt_rejectrate_novtransform <- function(simres, alpha1, kerneltype, 
                                      dgpdf, bankdists,
                                      n_sample, n_pretrain, nsims)  {
  
  tabtit <- glue('Size and power of tests based on Beta {kerneltype}kernels')
  ffsize <- glue("2^{log(nsims,2)} trials each with a backtest sample of length {n_sample} and an estimation pre-sample of length {n_pretrain}.")
  ffkernel <- glue("Kernel window is [{alpha1},1].")
  if (kerneltype=='mono') {
    headertex <- '$(a,b)$'
  } else {
#    headertex <- '$\\{(\\betaa_1,\\betab_1), (\\betaa_2,\\betab_2),\\}$'
    headertex <- '$\\{(a_1,b_1), (a_2,b_2),\\}$'
  }
  ffheaders <- glue('Column headers of the form {headertex} represent the parameters of the beta kernel.')

  bankdistnames <- ifelse(bankdists=='std', 'Student-t', toupper(bankdists)) |>
    purrr::set_names(bankdists)
  
  res <- dplyr::select(simres$summary, -dplyr::starts_with("bad")) |>
    tidyr::pivot_wider(names_from=kernelkey, values_from = rejectrate) 

  res <- dplyr::left_join(dgpdf,res,
                          dplyr::join_by(dgpkeys==dgpkey)) |> 
    dplyr::select(-dgpkeys) |> 
    dplyr::mutate(bankdist=
                     paste0('Bank model innovations distributed ',
                            bankdistnames[bankdist]))  
  gttabl <- gt(res, groupname_col = "bankdist")
  ffdist <- "Alternatives $H_0$ and \\Hnaughthat have same innovation distribution as in bank model."
  
  gttabl |>
    fmt_percent(columns=where(is.numeric), decimals=1) |>
    fmt_passthrough(columns=c(dispkeys), escape=FALSE) |>
    cols_label(dispkeys="") |>
    cols_label_with(fn=gt::md) |>
    tab_header(title=tabtit)|>
    tab_footnote(md(paste(tabtit, ffsize, ffkernel, ffdist, ffheaders, sep=" ")))
}

