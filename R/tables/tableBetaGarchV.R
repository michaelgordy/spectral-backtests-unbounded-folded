# ------------------------------------------------------------------------------
# Functions to generate Beta-Garch V-transformed Table (order from top to bottom) 
# where the size and power of tests are based on beta kernels and the bank model
# is a possibly misspecified GARCH model. 
# ------------------------------------------------------------------------------


sim_rejectrate_symV <- 
  function(alpha1, dgpdf, bankdists, vkeys,
           n_sample, n_pretrain, nsims, baseparam, level,
           betaparamstr) {
    
    kernwindows <- list( Narrow=c(alpha1,1),
                         Wide=c(alpha_wide(alpha1),1) )
    bk_list <- purrr::map(kernwindows,
                          ~str_to_BetaKernel(betaparamstr, .x))
    
    dogarchV <- function(n, bankdist, dgpkey, Vmodel, kernelkey) {
      custom.dist <- customDistributions(dgpkey, n+n_pretrain)
      FF <- buildF0Fhat(dgpkey, bankdist, baseparam,
                        skew=FS_char_to_numeric1(dgpkey))
   
      doOne_rugarchV(n=n, n_train = n_pretrain,
                     dgpspec=FF$F0, modelspec=FF$Fhat, 
                     Vmodel=Vmodel, kernel=bk_list[kernelkey], 
                     custom.dist=custom.dist) 
    }  
    
    varList <-
      varlist( # constructor for an object of class 'varlist'
        n.sim = list(type="N", expr = quote(m), value = nsims),
        n = list(type="frozen", value = c(n_sample)),
        bankdist = list(type="grid", expr=quote(bankdist), value=bankdists),
        dgpkey=list(type="grid", expr = quote(F), value = dgpdf$dgpkeys),
        Vmodel=list(type="grid", expr = quote(V), value = vkeys),
        kernelkey = list(type="inner",  expr = quote(Kernel), 
                         value=c('Narrow', 'Wide')))
    
    doSim_with_summary(varList, dogarchV, nsims, level)
    
  }

sim_rejectrate_adaptiveV <- 
  function(dgpdf, bankdists, vkeys,
           n_sample, n_pretrain, nsims, baseparam, alpha1,
           betaparamstr, level) {
    
    dogarchV <- function(n, bankdist, dgpkey, Vmodel) {
      custom.dist <- customDistributions(dgpkey, n+n_pretrain)
      FF <- buildF0Fhat(dgpkey, bankdist, baseparam,
                        skew=FS_char_to_numeric1(dgpkey))

      doOne_rugarchV2(n=n, n_train = n_pretrain,
                     dgpspec=FF$F0, modelspec=FF$Fhat, 
                     Vmodel=Vmodel, 
                     betastr=betaparamstr,
                     alpha1=alpha1, 
                     custom.dist=custom.dist) 
    }  
    
    varList <-
      simsalapar::varlist( # constructor for an object of class 'varlist'
        n.sim = list(type="N", expr = quote(m), value = nsims),
        n = list(type="frozen", value = c(n_sample)),
        bankdist = list(type="grid", expr=quote(bankdist), value=bankdists),
        dgpkey=list(type="grid", expr = quote(F), value = dgpdf$dgpkeys),
        Vmodel=list(type="inner", expr = quote(V), value = vkeys))
    
    zz<-doSim_with_summary(varList, dogarchV, nsims, level)
    zz$summary <- dplyr::mutate(zz$summary, Vmodel=vkeys[Vmodel])
    return(zz)
  }


sim_rejectrate_A0skewV <- 
  function(skewvals, alpha1, bankdists, vkeys,
           n_sample, n_pretrain, nsims, baseparam, level,
           betaparamstr) {
    
    kernwindows <- list( Narrow=c(alpha1,1),
                         Wide=c(alpha_wide(alpha1),1) )
    bk_list <- purrr::map(kernwindows,
                          ~str_to_BetaKernel(betaparamstr, .x))
    
    dogarchV <- function(n, bankdist, skew, Vmodel, kernelkey) {
    #  skewkey <- MASS::fractions(skew1) |> as.character()
      FF <- buildF0Fhat('A0skew', bankdist, baseparam, skew=skew) 
   
      doOne_rugarchV(n=n, n_train = n_pretrain,
                     dgpspec=FF$F0, modelspec=FF$Fhat, 
                     Vmodel=Vmodel, kernel=bk_list[kernelkey]) 
    }  
    
    varList <-
      varlist( # constructor for an object of class 'varlist'
        n.sim = list(type="N", expr = quote(m), value = nsims),
        n = list(type="frozen", value = c(n_sample)),
        bankdist = list(type="grid", expr=quote(bankdist), value=bankdists),
        skew=list(type="grid", expr = quote(F), value = skewvals),
        Vmodel=list(type="grid", expr = quote(V), value = vkeys),
        kernelkey = list(type="inner",  expr = quote(Kernel), 
                         value=c('Narrow', 'Wide')))
    
    doSim_with_summary(varList, dogarchV, nsims, level)
    
  }


gt_SkewGarchV_create_gt_tables <- function(results, params) {
  
  # Create table title and footnotes
  table_title <- "Size and power of v-transformed tests"
  footnote_size <- glue::glue(
    "2^{log(params$nsims, 2)} trials each with a backtest sample of length {params$n_testing} and an estimation pre-sample of length {params$n_training}."
  )
  footnote_kernel <- glue::glue(
    "Beta kernel with parameters {params$beta_param_str}."
  )
  
  # Define distribution display names
  #bank_dist_names <- ifelse(params$bankdists == 'std', 'Student-t', toupper(params$bankdists))
  #names(bank_dist_names) <- params$bankdists
  
  # Helper function to create GT table for a specific bank distribution
  create_bank_dist_gt <- function(bankdist, res) {
    # Get proper distribution name
    dist_name <- ifelse(bankdist == 'std', 'Student-t', toupper(bankdist))
    
    # Create and format GT table
    gt_table <- res |> 
      pivot_wider(names_from = Vmodel, values_from = rejectrate) |>
      mutate(kernel = paste0("Kernel window: ", kernelkey)) |>
      gt::gt(groupname_col = "kernelkey") |>
      gt::cols_label(Fnames = "Skew Param") |>
      gt::fmt_percent(columns = where(is.numeric), decimals = 1) |>
      gt::cols_label_with(fn = gt::md) |>
      gt::tab_header(
        title = table_title,
        subtitle = paste0('Bank assumes innovations distributed ', dist_name)
      ) |>
      gt::tab_footnote(paste(footnote_size, footnote_kernel, sep = " "))
    
    return(gt_table)
  }
  
  # Create tables for each bank distribution
  gt_tables <- tidyr::nest(results, .by = bankdist, .key = "res") |> 
    purrr::pmap(create_bank_dist_gt)
  
  # Name the tables by bank distribution
  names(gt_tables) <- params$bankdists
  
  return(gt_tables)
}

# 3. Create GT table from V-transformed simulation results
gt_rejectrate_symV <- function(results, alpha1, betaparamstr, 
                              dgpdf, bankdists,
                              n_testing, n_training, nsims) {
  # Create table title
  table_title <- "Size and power of v-transformed tests"
  
  # Create footnote components
  footnote_size <- glue::glue(
    "2^{log(nsims, 2)} trials each with a backtest sample of length {n_testing} and an estimation pre-sample of length {n_training}."
  )
  
  betacleanstr <- stringr::str_replace(betaparamstr,"_",",")
  footnote_kernel <- glue::glue(
    "Beta kernel with parameters ({betacleanstr})."
  )
  
  # Define distribution display names
 # bankdistnames <- ifelse(bankdists == 'std', 'Student-t', toupper(bankdists))
 # names(bankdistnames) <- bankdists

  res <- dplyr::select(results$summary, -dplyr::starts_with("bad")) |>
    dplyr::mutate(bankdist = dplyr::if_else(bankdist == 'std', "Student-t", toupper(bankdist))) |>
    tidyr::pivot_wider(names_from = c(bankdist, Vmodel), values_from = rejectrate) |>
    dplyr::mutate(kernelkey = paste0("Kernel window: ", kernelkey)) 
 #   dplyr::relocate(4, .after = 5)

  res <- dplyr::left_join(dgpdf,res,
                          dplyr::join_by(dgpkeys==dgpkey)) |> 
    dplyr::select(-dgpkeys)  
#    dplyr::mutate(bankdist=
#                    paste0('Bank model innovations distributed ',
#                           bankdistnames[bankdist]))  
 
  # Create and format GT table
  gt_table <- gt::gt(res, groupname_col = "kernelkey") |>
    gt::tab_spanner_delim(delim = "_") |>
    gt::cols_label(dispkeys = "") |>
    gt::fmt_percent(columns = where(is.numeric), decimals = 1) |>
    gt::fmt_passthrough(columns = c(dispkeys), escape = FALSE) |>
    gt::cols_label_with(fn = gt::md) |>
    gt::tab_header(title = table_title) |>
    gt::tab_footnote(gt::md(paste(footnote_size, footnote_kernel, sep = " ")))
  
  return(gt_table)
}

gt_rejectrate_adaptiveV <- function(results, alpha1, betaparamstr, 
                               dgpdf, bankdists,
                               n_testing, n_training, nsims) {
  # Create table title
  table_title <- "Size and power of v-transformed tests"
  
  # Create footnote components
  footnote_size <- glue::glue(
    "2^{log(nsims, 2)} trials each with a backtest sample of length {n_testing} and an estimation pre-sample of length {n_training}."
  )
  
  betacleanstr <- stringr::str_replace(betaparamstr,"_",",")
  footnote_kernel <- glue::glue(
    "Beta kernel with parameters ({betacleanstr}) on window [T({alpha1}),1]."
  )
  
  # Define distribution display names
  # bankdistnames <- ifelse(bankdists == 'std', 'Student-t', toupper(bankdists))
  # names(bankdistnames) <- bankdists
  
  res <- dplyr::select(results$summary, bankdist, dgpkey, Vmodel, rejectrate) |>
    dplyr::mutate(bankdist = toupper(bankdist)) |>
    tidyr::pivot_wider(names_from = c(bankdist, Vmodel), 
                       values_from = rejectrate) 
  #   dplyr::relocate(4, .after = 5)
  
  res <- dplyr::left_join(dgpdf,res,
                          dplyr::join_by(dgpkeys==dgpkey)) |> 
    dplyr::select(dispkeys,
                  tidyr::starts_with(bankdists[1]),
                  tidyr::starts_with(bankdists[2]))
  #    dplyr::mutate(bankdist=
  #                    paste0('Bank model innovations distributed ',
  #                           bankdistnames[bankdist]))  
  
  # Create and format GT table
  gt_table <- gt::gt(res) |>
    gt::tab_spanner_delim(delim = "_") |>
    gt::cols_label(dispkeys = "") |>
    gt::fmt_percent(columns = where(is.numeric), decimals = 1) |>
    gt::fmt_passthrough(columns = c(dispkeys), escape = FALSE) |>
    gt::cols_label_with(fn = gt::md) |>
    gt::tab_header(title = table_title) |>
    gt::tab_footnote(gt::md(paste(footnote_size, footnote_kernel, sep = " ")))
  
  return(gt_table)
}

# Use this!
gt_rejectrate_adaptiveV_stacked <- function(results, alpha1, betaparamstr, 
                                    dgpdf, bankdists,
                                    n_testing, n_training, nsims) {
  # Create table title
  table_title <- "Size and power of v-transformed tests"
  
  # Create footnote components
  footnote_size <- glue::glue(
    "2^{log(nsims, 2)} trials each with a backtest sample of length {n_testing} and an estimation pre-sample of length {n_training}."
  )
  
  betacleanstr <- paste0('\\{', stringr::str_replace(betaparamstr,"_",", "), '\\}')
  footnote_kernel <- glue::glue(
    "Beta kernel with parameters {betacleanstr} on window [T({alpha1}),1]."
  )
  footnote_headers <- 'Column headers of form $(\\delta,\\kappa)$ refer to the v-transform with fulcrum $\\delta$ and generator $\\Psi(u)=u^\\kappa$. The \\textit{identity} pre-processor is equivalent to $(\\delta=0,\\kappa=1)$ and $|1-2u|$ equivalent to $(\\delta=\\tfrac{1}{2},\\kappa=1)$.'
  
  # Define distribution display names
  # bankdistnames <- ifelse(bankdists == 'std', 'Student-t', toupper(bankdists))
  # names(bankdistnames) <- bankdists
  
  res <- dplyr::select(results$summary, bankdist, dgpkey, Vmodel, rejectrate) |>
    dplyr::mutate(bankdist = forcats::fct_rev(paste0('Bank model innovations distributed ', toupper(bankdist)))) |>
    tidyr::pivot_wider(names_from = Vmodel, values_from = rejectrate) 
  #   dplyr::relocate(4, .after = 5)
  
  res <- dplyr::left_join(dgpdf,res,
                          dplyr::join_by(dgpkeys==dgpkey)) |> 
    dplyr::select(-dgpkeys) 
  #    dplyr::mutate(bankdist=
  #                    paste0('Bank model innovations distributed ',
  #                           bankdistnames[bankdist]))  
  
  # Create and format GT table
  gt_table <- gt::gt(res, groupname_col = "bankdist") |>
    gt::cols_label(dispkeys = "") |>
    gt::fmt_percent(columns = where(is.numeric), decimals = 1) |>
    gt::fmt_passthrough(columns = c(dispkeys), escape = FALSE) |>
    gt::cols_label_with(fn = gt::md) |>
    gt::tab_header(title = table_title) |>
    gt::tab_footnote(gt::md(paste(footnote_size, footnote_kernel, footnote_headers, sep = " ")))
  
  return(gt_table)
}

gt_rejectrate_asymV <- function(results, alpha1, betaparamstr, dgpdf, bankdists,
                                  n_testing, n_training, nsims) {
  
  # Create table title and footnotes
  table_title <- "Size and power of v-transformed tests"
  footnote_size <- glue::glue(
    "2^{log(nsims, 2)} trials each with a backtest sample of length {n_testing} and an estimation pre-sample of length {n_training}."
  )
  betacleanstr <- stringr::str_replace(betaparamstr,"_",",")
  footnote_kernel <- glue::glue(
    "Beta kernel with parameters ({betacleanstr})."
  )
  
  # Define distribution display names
  #bank_dist_names <- ifelse(params$bankdists == 'std', 'Student-t', toupper(params$bankdists))
  #names(bank_dist_names) <- params$bankdists
  
  # Helper function to create GT table for a specific bank distribution
  create_bank_dist_gt <- function(bankdist, res) {
    # Get proper distribution name
    # dist_name <- ifelse(bankdist == 'std', 'Student-t', toupper(bankdist))
    dist_name <- toupper(bankdist)

    # Create and format GT table
    gt_table <- res |> 
      tidyr::pivot_wider(names_from = Vmodel, values_from = rejectrate) |>
      dplyr::mutate(kernelkey = paste0("Kernel window: ", kernelkey)) |>
      gt::gt(groupname_col = "kernelkey") |>
      gt::fmt_percent(columns = where(is.numeric), decimals = 1) |>
      gt::cols_label_with(fn = gt::md) |>
      gt::tab_header(
        title = table_title,
        subtitle = paste0('Bank assumes innovations distributed ', dist_name)
      ) |>
      gt::tab_footnote(paste(footnote_size,  footnote_kernel, sep = " "))
    
    return(gt_table)
  }
  
  # Create tables for each bank distribution
  #  ss <- results$summary$skew |> as.character() |> as.numeric() |>
  #    MASS::fractions() |> as.character()
  res <- dplyr::ungroup(results$summary) 
  gt_tables <- dplyr::left_join(dgpdf,res,
                          dplyr::join_by(dgpkeys==dgpkey)) |> 
    dplyr::select(-dgpkeys, -dplyr::starts_with("bad")) |>
    tidyr::nest(.by = bankdist, .key = "res") |> 
    purrr::pmap(create_bank_dist_gt)
  
  # Name the tables by bank distribution
  names(gt_tables) <- bankdists
  
  return(gt_tables)
}


gt_rejectrate_A0skewV <- function(results, alpha1, betaparamstr, bankdists,
                                  n_testing, n_training, nsims) {
  
  # Create table title and footnotes
  table_title <- "Size and power of v-transformed tests"
  footnote_size <- glue::glue(
    "2^{log(nsims, 2)} trials each with a backtest sample of length {n_testing} and an estimation pre-sample of length {n_training}."
  )
  betacleanstr <- stringr::str_replace(betaparamstr,"_",",")
  footnote_kernel <- glue::glue(
    "Beta kernel with parameters ({betacleanstr})."
  )
  
  # Define distribution display names
  #bank_dist_names <- ifelse(params$bankdists == 'std', 'Student-t', toupper(params$bankdists))
  #names(bank_dist_names) <- params$bankdists
  
  # Helper function to create GT table for a specific bank distribution
  create_bank_dist_gt <- function(bankdist, res) {
    # Get proper distribution name
    dist_name <- ifelse(bankdist == 'std', 'Student-t', toupper(bankdist))
 
    factortofractionchar <- function(x) {
      as.character(x) |> as.numeric() |>
        MASS::fractions() |> as.character()
    }
    
    # Create and format GT table
    gt_table <- res |> 
      tidyr::pivot_wider(names_from = Vmodel, values_from = rejectrate) |>
      dplyr::mutate(kernelkey = paste0("Kernel window: ", kernelkey),
             skew = factortofractionchar(skew)) |>
      gt::gt(groupname_col = "kernelkey") |>
      gt::cols_label(skew = "Skew Param") |>
      gt::fmt_percent(columns = where(is.numeric), decimals = 1) |>
      gt::cols_label_with(fn = gt::md) |>
      gt::tab_header(
        title = table_title,
        subtitle = paste0('Bank assumes innovations distributed ', dist_name)
      ) |>
      gt::tab_footnote(paste(footnote_size,  footnote_kernel, sep = " "))
    
    return(gt_table)
  }
 
  # Create tables for each bank distribution
#  ss <- results$summary$skew |> as.character() |> as.numeric() |>
#    MASS::fractions() |> as.character()
  gt_tables <- dplyr::ungroup(results$summary) |> 
    dplyr::select(-dplyr::starts_with("bad")) |>
    tidyr::nest(.by = bankdist, .key = "res") |> 
    purrr::pmap(create_bank_dist_gt)
  
  # Name the tables by bank distribution
  names(gt_tables) <- bankdists
  
  return(gt_tables)
}

