# ------------------------------------------------------------------------------
# Functions to generate Figure 1 (order from top to bottom)
# ------------------------------------------------------------------------------

# 1. Simulation function
sim_powerbeta1 <- function(nsims, alpha1, n_sample, level, degfreedom) {
  options(warn = -1)

  # Helper function for organizing the beta kernels into doOne()
  makeBetaKernel <- function(name, a, b, support = c(alpha1, 1)) {
    list(
      name = name,
      type = 'mono',
      nu = spectralBacktest::nu_beta,
      support = support,
      param = c(a, b)
    )
  }

  kernelgrid <- expand.grid(a = seq(0.25, 8, by = 0.25), b = c(0, 0.5, 1, 2, 4, 8)) |>
    dplyr::mutate(name = stringi::stri_rand_strings(dplyr::n(), 8, '[A-Za-z]'), .before = 1)
  bk_list <- purrr::pmap(kernelgrid, function(name, a, b) makeBetaKernel(name, a, b)) |>
    purrr::set_names(kernelgrid$name) 
  
  doscaledt1 <- function(n, degfree, kernelkey) {
    PIT <- rscaled_t(degfree)(n) |> pnorm() |> pmin(1 - .Machine$double.eps)
    purrr::map_dbl(kernelkey, ~spectral_Ztest(bk_list[[.x]], PIT))
  }  

  varList <-
    varlist( # constructor for an object of class 'varlist'
      n.sim = list(type="N", expr = quote(m), value = nsims),
      n = list(type="frozen", value = c(n_sample)),
      degfree = list(type="grid", value = c(degfreedom)),
      kernelkey = list(type="inner",  expr = quote(Kernel), 
                       value=kernelgrid$name))

  lookup <- c(rejectrate=as.character(degfreedom)) # renaming columns
  res <- doForeach(varList, seed="seq", cluster = NULL,
            doOne=doscaledt1, block.size = block_size(nsims), 
            cores = num_cores_safe(),
            exports = ls(), monitor=FALSE, 
            extraPkgs = (.packages())) |>
    getArray() |>
    apply(c(1,2), function(p) mean(p<=level, na.rm=TRUE)) |>
    as_tibble(x, rownames='kernel')  |>   # as.data.frame() |>
    dplyr::bind_cols(kernelgrid) |>
    dplyr::rename(dplyr::all_of(lookup)) |>
    dplyr::select(a,b,rejectrate)
  
  options(warn = 0)
  return(res)
}

# 2. Plotting function
powerbeta1_create_plot <- function(resdf) {
  gdf <-  dplyr::mutate(resdf, bfct = as.factor(b))
  
  ggplot(gdf, aes(x = a, y = rejectrate, group = bfct, color = bfct)) +
    geom_line() +
    scale_color_viridis(discrete = TRUE) +
    scale_y_log10() +
    theme_bw() +
    labs(y = "Rejection Rate (log scale)", color = "b") +
    theme(legend.title = element_text(hjust = 0.35))
}
