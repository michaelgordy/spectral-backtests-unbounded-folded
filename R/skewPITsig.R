# Utility for point selection in sim_density_garch
# Purpose is to concentrate PIT points at both boundaries.
log_spaced_points <- function(start, end, n) {
  10^(seq(log10(start), log10(end), length.out = n))
}

sim_PITdensity_garch <- function(dgpdf, bankdists,
                              baseparam,
                              Vmodel='identity',
                              n_testing=50000, 
                              n_training=50000,
                              bdeestimator='kakizawa') {
  
  u1 <- log_spaced_points(1e-7,0.9,500)
  uu <- sort(c(u1, 1-u1))
  pitdensity <- function(dgpkey, bankdist) {
    db <- rPIT(dgpkey, bankdist=bankdist, baseparam=baseparam, 
               skew=FS_char_to_numeric1(dgpkey), Vmodel=Vmodel, 
               n_test=n_testing, n_train=n_training) |> 
      bde::bde(dataPointsCache = uu, estimator=bdeestimator,
               lower.limit = -1e-6, upper.limit=1+1e-6) 
    return(tibble::tibble(PIT=uu, density=bde::density(db,uu), 
                          dgpkeys=dgpkey,
                          bankdist=toupper(bankdist)))
  }
  do_by_bankdist <- function(bankdist) {
    purrr::map(as.list(dgpdf$dgpkeys),
               ~pitdensity(.x,bankdist)) |> 
      dplyr::bind_rows() |>
      dplyr::left_join(dgpdf) |>
      dplyr::select(-dgpkeys)
    
  }
  purrr::map(as.list(bankdists), do_by_bankdist) |>
    dplyr::bind_rows()
}

sim_PITecdf_garch <- function(dgpdf, bankdists,
                                 baseparam,
                                 Vmodel='identity',
                                 n_testing=50000, 
                                 n_training=50000,
                                 alpha1) {
  
  pitdf <- function(dgpkey, bankdist) {
    Fhat <- rPIT(dgpkey, bankdist=bankdist, baseparam=baseparam, 
               skew=FS_char_to_numeric1(dgpkey), Vmodel=Vmodel, 
               n_test=n_testing, n_train=n_training) |> 
      ecdf()
    u1 <- seq(0.00001,(1-alpha1)*1.01, length.out=2^8)
    # return left and right tails
    dplyr::bind_rows(
      tibble::tibble(u=u1, 
                     prob=Fhat(u1),
                     tail="left"),
      tibble::tibble(u=1-u1, 
                     prob=Fhat(1-u1),
                     tail="right")
    ) |>
      dplyr::mutate(dgpkeys=dgpkey,
                    bankdist=toupper(bankdist))
  }
  do_by_bankdist <- function(bankdist) {
    purrr::map(as.list(dgpdf$dgpkeys),
               ~pitdf(.x,bankdist)) |> 
      dplyr::bind_rows() |>
      dplyr::left_join(dgpdf) |>
      dplyr::select(-dgpkeys)
    
  }
  purrr::map(as.list(bankdists), do_by_bankdist) |>
    dplyr::bind_rows()
}

sim_PITecdf_garch_folded <- function(dgpdf, bankdists,
                              baseparam,
                              n_testing=50000, 
                              n_training=50000,
                              alpha1) {
  
  pitdf <- function(dgpkey, bankdist) {
    Fhat <- rPIT(dgpkey, bankdist=bankdist, baseparam=baseparam, 
                 skew=FS_char_to_numeric1(dgpkey), 
                 Vmodel="|1-2u|", 
                 n_test=n_testing, n_train=n_training) |> 
      ecdf()
    u1 <- seq((1-2*(1-alpha1))*0.998, 1-1e-6, length.out=2^8)
    tibble::tibble(u=u1, 
                   prob=Fhat(u1),
                   dgpkeys=dgpkey,
                   bankdist=toupper(bankdist))
  }
  do_by_bankdist <- function(bankdist) {
    purrr::map(as.list(dgpdf$dgpkeys),
               ~pitdf(.x,bankdist)) |> 
      dplyr::bind_rows() |>
      dplyr::left_join(dgpdf) |>
      dplyr::select(-dgpkeys)
    
  }
  purrr::map(as.list(bankdists), do_by_bankdist) |>
    dplyr::bind_rows()
}

# plot_density_garchskew <- function(df) {
#   
#   ggplot(df, aes(x=PIT, y=density, color=skew)) + geom_line() +
#     theme_bw() +
#     guides(color=guide_legend(position = "bottom")) + 
#     theme(
#       #legend.title=element_text(size=10),
#       legend.text=element_text(size=10),
#       #legend.justification = c("right", "bottom"),
#       #legend.key.width = unit(2.2,"line"),
#       axis.title.x = element_text(size=11),
#       axis.title.y = element_text(size=11)
#     ) 
# }

plot_df_garch_facetdgp <- function(df, bankdists, alpha1) {
  s <- stringr::str_match(df$dispkeys,'[0-9]') |>
    as.character()
  df <- dplyr::mutate(df, dispkeys=paste0("A",s)) |>
    tidyr::pivot_longer(cols=c(cdf0,cdf1),
                        names_to="whichtail",
                        values_to="prob") |>
    dplyr::mutate(whichtail = forcats::fct_recode(whichtail,
                               "Pr(PIT\u2264u)"="cdf0",
                               "1-Pr(PIT\u22641-u)"="cdf1"))
  plot_by_bankdist <- function(.bankdist)  {
    df1 <- dplyr::filter(df, bankdist==toupper(.bankdist))

    ggplot(df1, aes(x=PIT, y=prob, color=whichtail)) +
      geom_line() +
      theme_bw() +
      xlim(0.998*alpha1,1) + ylim(0.99*alpha1,1) +
      geom_abline(intercept=0, slope=1, color="black", linetype="dashed") +
      facet_wrap(vars(dispkeys), nrow=2) +
      labs(y="Probability", color=NULL) +
      guides(color=guide_legend(position = "bottom")) +
      theme(
        #legend.title=element_text(size=10),
        legend.text=element_text(size=10),
        #legend.justification = c("right", "bottom"),
        #legend.key.width = unit(2.2,"line"),
        axis.title.x = element_text(size=11),
        axis.title.y = element_text(size=11)
      )
  }
  return(purrr::map(bankdists,plot_by_bankdist))
}

# plot_df_garch_facetdgp <- function(df, bankdists, alpha1) {
#   s <- stringr::str_match(df$dispkeys,'[0-9]') |>
#     as.character()
#   df <- dplyr::mutate(df, dispkeys=paste0("A",s)) |>
#     dplyr::mutate(whichtail = forcats::fct_recode(whichtail,
#                                                   "Pr(PIT\u2264u)"="cdf0",
#                                                   "1-Pr(PIT\u22641-u)"="cdf1"))
#   plot_by_bankdist <- function(.bankdist)  {
#  
#     ggplot(df1, aes(x=PIT, y=prob, color=whichtail)) + 
#       geom_line() +
#       theme_bw() +
#       xlim(0.998*alpha1,1) + ylim(0.99*alpha1,1) +
#       geom_abline(intercept=0, slope=1, color="black", linetype="dashed") +
#       facet_wrap(vars(dispkeys), nrow=2) +
#       labs(y="Probability", color=NULL) +
#       guides(color=guide_legend(position = "bottom")) + 
#       theme(
#         #legend.title=element_text(size=10),
#         legend.text=element_text(size=10),
#         #legend.justification = c("right", "bottom"),
#         #legend.key.width = unit(2.2,"line"),
#         axis.title.x = element_text(size=11),
#         axis.title.y = element_text(size=11)
#       ) 
#   }
#   return(purrr::map(bankdists,plot_by_bankdist))
# }

plot_df_garch_facet2 <- function(df, alpha1) {
  s <- stringr::str_match(df$dispkeys,'[0-9]') |>
    as.character()
  df <- dplyr::mutate(df, dispkeys=paste0("A",s)) 
  ggplot(df, aes(x=u, y=prob, color=bankdist)) + 
      geom_line() +
      theme_bw() +
      geom_abline(intercept=0, slope=1, color="black", linetype="dashed") +
      facet_grid(rows=vars(tail), cols=vars(dispkeys),
                 scales="free_x") +
      labs(y="Pr(PIT\u2264u)", color=NULL) +
      guides(color=guide_legend(position = "bottom")) + 
      theme(
        #legend.title=element_text(size=10),
        legend.text=element_text(size=10),
        #legend.justification = c("right", "bottom"),
        #legend.key.width = unit(2.2,"line"),
        axis.title.x = element_text(size=11),
        axis.title.y = element_text(size=11)
      ) 
 }

plot_df_garch_facetfolded <- function(df) {
  s <- stringr::str_match(df$dispkeys,'[0-9]') |>
    as.character()
  df <- dplyr::mutate(df, dispkeys=paste0("A",s)) 
  ggplot(df, aes(x=u, y=prob, color=bankdist)) + 
    geom_line() +
    theme_bw() +
    xlim(min(df$u),1) + 
    ylim(min(df$u),1) +
    geom_abline(intercept=0, slope=1, color="black", linetype="dashed") +
    facet_wrap(vars(dispkeys), nrow=1) +
    labs(y="Pr(PIT\u2264u)", color=NULL) +
    guides(color=guide_legend(position = "bottom")) + 
    theme(
      #legend.title=element_text(size=10),
      legend.text=element_text(size=10),
      #legend.justification = c("right", "bottom"),
      #legend.key.width = unit(2.2,"line"),
      axis.title.x = element_text(size=11),
      axis.title.y = element_text(size=11)
    ) 
}

plot_df_garch_facetbytail <- function(df, alpha1) {
  s <- stringr::str_match(df$dispkeys,'[0-9]') |>
    as.character()
  df <- dplyr::mutate(df, dispkeys=paste0("A",s),
                          bankdist=forcats::fct_rev(bankdist)) 
  plot_by_tail <- function(tailval) {
    df1 <- dplyr::filter(df,tail==tailval)
    if (tailval=="left") {
      boxlim <- c(0,1.002*(1-alpha1))
      tix <- c(0,1-alpha1)
      legpos <- "none"
    } else {
      boxlim <- c(0.998*alpha1,1)
      tix <- c(alpha1,1)
      legpos <- guide_legend(position = "bottom", title="Bank model innovations")
    }
      
    ggplot(df1, aes(x=u, y=prob, color=bankdist)) + 
      geom_line() +
      theme_bw() + 
      xlim(boxlim[1],boxlim[2]) +
      scale_x_continuous(breaks=tix) +
      ylim(boxlim[1],boxlim[2]) +
      scale_y_continuous(breaks=tix) +
      geom_abline(intercept=0, slope=1, color="black", linetype="dashed") +
      facet_wrap(vars(dispkeys), nrow=1) + 
      labs(y="Pr(PIT\u2264u)", color=NULL) +
      guides(color=legpos) + 
      theme(
        #legend.title=element_text(size=10),
        legend.text=element_text(size=10),
        #legend.justification = c("right", "bottom"),
        #legend.key.width = unit(2.2,"line"),
        axis.title.x = element_text(size=11),
        axis.title.y = element_text(size=11),
        axis.text.x = element_text(angle = 45)
      )    
  }
  p <- purrr::map(list("left","right"), plot_by_tail) |>
    patchwork::wrap_plots(nrow=2)
  return(p)
}
