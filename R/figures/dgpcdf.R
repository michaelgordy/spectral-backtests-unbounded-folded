# ------------------------------------------------------------------------------
# Functions to generate Figure labelled dgpcdf
# ------------------------------------------------------------------------------

fig_dgpcdf_generate_data <- function(PIT) {
  # Define internal F-scale function
  Fscaledt <- function(x, nu) pt(x * sqrt(nu / (nu - 2)), df = nu)
  
  # Generate Ft probability vectors based on PIT quantiles and degrees of freedom
  Ft10 <- Fscaledt(qnorm(PIT), 10)
  Ft5 <- Fscaledt(qnorm(PIT), 5)
  Ft3 <- Fscaledt(qnorm(PIT), 3)
  
  # Write dataframe with the various Ft for each given PIT value
  df <- data.frame(PIT = PIT, Normal = PIT, t10 = Ft10, t5 = Ft5, t3 = Ft3) |>
    pivot_longer(cols = c(Normal, t10, t5, t3), names_to = 'DGP', values_to = "CDF") |>
    transform(DGP = factor(DGP, levels = c('Normal', 't10', 't5', 't3'))) |>
    mutate(DGP = fct_recode(DGP, "Scaled t3" = "t3", "Scaled t5" = "t5", "Scaled t10" = "t10"))
  
  return(df)
}

fig_dgpcdf_create_plot <- function(df) {
  p <- ggplot(df, aes(x = PIT, y = CDF, colour = DGP, linetype = DGP)) +
    geom_line() +
    scale_x_continuous(breaks = c(0.95, 0.975, 0.99, 1.0)) +
    scale_color_brewer(palette = "Dark2") +
    theme_bw() +
    theme(
      legend.title = element_text(size = 13, hjust = 0.5),
      legend.text = element_text(size = 11),
      legend.position = c(0.95, 0.05),
      legend.box.just = "right",
      legend.justification = c("right", "bottom"),
      legend.key.width = unit(2.2, "line"),
      legend.background = element_rect(color = "black", linewidth = 0.5, fill = "white"),
      panel.border = element_rect(colour = 'black', linewidth = 1),
      axis.title.x = element_text(size = 13),
      axis.title.y = element_text(size = 13)
    ) +
    labs(y = expression(Pr(P[t] <= u)), x = expression(u),
         colour = "True model", linetype = "True model")
  return(p)
}
