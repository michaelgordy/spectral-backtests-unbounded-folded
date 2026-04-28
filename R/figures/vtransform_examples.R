# ------------------------------------------------------------------------------
# Functions to generate Figure of v-transform examples
# ------------------------------------------------------------------------------

# Generate Data
vtransform_generate_data <- function() {
  V_exponential <- function(u, delta = 1/2, kappa = 1, xi = 1) {
    Psi <- function(x) exp(-kappa * (-log(x))^xi)
    Psiinv <- function(x) exp(-(log(x) / (-kappa))^(1 / xi))
    ifelse(u < delta,
           (1 - u) - (1 - delta) * Psi(u / delta),
           u - delta * Psiinv((1 - u) / (1 - delta)))
  }
  
  x <- seq(0, 1, by = 0.001)
  
  dflinear <- list(
    tibble(x = x, v = V_exponential(x, 1/3), delta = '1/3'),
    tibble(x = x, v = V_exponential(x, 1/2), delta = '1/2'),
    tibble(x = x, v = V_exponential(x, 2/3), delta = '2/3')) |>
    bind_rows() |>
    mutate(delta = as.factor(delta))
  
  dfnonlinear <- list(
    tibble(x = x, v = V_exponential(x, 1/2, 2), linear = FALSE, delta = '1/2', kappa = '2'),
    tibble(x = x, v = V_exponential(x, 1/2, 1/2), linear = FALSE, delta = '1/2', kappa = '1/2')) |>
    bind_rows() |>
    mutate(kappa = as.factor(kappa))
  
  list(dflinear = dflinear, dfnonlinear = dfnonlinear)
}

# Create Plot
# Requires patchwork
vtransform_create_plot <- function(dat) {
  legfont <- 11  
  cb_palette <- c("#E69F00", "#56B4E9", "#009E73", "gold3", "#0072B2", "#D55E00", "#CC79A7")
  
  p1 <- ggplot(dat$dflinear, aes(x = x, y = v, group = delta, color = delta)) +
    geom_line() +
    xlim(c(0, 1)) +  ylim(c(0, 1)) +
    theme_bw() + 
    labs(x = 'v', y = "T(v)", color = expression(delta)) + 
    scale_color_manual(values = cb_palette[1:3]) +
    theme(legend.position = "bottom",
          legend.direction = "horizontal",
          legend.title = element_text(size = legfont),
          legend.text = element_text(size = legfont))
  
  p2 <- ggplot(dat$dfnonlinear, aes(x = x, y = v, group = kappa, color = kappa)) +
    geom_line() +
    xlim(c(0, 1)) +  ylim(c(0, 1)) +
    theme_bw() + 
    labs(x = 'v', y = NULL, color = expression(kappa)) + 
    scale_color_manual(values = cb_palette[4:5]) +
    theme(legend.position = "bottom",
          legend.direction = "horizontal",
          legend.title = element_text(size = legfont),
          legend.text = element_text(size = legfont),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  patchwork::wrap_plots(p1,p2, nrow=1)
}
