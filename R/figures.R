# ------------------------------------------------------------------------------
# Script to be called from _targets.R that loads in functions used to produce
# the figures. Within tar_source(), all figure scripts are called so we do not do
# so here. This script is to define general functions that figures might share
# between them.
# ------------------------------------------------------------------------------

# General functions used across the figures' pipelines -------------------------
# Function to save each ggplot
save_plot <- function(plot, filename, width, height, ggplot = TRUE) {
  if (ggplot) {
    ggsave(filename = filename, plot = plot, width = width, height = height, units = "in")
  } else { # ggsave has an issue with mishandling gammas in the legend
    grDevices::cairo_pdf(filename, width = width, height = height)
    print(plot)
    dev.off()
  }
  invisible(filename) # Need to return a character for targets
}

# Helper function for defining the figure information
create_fig_info <- function(num, width, height, output_dir) {
  list(
    name = paste0(output_dir, "figure", num, ".pdf"),
    width = width,
    height = height
  )
}

# Wrapper function for save_plot() given the output from create_fig_info()
save_figure_plot <- function(plot, info, use_grdevices = TRUE) {
  if (use_grdevices) {
    save_plot(plot, info$name, info$width, info$height)
  } else {
    save_plot(plot, info$name, info$width, info$height, FALSE)
  }
}
