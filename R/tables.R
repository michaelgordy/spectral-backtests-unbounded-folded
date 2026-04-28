# ------------------------------------------------------------------------------
# Script to be called from _targets.R that loads in functions used to produce
# the tables. Within tar_source(), all table scripts are called so we do not do 
# so here. This script is to define general functions that tables might share
# between them.
# ------------------------------------------------------------------------------

# General functions used across the tables' pipelines --------------------------
# Function to save the gt object
save_gt <- function(gttabl, file_name, tex = TRUE, html = TRUE) {
  if (html) gt::gtsave(gttabl, filename = paste0(file_name, ".html"), inline_css = TRUE)
  if (tex) gt::gtsave(gttabl, filename = paste0(file_name, ".tex"))
  return(invisible(NULL))
}

# Saves a list of gt objects iteratively with the suffix being the name of the list element
save_gt_list <- function(gttabl_list, base_filename, tex = TRUE, html = TRUE) {
  # Iterate through the list and save each gt table
  for (i in seq_along(gttabl_list)) {
    file_name <- paste0(base_filename, names(gttabl_list)[i], sep = "_")
    
    # Save the gt table
    if (html) gt::gtsave(gttabl_list[[i]], filename = paste0(file_name, ".html"), inline_css = TRUE)
    if (tex) gt::gtsave(gttabl_list[[i]], filename = paste0(file_name, ".tex"))
  }
  
  return(invisible(NULL))
}