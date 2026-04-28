# ------------------------------------------------------------------------------
# This is the target "run" file for producing the figures and tables. It is 
# constructed where anything changed in the figure/table functions will trigger
# a rerun of any targets affected immediately and downstream. The "global variables"
# are defined as targets whereas changes to them will trigger a rerun to the affected
# functions. 
# ------------------------------------------------------------------------------

# Load in targets and tarchetypes (for readability)
library(targets)
library(tarchetypes)

# Source in the relevant functions from R/ directory and figures/ & tables/ subdirectories
tar_source()

# Load in R packages required by the figures and tables
tar_option_set(packages = c(
  # Packages for generating/wrangling data or computing simulation results
  "spectralBacktest", "simsalapar", "dplyr", "skewt", "purrr", "parallelly",
  "foreach", "rugarch", "forcats", "tidyr", "stringi", "glue", "stringr",
  "sn", "tibble", "MASS", "bde",
  
  # Packages for plotting or generating tables
  "ggplot2", "grDevices", "latex2exp", "viridis", "RColorBrewer", 
  "patchwork", "gt"
))
# Set general options (changes here should not trigger a rerun for any target)
options(gt.html_tag_check = FALSE)

# List all targets for figures 1 through 6 and tables 1 and 2 ------------------

# Global targets (in place of global variables)
global_targets <- list(
  tar_target(level, 0.05),
  tar_target(nsims, 2^8),  # in the paper we use 2^16
  tar_target(alpha1, 0.975),
  tar_target(n_testing, 500),
  tar_target(n_training, 2500),
  tar_target(garch_params, list(
    omega = 0.05,    # Constant term in variance equation
    ar1 = 0.1,       # ARCH term
    ma1 = 0.85,      # GARCH term
    mu = 0,          # Mean of the process
    shape_t = 5,     # Shape parameter for Student-t
    shape_ged = 1    # Shape parameter for GED
  )),
  tar_target(dgpdf_scaledt, data.frame(dgpkeys=c(Inf, 10, 5, 3),
                     dispkeys=c("Normal", 
                                paste0("STD$_{",c(10,5,3),"}$")))),
  tar_target(dgpdf, data.frame(dgpkeys=c("H0", "H0est", "DE_H0", "DE_A2", "DE_A3", 
                                         "mixN", "mixt1", "A0skew(11/10)"),
                               dispkeys=c("$H_0$", "\\Hnaughthat", 
                                          paste0("$A_",1:6,"$")))),
  tar_target(bankdists, c('std', 'ged')),
  tar_target(betaparamdefault, '(1,0)_(1,2)'),  # default kernel
  tar_target(vtransform_keys, c('identity', '|1-2u|', '(2/5,1)',
                        '(1/3,1)', '(1/2,3/4)', '(1/2,1/2)')),
  tar_target(output_figs, "output/figures/"),
  tar_target(output_tables, "output/tables/")
)

# Figure 1 targets 
fig_powerbeta1_targets <- list(
  tar_target(powerbeta1_sim_results, sim_powerbeta1(nsims, alpha1, n_testing, level, 5)),
  tar_target(powerbeta1_ggplot, powerbeta1_create_plot(powerbeta1_sim_results)),
  tar_target(fig_powerbeta1_file,  save_plot(powerbeta1_ggplot, 
                                              filename=paste0(output_figs,'powerbeta1.pdf'), 
                                              width=6.5, height=3, ggplot = TRUE), format = "file")
)

# Figure dgpcdf targets
figure_dgpcdf_targets <- list(
  tar_target(fig_dgpcdf_PIT, seq(0.9459, 0.9999, 0.0005)),
  tar_target(fig_dgpcdf_dat, fig_dgpcdf_generate_data(fig_dgpcdf_PIT)),
  tar_target(fig_dgpcdf_plot, fig_dgpcdf_create_plot(fig_dgpcdf_dat)),
  tar_target(fig_dgpcdf_plot_file,  save_plot(fig_dgpcdf_plot, 
                       filename=paste0(output_figs,'dgpcdf.pdf'), 
                       width=5, height=5, ggplot = TRUE), format = "file")
)

# Figure of vtransform examples targets
fig_vtransform_examples_targets <- list(
  tar_target(fig_vtransform_dat, vtransform_generate_data()),
  tar_target(fig_vtransform_plot, vtransform_create_plot(fig_vtransform_dat)),
  tar_target(fig_vtransform_plot_file, 
             save_plot(fig_vtransform_plot, 
                       filename=paste0(output_figs,'vtransform_examples.pdf'), 
                       width=7, height=4, ggplot = TRUE), format = "file")
)


# Monokernel scaledt targets
table_scaledt_mono_targets <- list(
  tar_target(scaledt_mono_sim_results, 
             sim_rejectrate_scaledt(kernkeys=list(  
                                                ZQn = '(1,3)',
                                                ZU =  '(1,1)',
                                                ZQp = '(3,1)', 
                                                Z1Q = '(1,1/4)',
                                                Z1E = '(1,1/8)',
                                                Z1Z = '(1,0)', 
                                                Z2Z = '(2,0)', 
                                                Z5Z = '(5,0)' ), 
                                alpha1, dgpdf_scaledt, n_testing, nsims, level)),
  tar_target(gt_scaledt_mono, 
                  gt_rejectrate_scaledt(scaledt_mono_sim_results, alpha1, 'mono', 
                                dgpdf_scaledt, n_testing, nsims)),
  tar_target(table_scaledt_mono_file, save_gt(
    gt_scaledt_mono, paste0(output_tables, "table_scaledt_mono"), tex = TRUE, html = TRUE),
    format = "file")
)

table_scaledt_bi_targets <- list(
  tar_target(scaledt_bi_sim_results, 
             sim_rejectrate_scaledt(kernkeys=list(  
               ZQQ = "(3,1)_(1,3)", 
               ZPP = "(25,1)_(1,25)",
               ZPL = "(1,0)_(1,2)", 
               ZPQ = "(2,0)_(1,3)", 
               ZPQQ = "(4,0)_(1,5)"), 
               alpha1, dgpdf_scaledt, n_testing, nsims, level)),
  tar_target(gt_scaledt_bi, 
             gt_rejectrate_scaledt(scaledt_bi_sim_results, alpha1, 'bi', 
                                   dgpdf_scaledt, n_testing, nsims)),
  tar_target(table_scaledt_bi_file, save_gt(
    gt_scaledt_bi, paste0(output_tables, "table_scaledt_bi"), tex = TRUE, html = TRUE),
    format = "file")
)

# Table Beta Garch targets
tableBetaGarch_mono_targets <- list(
  tar_target(kernkeys_mono, list(  ZQn = '(1,3)',
                                   ZU =  '(1,1)',
                                   ZQp = '(3,1)', 
                                   Z1Z = '(1,0)', 
                                   Z2Z = '(2,0)', 
                                   Z5Z = '(5,0)' )),
  tar_target(tabBetaGarch_mono_sim_results, 
             sim_rejectrate_novtransform(kernkeys_mono, alpha1, dgpdf, bankdists,
                                     n_testing, n_training, nsims, garch_params, level)), 
  tar_target(tabBetaGarch_mono_gt, 
           gt_rejectrate_novtransform(tabBetaGarch_mono_sim_results, alpha1, 'mono', dgpdf, bankdists,
                                       n_testing, n_training, nsims)), 
  
  tar_target(tabBetaGarch_mono_gt_file, save_gt(
    tabBetaGarch_mono_gt, paste0(output_tables, "tableBetaGarch_mono"), tex = TRUE, html = TRUE),
    format = "file")
)

tableBetaGarch_bi_targets <- list(
  tar_target(kernkeys_bi, list(    ZQQ = "(3,1)_(1,3)", 
                                   ZPL = "(1,0)_(1,2)", 
                                   ZPQ = "(2,0)_(1,3)", 
                                   ZPQQ = "(4,0)_(1,5)"  )),
  tar_target(tabBetaGarch_bi_sim_results, 
             sim_rejectrate_novtransform(kernkeys_bi, alpha1, dgpdf, bankdists,
                                         n_testing, n_training, nsims, garch_params, level)), 
  tar_target(tabBetaGarch_bi_gt,
             gt_rejectrate_novtransform(tabBetaGarch_bi_sim_results, alpha1, 'bi', 
                                       dgpdf, bankdists, n_testing, n_training, nsims)),
  tar_target(tabBetaGarch_bi_gt_file, save_gt(
    tabBetaGarch_bi_gt, paste0(output_tables, "tableBetaGarch_bi"), tex = TRUE, html = TRUE),
    format = "file")
)


tableBetaGarch_adaptiveV_targets <- list(
  tar_target(tabBetaGarch_adaptiveV_sim_results, 
             sim_rejectrate_adaptiveV(dgpdf, bankdists,
                                 vtransform_keys,
                                 n_testing, n_training, nsims, 
                                 garch_params, 
                                 alpha1, betaparamdefault, level)),
  tar_target(tabBetaGarch_adaptiveV_gt,
             gt_rejectrate_adaptiveV_stacked(tabBetaGarch_adaptiveV_sim_results,
                                 alpha1, betaparamdefault,
                                 dgpdf, bankdists,
                                 n_testing, n_training, nsims)),
  tar_target(tabBetaGarch_adaptiveV_gt_file, save_gt(
    tabBetaGarch_adaptiveV_gt,
    paste0(output_tables, "tableBetaGarch_adaptiveV"), tex = TRUE, html = TRUE),
    format = "file")
)


figurePITecdf_targets <- list( 
  tar_target(figPITecdf_sim_results, 
             sim_PITecdf_garch(dgpdf[-c(1,2),], bankdists,
                            baseparam=garch_params,
                            n_testing=75000,
                            n_training=50000,
                            alpha1=alpha1)),
  tar_target(figPITecdf_plot,
             plot_df_garch_facetbytail(figPITecdf_sim_results,
                                    alpha1))
)

# Combine the targets together for tar_make()
c(
  global_targets,
  table_scaledt_mono_targets, 
  table_scaledt_bi_targets, 
  tableBetaGarch_mono_targets,
  tableBetaGarch_bi_targets,
  tableBetaGarch_adaptiveV_targets,
  fig_powerbeta1_targets, 
  figure_dgpcdf_targets,
  fig_vtransform_examples_targets,
  figurePITecdf_targets
)
