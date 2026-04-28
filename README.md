## Reproduction package for paper *Spectral Backtests Unbounded and Folded*. 

Michael B. Gordy and Alexander J. McNeil, conditionally accepted to *Journal of Financial Econometrics*, April 2026.

* All simulation exercises are implemented using the `targets` framework. With the project root folder as the working directory, run `targets::tar_make()` at the `R` prompt to execute the simulations and create the figures and tables. Code for the simulation exercises is in the *R* subfolder. 
* The *empirical* subfolder has code for the empirical studies in Section 5 of the paper. Data cannot be provided due to vendor contracts but is readily available from multiple sources.  See the README file in that subfolder.
* Results are written to subfolder *output*.  
* To speed up the simulations, we set `nsims` to `2^8` on line 35 of `_targets.R`. Change this to `2^16` to replicate the results in the paper. 
* For parsimony, this package does not include code for generating tables included in the Online Supplement.
* The code depends on our package `spectralBacktest` which is available at [Github](https://github.com/ajmcneil/spectralBacktest).
* Additional package dependencies: `rugarch`, `simsalapar`, `parallelly`, `foreach`, `purrr`, `dplyr`, `tidyr`, `tibble`, `stringi`, `stringr`, `forcats`, `skewt`, `sn`, `MASS`, `bde`, `glue`, `gt`, `ggplot2`, `viridis`, `RColorBrewer`, `patchwork`, `latex2exp`, `grDevices`.


