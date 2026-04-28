## Empirical exercises of Section 5

Michael B. Gordy and Alexander J. McNeil, *Spectral Backtests Unbounded and Folded*, conditionally accepted to *Journal of Financial Econometrics*, April 2026.

* With the project root folder as the working directory, run `source("empirical/backtest.R")` at the `R` prompt.
* Line 19 loads an `rds` file of daily returns.  These data cannot be shared due to licensing restrictions. The data are formatted as a named list of five dataframes. 
  * The names are the index names (e.g, *SPX*).
  * The corresponding dataframes have three columns: `date`, `tot_ret_index`, `daily return`.
  * The `date` column has type `Date` (not type `character`).
  * The `tot_ret_index` column is not used.
  * Important! The `daily_return` is *cum dividend*. 
* Results are written to subfolder *output* in the project root.  
* Dependencies are a subset of the packages required by the simulation exercises. 
