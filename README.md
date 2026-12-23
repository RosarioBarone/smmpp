# Bayesian path augmentation for latent semi-Markov modulated Poisson processes

R code accompanying the paper

> R. Barone, *Bayesian path augmentation for latent semi-Markov modulated Poisson processes*.

The code implements the path-augmentation sampler of the paper. Its ingredients are:

- a semi-Markov forward–filtering backward–sampling proposal on a sparse grid, with event-informed emissions;
- uniformization bridges conditioned on the events;
- a Metropolis–Hastings correction;
- windowed updates.

The sampler is implemented for the Gamma, log-Normal and Markov specifications. The repository also contains the WAIC computed from the continuous-time marginal likelihood (importance sampling), together with all the scripts of the simulation study (Section 5 and Section S3) and of the application (Section 6 and Section S4).

## Contents

```
R/              sampler and shared functions
  path_core.R         model-independent machinery: grid emissions, FFBS proposal,
                      uniformization bridges, Metropolis-Hastings ratio, windows,
                      importance-sampling marginal likelihood
  functions_G.R       Gamma semi-Markov model (also loads path_core.R)
  functions_LN.R      log-Normal semi-Markov model
  sampler_sim_G.R     Metropolis-within-Gibbs sampler, Gamma and Markov specifications
  sampler_sim_LN.R    Metropolis-within-Gibbs sampler, log-Normal specification
  waic_post.R         WAIC; post-run recomputation of noisy units; exact Markov likelihood
  helpers_app.R       data-driven starting values, relabelling of the states
  fs_gibbs.R          exact Gibbs sampler of Fearnhead and Sherlock (2006), Markov model
  phasetype_ml.R      maximum likelihood with phase-type sojourn times (Coxian; Gamma approximation)
  functions_sim.R     one task of the simulation study
example/
  quick_start.R       small worked example (a few minutes on a laptop)
simulations/          simulation study (Section 5 and Section S3)
  scenarios.R         data-generating processes S1-S11
  tasks.R             design (parts A-F) and settings
  sim.R, launchS.sh   parallel run (foreach/doSNOW; SLURM script for 40 cores)
  collect.R           collects results/*.rds into one file and lists missing tasks
  summarise.R         summary tables (csv)
  make_tables.R, make_tex.R, make_fig.R   tables and Figure S2 of the paper
application/          application to extreme volatility events (Section 6 and Section S4)
  make_data.R         event times (declustered exceedances) from the price series
  run_application.R   fits for K = 1, ..., 4 (four chains each), WAIC, diagnostics
  run_waic_post.R     post-run WAIC of the noisy units
  static_models.R     static benchmarks (finite mixtures, stock-specific Gamma intensities)
  figures_application.R  figures of Section S4
```

## Requirements

R (≥ 4.2). Required packages:

- **Sampler:** `mvtnorm`, `gtools`, `MASS`, `coda`, `posterior`.
- **Simulation study:** also `foreach`, `doSNOW`, `snow`, `iterators`.
- **Application data:** `readxl`, `zoo`.

```r
install.packages(c("mvtnorm", "gtools", "MASS", "coda", "posterior",
                   "foreach", "doSNOW", "snow", "iterators", "readxl", "zoo"))
```

## Quick start

```sh
cd example
Rscript quick_start.R
```

The script simulates 20 units from scenario S1 and fits the Gamma specification with 2,000 iterations. It then prints posterior means and 95% intervals next to the true values.

## Simulation study

```sh
cd simulations
sbatch launchS.sh            # or: R CMD BATCH sim.R output.out
Rscript collect.R            # optional: one file with all results, list of missing tasks
Rscript summarise.R results
Rscript make_tables.R results && Rscript make_tex.R && Rscript make_fig.R
```

- **Parts of the design** (`tasks.R`):
  - A: main study, 10 scenarios × 100 data sets × 3 specifications;
  - B: phase-type maximum likelihood;
  - C: grid and windowed updates;
  - D: exact Gibbs sampling;
  - E: prior sensitivity;
  - F: application data.
- **Restarting:** each task is saved in `results/<id>.rds` as soon as it ends, so an interrupted job can simply be resubmitted.
- **Running time:**
  - one Bayesian fit takes about 70 minutes on one core;
  - for the paper, the design was split over three jobs on 40 cores, each of which took a few days;
  - a subset of tasks can be run with a regular expression, e.g. `R CMD BATCH '--args ^A_S1_' sim.R`.
- **Part F** uses the application data (see below) and is skipped if `application/data.RData` is not available.

## Application

The data are the daily closing prices of the S&P 100 constituents from December 2021 to December 2024, downloaded from LSEG Workspace. They **cannot be redistributed** because of licensing restrictions. To reproduce the application, the prices must be downloaded from LSEG Workspace, which requires a subscription, and saved in the format described below.

`application/make_data.R` expects a file `Volatility.xlsx` laid out as follows:

- one row per stock;
- the stock name in the second column;
- two header rows below the column names;
- daily closing prices over the last 1,095 calendar days, from the most recent (first price column) to the oldest.

The script builds the event times (first day of each episode of exceedance of the 95th percentile of the three-day rolling volatility) and saves them in `data.RData`. To run the application, from the `application/` folder:

```r
source("make_data.R")         # data.RData
source("run_application.R")   # fits, WAIC (with run_waic_post.R at the end), diagnostics
source("static_models.R")     # static benchmarks
```

The scripts can be applied to any data set in the same format. `data.RData` contains a list `data` with one element per unit, each holding the event times `Y` and the horizon `TT`.

## License

MIT (see `LICENSE`).

## Citation

If you use this code, please cite the paper (see `CITATION.cff`).
