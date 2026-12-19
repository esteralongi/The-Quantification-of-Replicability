# The Quantification of Replicability

Code and data to reproduce the analyses, figures and tables of

> Alongi, E., Altoè, G. & Parmigiani, G. *The Quantification of Replicability* (manuscript).

The framework defines replicability in terms of parameters: each replicability question
corresponds to a region of the joint parameter space, and its posterior probability
quantifies replicability. The method is implemented in the companion R package
**[RepliBayes](https://github.com/esteralongi/RepliBayes)**; this repository contains the
scripts that apply it to the two empirical applications of the paper and produce its
figures and tables.

## Repository structure

```
motivating_example/
  fig1_two_scenarios.R          two configurations of six studies with the same meta-analysis
tyner/                          SCORE replication project (Tyner et al., 2026)
  data/tyner_274_pairs.csv      one row per claim (original + replication), from Tyner et al.'s package
  prepare_tyner_274.R           builds data/tyner_274_pairs.csv from the raw package (optional, see Data)
  tyner_analysis.R              posterior probabilities of the regions for the 232 claims
  fig_tyner_ABC.R               figure comparing Tyner et al. with the framework; table by criterion
  fig_tyner_all_criteria.R      the same figure for each criterion of Tyner et al.
  simulation/
    sim_criteria_vs_regions.R   criteria of Tyner et al. vs framework when the true effects are known
  results/                      outputs (csv); figures/ is created by the scripts
many_labs_5/                    Many Labs 5 (Ebersole et al., 2020)
  data/ml5_single_effects.csv   effect size of each laboratory, from the ML5 OSF repository
  models/                       Stan models written on the sufficient statistics of a two-group design
  templates/                    LaTeX template of the probability tree, filled by payne_direct_taxonomy.R
  fit_cache.R                   shared cache of the Stan fits: each (study, prior) is fitted once and reused
  payne_direct_taxonomy.R       Payne et al.: posterior distributions and probability tree, for one choice of priors
  payne_direct_sensitivity.R    runs payne_direct_taxonomy.R under the main and alternative priors
  si_tables.R                   LaTeX rows of the tables of Monte Carlo standard errors and prior sensitivity
  ml5_all_studies.R             the same analysis (table) for all ten studies of Many Labs 5
  all10_ml5.R                   posterior distributions of all ten studies (and a two-study comparison), from the cached fits
  simulation.R                  sensitivity of the probabilities to the between-study heterogeneity
  results/                      outputs (csv, tex); figures/ is created by the scripts
```

## Figures and tables

| Output | Script (run from the folder of the script) | File |
|---|---|---|
| Motivating example: two scenarios with the same meta-analysis | `motivating_example/fig1_two_scenarios.R` | `figures/fig1_correct.pdf` |
| SCORE: conclusions of Tyner et al. vs the framework | `tyner/tyner_analysis.R`, then `tyner/fig_tyner_ABC.R` | `figures/fig_tyner_ABC.pdf/.png` |
| SCORE: conclusions of the framework by criterion of Tyner et al. (table) | `tyner/fig_tyner_ABC.R` | `results/tyner_criteria_conclusions.csv`, `results/si_table_S1_criteria.tex` |
| SCORE: sensitivity to the probability threshold and to epsilon (table) | `tyner/fig_tyner_ABC.R` | `results/tyner_sensitivity_thresholds.csv`, `results/si_table_thresholds.tex` |
| SCORE: the same figure for each criterion of Tyner et al. | `tyner/fig_tyner_all_criteria.R` | `figures/fig_tyner_ABC_<criterion>.pdf/.png` |
| Simulation: criteria vs framework with known true effects | `tyner/simulation/sim_criteria_vs_regions.R` | `fig_sim_full.pdf`, `results/sim_criteria_vs_regions.csv` |
| Many Labs 5, Payne et al.: posterior distributions of the effects | `many_labs_5/payne_direct_taxonomy.R` | `figures/fig5_studies.pdf` |
| Many Labs 5, Payne et al.: probability tree | `many_labs_5/payne_direct_taxonomy.R` (main priors) | `results/fig5_taxonomy_payne.tex` |
| Many Labs 5, Payne et al.: Monte Carlo standard errors (table) | `many_labs_5/payne_direct_sensitivity.R`, then `si_tables.R` | `results/si_table_S2_mcse.tex` |
| Many Labs 5, Payne et al.: prior sensitivity (table) | `many_labs_5/payne_direct_sensitivity.R`, then `si_tables.R` | `results/si_table_S3_sensitivity.tex` |
| Many Labs 5: all ten studies (table) | `many_labs_5/ml5_all_studies.R` | `results/ml5_all_studies.csv`, `results/ml5_all_studies_table.tex` |
| Many Labs 5: posterior distributions of all ten studies | `many_labs_5/all10_ml5.R` | `figures/all10_ml5.pdf/.png` |
| Many Labs 5: two studies compared (Albarracín Study 5 and Vohs) | `many_labs_5/all10_ml5.R` | `figures/ml5_two_studies.pdf/.png` |
| Many Labs 5: sensitivity to the between-study heterogeneity | `many_labs_5/simulation.R` | `figures/simulation_combined.pdf/.png` |

The figure with the regions of agreement is drawn in TikZ in the manuscript. In the csv
files of Many Labs 5, the branch `retrospective (target: original)` is the *leave-one-out*
question of the paper, `prospective (parameter)` is P(beta_{S+1} in r | y) and
`prospective` is P_{r,S+1}.

## How to reproduce

Set the working directory to the folder of each script before running it.

1. **Motivating example** (base R, about a minute): `motivating_example/fig1_two_scenarios.R`.
2. **SCORE project** (no MCMC; the posteriors are in closed form):
   `tyner/tyner_analysis.R`, then `tyner/fig_tyner_ABC.R` and `tyner/fig_tyner_all_criteria.R`.
   `tyner/prepare_tyner_274.R` is needed only to rebuild `data/tyner_274_pairs.csv` from the raw data.
3. **Simulation**: `tyner/simulation/sim_criteria_vs_regions.R`. With
   `RUN_SIM <- FALSE` (default) it redraws the figures from the saved results; set
   `RUN_SIM <- TRUE` to rerun the 5000 replicates per scenario (slow; it needs the packages
   `BayesFactor` and `ReplicationSuccess`).
4. **Many Labs 5, Payne et al.** (Stan; a few minutes per prior):
   `many_labs_5/payne_direct_sensitivity.R` (it runs `payne_direct_taxonomy.R` under the
   six priors and fills the template of the probability tree with the main ones), then
   `many_labs_5/si_tables.R`. The figure of the posterior distributions is drawn by
   `payne_direct_taxonomy.R` when it is run on its own.
5. **Many Labs 5, all ten studies** (Stan; 30 fits, slow): `many_labs_5/ml5_all_studies.R`.
   Each fit is rerun with twice the iterations, from 6,000 up to 24,000, until all
   rank-normalized R-hat <= 1.01 and all bulk/tail ESS >= 400. For van Dijk et al. the
   intercepts are written in non-centred form (`models/ss_hierarchical_nc.stan`, the same
   statistical model), because in the centred form the heterogeneity of the intercepts
   mixed poorly.

The Stan fits are cached in `many_labs_5/results/fits/` (gitignored): `fit_cache.R` fits
each (study, prior) once and reuses it, so Table 1, Fig. 4 and the SI figures all come from
a single fit per configuration.

6. **Many Labs 5, posterior figures** (from the cached fits; run after step 5 so the fits
   exist): `many_labs_5/all10_ml5.R` draws the posterior distributions of all ten studies
   and the two-study comparison (Albarracín Study 5 and Vohs).
7. **Many Labs 5, heterogeneity simulation** (Stan, slow): `many_labs_5/simulation.R` varies
   the between-study heterogeneities tau_beta, tau_alpha and tau_sigma one at a time and
   recomputes the probabilities of replication.

All Stan fits use 4 chains and seed 42; the probabilities under the prior alone use 50,000
prior draws.

## Requirements

- R (>= 4.1) with `rstan` (>= 2.26), `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `metafor`, `tibble`;
  for the simulation also `BayesFactor` and `ReplicationSuccess`.
- RepliBayes, at the version used for the paper:
  ```r
  remotes::install_github("esteralongi/RepliBayes@63062a4")
  ```

## Data

- **SCORE replication project** (Tyner et al., 2026). Source: the registered, archived
  version of their repository, OSF [BZFGY](https://doi.org/10.17605/OSF.IO/BZFGY), file
  `analysis data and code package 15 Dec 2025 1708.zip`. `tyner/data/tyner_274_pairs.csv`
  contains, for the 274 claims of their main analyses, the variables used here: the partial
  correlations of the original and replication results, their (effective) degrees of freedom
  or sample sizes, and the 13 binary outcomes of Tyner et al. To rebuild it, unzip the package
  in `tyner/data-raw/` and run `tyner/prepare_tyner_274.R`.
- **Many Labs 5** (Ebersole et al., 2020). Source: OSF [7a6rd](https://osf.io/7a6rd/), file
  `Summary Effect Sizes - Single Effects (including Orig and RPP).csv`, saved here as
  `many_labs_5/data/ml5_single_effects.csv`. The random-effects estimates and heterogeneities
  of Many Labs 5 used in the table of the ten studies are typed in `ml5_all_studies.R` from
  Table 4 of Ebersole et al. (2020).
