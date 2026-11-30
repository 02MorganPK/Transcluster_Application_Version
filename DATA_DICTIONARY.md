# Data dictionary

## `data/processed/estimation_summary.csv`

Each row summarizes estimator performance for one simulated trajectory, epidemic phase, sampling-window width, validation design, mutation rate, and maximum evaluated true transmission distance.

| Column | Definition |
|---|---|
| `run_id` | Population arm, mobility design, and simulation seed identifier |
| `phase` | Epidemic phase used for sampling |
| `width` | Sampling-window width in years |
| `design` | Pair-sampling design: `n300` or `strat500` |
| `lambda_mut` | Mutation-event clock rate used to generate genetic distances |
| `cap` | Maximum included true transmission distance |
| `n` | Number of evaluated pairs in the row |
| `mae_v0` | Mean absolute error of baseline TransCluster V0 |
| `mae_v1` | Mean absolute error of mobility-augmented V1 |
| `mae_v1u` | Mean absolute error of the susceptible-population-weighted V1 variant |
| `mae_v1perm` | Mean absolute error after pairwise city-label permutation |
| `mae_v1relab` | Mean absolute error after a bijective city relabeling |
| `bias_v0` | Mean signed error of V0 |
| `bias_v1` | Mean signed error of V1 |
| `grid_tail_max` | Maximum posterior mass estimated beyond the finite computation grid |
| `mobility_id` | Mobility-matrix identifier |
| `pop_arm` | Equal- or unequal-city-population simulation arm |
| `n_cities` | Number of cities |
| `level` | Mobility category: low, medium, high, or uniform |
| `k_eff` | Effective mixing-distance summary of the mobility matrix |
| `lam2` | Second eigenvalue summary of the routing matrix |
| `s_mob` | Mobility-design separation score |
| `g_v1` | `mae_v1 - mae_v0`; negative values favor V1 |
| `g_v1u` | `mae_v1u - mae_v0` |
| `g_v1perm` | `mae_v1perm - mae_v0` |
| `g_v1relab` | `mae_v1relab - mae_v0` |

The prediction target is the number of intermediate hosts, equal to the simulated edge count minus one.

## `data/design/mobility_design.json`

This file stores the 30 mobility designs used in the main simulation study. Each entry includes the city count, mobility category, replicate identifier, design diagnostics, the mobility matrix `M`, and its stationary-distribution information.
