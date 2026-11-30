# Reproducibility guide

## Reproduction levels

Two reproduction levels are provided.

The exact programs used while developing and checking these workflows are retained under `research_history/` in the private working repository, preserving original paths and intermediate assumptions for provenance. This public repository carries one sample of that record; see [research_history/README.md](research_history/README.md). Neither is a substitute for the portable commands below.

### Analysis-level reproduction

This is the recommended workflow for checking the reported thesis results. It starts from the frozen trajectory-level summary and rebuilds every committed English table and figure.

```bash
make reproduce
```

The workflow is deterministic. Bootstrap seeds are fixed in `R/reproduce_tables.R`, and `R/validate_results.R` checks the input checksum and key numerical results.

### Full simulation-level reproduction

This workflow regenerates the synthetic epidemics, sampled pair truth, V0/V1 estimates, and final trajectory-level summary. It is substantially more expensive and creates large untracked files below `outputs/full/`.

Additional requirements:

- a Unix-like operating system with multicore support;
- an R development toolchain capable of compiling C code;
- R packages `jsonlite` and `data.table`;
- sufficient storage for simulation tracks, truth datasets, and pairwise estimates.

Install the additional package:

```r
install.packages("jsonlite")
```

#### 1. Compile the simulation engine

The engine is a derivative of a lab simulation program and is not published in this repository pending the lab's permission, so this step cannot be run here. With the engine present at `src/simulation_engine/`, it is:

```bash
make engine
```

Everything in the committed workflow (`make reproduce`) is independent of this step.

#### 2. Rebuild the mobility design

The committed design is already available at `data/design/mobility_design.json`. To regenerate it:

```bash
make mobility-design
```

#### 3. Simulate the epidemic trajectories

```bash
Rscript src/simulation/simulate_epidemics.R
```

The simulation has 30 mobility matrices and two population arms. Independent workers can be assigned subsets through `MOBSUBSET`:

```bash
MOBSUBSET=n04_low_R1,n04_mid_R1 Rscript src/simulation/simulate_epidemics.R
```

Outputs are written to `outputs/full/simulation/`.

#### 4. Build sampled-pair truth datasets

The workload is partitioned. The study used eight partitions, which can be run concurrently:

```bash
for p in 1 2 3 4 5 6 7 8; do
  Rscript src/full_pipeline/build_truth_datasets.R --part=$p --nparts=8 --cores=5 &
done
wait
```

`--nparts` is not only a scheduling choice. Each dataset's sampling seed is derived from its index within its partition, so changing the partition count changes which pairs are drawn. Use `--nparts=8` to reproduce the committed sampling; any other value produces a valid but different draw.

#### 5. Estimate transmission distances

Use the same partition scheme:

```bash
for p in 1 2 3 4 5 6 7 8; do
  Rscript src/full_pipeline/estimate_v0_v1.R --part=$p --nparts=8 --cores=5 &
done
wait
```

This is the long step. On 48 cores it takes a few hours.

#### 6. Merge partition summaries

```bash
Rscript src/full_pipeline/merge_estimation_summaries.R
```

The merged file is written to `outputs/full/tables/estimation_summary.csv`.

#### 7. Rebuild the analysis from regenerated data

```bash
ESTIMATION_SUMMARY=outputs/full/tables/estimation_summary.csv \
  Rscript R/reproduce_all.R
```

The fixed checksum test intentionally applies only to the committed frozen dataset. When `ESTIMATION_SUMMARY` points to regenerated data, compare the schema, dimensions, and result tables rather than expecting the committed checksum. If a new stochastic realization is intentionally used, update the validation assumptions before interpreting differences.

## Output interpretation

The main outcome is `delta_mae = mae_v1 - mae_v0`:

- negative: mobility-augmented V1 has lower error;
- zero: no difference;
- positive: V1 has higher error.

The bootstrap resamples mobility matrices. It does not create independent epidemic realizations and must not be interpreted as doing so.

## External TransCluster source

`src/estimation/estimators.R` contains the implemented V0 formula and V1 extension. Its optional equality self-test against a separate official TransCluster checkout requires:

```bash
TRANSCLUSTER_R_DIR=/path/to/TransCluster/R \
  Rscript src/estimation/estimators.R
```

The external TransCluster source is not vendored in this repository.

## Historical analysis record

The final workflow is intentionally shorter than the complete sequence of work performed during the project. The full code record in the private working repository includes:

- mobility-matrix construction and screening;
- epidemic simulation and simulation-engine snapshots;
- transmission-tree truth construction and sampling designs;
- V0, V1, and nearest-candidate estimation;
- v8/v9 analyses and figure/table generation;
- mutation-rate, mobility-intensity, population-size, fixed-window, and effective-distance analyses;
- matched-scenario, CTMC, waiting-time, edge-specific, and high-\(k\) audits;
- frozen intermediate implementations used to verify later changes.

Large raw trajectories and intermediate result tables are not committed. They are generated by the full pipeline into `outputs/full/`, or were inputs to historical scripts whose final consolidated result is represented by `data/processed/estimation_summary.csv`. This avoids presenting large generated artifacts as source code while preserving the programs that created and analyzed them.
