# Stepwise SNP prioritization with biological priors and finite-sample calibration

Reproducibility code for the manuscript *"Stepwise SNP prioritization with
biological priors and finite-sample calibration"*.

The method is a forward stepwise variable-selection framework for fine-mapping.
At each step it scores every candidate SNP, conditional on the SNPs already
selected, by a **stepwise posterior score**. The score combines a per-SNP prior
weight with the **exact finite-sample distribution** of a Wald, Score or joint
statistic, which accounts for the variability of the residual-variance estimate
that the usual normal and chi-square approximations treat as fixed. The prior
integral is computed in closed form for NaW and ExW, by adaptive Gauss-Hermite
quadrature for AsW and AsS, and as a convergent mixture of central densities
truncated with a guaranteed error bound for NaM and ExM (`--multiple_exact TRUE`).
Six variants are studied:

| Code | Method | Family |
|------|--------|--------|
| NaW | Naive Wald | single-SNP, normal approximation with fixed variance |
| AsW | Asymptotic Wald | single-SNP, large-sample |
| ExW | Exact Wald | single-SNP, exact non-central *t* |
| AsS | Asymptotic Score | single-SNP, score test |
| NaM | Naive Multiple | joint, non-central chi-square |
| ExM | Exact Multiple | joint, exact non-central *F* |

They are compared with **SuSiE** run with the same prior weights on a synthetic
block-AR(1) LD design and on a semi-synthetic design built on real GEUVADIS cis
windows, and with SuSiE and the conditional cis scan of **QTLtools** in a cis-eQTL
application to GEUVADIS gene expression (European discovery, Yoruba replication).
Each method is evaluated at a fixed selection size and under stopping rules
(adjusted R², BIC, eBIC and posterior thresholds).

---

## Repository structure

```
.
├── README.md
├── LICENSE                     # MIT
├── install_dependencies.R      # installs all required R packages
├── run_all.sh                  # smoke run
├── data/
│   └── geuvadis_panel.txt      # population and sex of the 462 GEUVADIS individuals
└── code/                       # all scripts (run FROM this directory)
    ├── Load_packages.R
    │
    ├── # --- function libraries ---
    ├── Test_statistics_functions_optimized.R          # the six scores at fixed K, prior integrals
    ├── Test_statistics_functions_Criteria_optimized.R # the same under stopping rules
    ├── External_Comparators.R                         # SuSiE wrapper, metrics
    ├── Generate_XY_realistic.R                        # synthetic AR(1) genotypes and phenotypes
    │
    ├── # --- synthetic AR(1) design ---
    ├── Benchmark_External.R          # one simulation run (grid of n, rho, gamma, tau; fixed K or stopping rules)
    ├── run_full_plan.sh              # full simulation plan (16 runs)
    ├── sim_null_calibration.R        # exact conditional distribution under the global null
    │
    ├── # --- GEUVADIS ---
    ├── run_geuvadis_pipeline.sh      # end-to-end driver (stages below)
    ├── make_geuvadis_gene_list.R     # the 100 strongest EUR eGenes on chromosomes 1-7
    ├── fetch_geuvadis_windows.sh     # genotype download, cis windows only
    ├── prep_geuvadis_gene.R          # per-gene RDS: EUR/YRI split, normalized expression, priors
    ├── Benchmark_GEUVADIS.R          # --mode real (EUR discovery, YRI replication) or --mode semisynth
    ├── add_ldaware_replication.R     # LD-aware replication in YRI
    ├── run_semisynth30.sh            # semi-synthetic evaluation on 30 windows
    ├── run_qtltools_geuvadis100.R    # QTLtools conditional cis scan
    ├── make_qtltools_eval.R          # QTLtools selections scored like the other methods
    │
    ├── # --- tables and figures ---
    ├── make_full_plan_tables.R       # Tables 4-6 and S1-S11
    ├── make_geuvadis_plan_tables.R   # Tables 7-11, S14 and S15
    ├── figure_premium_vs_n.R         # Figure 1
    ├── figure_premium_by_prior.R     # Figure S1
    ├── make_tab_timing.R             # Table S13
    ├── make_geuvadis_cis.R           # Table S16
    ├── figure_budget_curve.R         # Figure S2
    ├── make_tab_geuvadis_r2.R        # Table S17
    │
    ├── # --- rerunning a subset of methods ---
    ├── rerun_from_config.R           # rerun with the configuration stored in a result file
    └── merge_fixed_methods.R         # merge the recomputed rows into the original file
```

**Path convention.** Every script is run *from `code/`*. Results (`results_*.rds`),
tables (`tab_*.tex`) and figures (`Figure_*.pdf`) are written to the repository
root (`../`) by default. The full simulation plan writes to `../full_plan/`.
These generated files are not tracked (see `.gitignore`).

---

## Requirements

- **R ≥ 4.0** and the packages `susieR`, `glmnet`, `MASS`, `Matrix`, `mvtnorm`,
  `doParallel`, `foreach`, `dplyr`, `tidyr`, `ggplot2`, `scales`, `statmod`,
  `data.table` and `duckdb`:

  ```bash
  Rscript install_dependencies.R
  ```

- The **GEUVADIS** analyses also need `curl`, `bcftools`, `bgzip` and `tabix`
  on the `PATH`, and the PolyFun `snpvar` table (Parquet files) in the directory
  given by `POLYFUN_DIR` (default `../polyfun_data`).
- The QTLtools comparator needs the **QTLtools 1.3.1** binary, given by
  `--bin`, by the `QTLTOOLS_BIN` environment variable or on the `PATH`.

### Computational environment

The tables, figures, GEUVADIS analyses and timings of the manuscript were
produced with R 4.4.3 (2025-02-28) on macOS (Apple M1, arm64) with the package
versions below. The full simulation plan (`run_full_plan.sh`) was run on a
Linux compute server with the same package set, and a one-replicate check with
the versions below reproduces the stored server selections exactly.

| Package | Version | Package | Version |
|---|---|---|---|
| susieR | 0.14.2 | glmnet | 4.1.10 |
| mvtnorm | 1.3.6 | statmod | 1.5.1 |
| MASS | 7.3.65 | Matrix | 1.7.5 |
| dplyr | 1.2.0 | tidyr | 1.3.2 |
| ggplot2 | 4.0.2 | scales | 1.4.0 |
| data.table | 1.18.2.1 | duckdb | 1.5.0 |
| doParallel | 1.0.17 | foreach | 1.5.2 |

External tools: QTLtools 1.3.1, bcftools, bgzip and tabix (htslib).

### Data

No genotype data are shipped. The synthetic designs are generated on the fly by
`Generate_XY_realistic.R`. The GEUVADIS analyses use public data placed in
`geuvadis_data/`: the E-GEUV-1 genotypes, which `fetch_geuvadis_windows.sh`
downloads and reduces to the cis windows, the gene quantifications
(`GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz`) and the EUR373 best
cis-association file (`EUR373.gene.cis.FDR5.best.rs137.txt.gz`). The header of
`prep_geuvadis_gene.R` lists the expected files.

The repository ships `data/geuvadis_panel.txt`, which gives the population and the
sex of the 462 individuals (373 European, 89 Yoruba), compiled from the public
E-GEUV-1 sample table. The 1000 Genomes phase 3 panel cannot replace it, because
17 of these individuals are absent from phase 3.

---

## Reproducing the results

All commands are run from `code/`. Use `--n_cores <k>` to parallelize. Every
replicate has its own seed, derived from `--seed 2026` and the cell parameters,
so a cell gives the same data whatever the grid or the subset of methods.

### 1. Synthetic AR(1) design (Tables 4-6, S1-S11)

```bash
bash run_full_plan.sh 28
```

The driver runs `Benchmark_External.R` sixteen times: n ∈ {80, 1000} × four
prior scenarios (`informative`, `uniform`, `misspecified`, `mixed`) × two modes.

- **Fixed selection size** (K = 15): τ ∈ {0.2, 0.5, 1}, the six scores and
  SuSiE with the prior weights (L = 20 effects).
- **Stopping rules** (τ = 0.2): the six scores, with all rules derived from one
  path of at most 30 steps.

Both modes use m = 5,000 SNPs in blocks of 50, 15 causal SNPs, ρ ∈ {0.8, 0.95, 0.98},
γ ∈ {0.2, 0.6, 0.9} and B = 50 replicates per cell. The outputs are
`../full_plan/results/results_full_{fixed,adaptive}_n{80,1000}_{scenario}.rds`.
The driver is idempotent and logs to `../full_plan/logs/`.

### 2. Gain against sample size (Figure 1, Figure S1)

```bash
COMMON="--design synthetic --m_synth 1000 --block_size 50 --n_causal 15 --K_fixed 15 \
  --K_mode fixed --gamma_grid 0.6 --tau_grid 0.2 --B 20 --seed 2026 \
  --multiple_exact TRUE --skip_susie TRUE --skip_lasso TRUE"
NG=50,80,150,300,600,1000
Rscript Benchmark_External.R $COMMON --scenario informative --rho_grid 0.95 --n_grid $NG \
    --outfile ../results_synth_premium_vs_n.rds
Rscript Benchmark_External.R $COMMON --scenario informative --rho_grid 0.8,0.98 \
    --n_grid 50,80,150,300,1000 --outfile ../results_synth_premium_vs_n_band.rds
for s in uniform misspecified; do
  Rscript Benchmark_External.R $COMMON --scenario $s --rho_grid 0.95 --n_grid $NG \
      --outfile ../results_synth_premium_vs_n_$s.rds
done
```

### 3. GEUVADIS application and semi-synthetic evaluation (Tables 7-11, S13-S17)

```bash
POLYFUN_DIR=/path/to/polyfun bash run_geuvadis_pipeline.sh 7
```

The driver is idempotent and runs, in order:

- the eGene list and the genotype download (stages 1 and 2);
- the per-gene RDS files in `../geuvadis_rds/` (stage 3);
- the real analysis at K = 5 with BIC (`Benchmark_GEUVADIS.R --mode real`) and the
  LD-aware replication, which give `../results_geuvadis_real_ld.rds` (stages 4 and 4b);
- the stopping rules for the uniform, TSS and PolyFun priors (`--criteria ALL`),
  which give `../results_geuvadis_real_criteria.rds` (stage 4c);
- the semi-synthetic evaluation on 30 windows (`run_semisynth30.sh`, n ∈ {80, 373},
  B = 50), which gives `../results_geuvadis_semisynth50_*.rds` (stage 5).

The QTLtools comparator (reference rows of Tables 11, S14 and S15):

```bash
Rscript run_qtltools_geuvadis100.R --n_cores 3 --out ../results_qtltools_geuvadis.rds
Rscript make_qtltools_eval.R --out ../results_qtltools_eval.rds
```

The runtimes of Table S13 come from a separate real-mode run with one BLAS thread
and three workers (Apple M1, 8 GB):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript Benchmark_GEUVADIS.R --mode real \
    --rds_dir ../geuvadis_rds --multiple_exact TRUE --K_fixed 5 --adaptive TRUE \
    --skip_lasso TRUE --n_cores 3 --outfile ../results_geuvadis_real_timing.rds
```

### 4. Tables and figures

`OUT` is any output directory.

```bash
OUT=../tables; mkdir -p $OUT
# synthetic AR(1) design
Rscript make_full_plan_tables.R --plan_dir ../full_plan --out $OUT        # Tables 4-6, S1-S11
Rscript figure_premium_vs_n.R                                           # Figure 1 (../Figure_premium_vs_n.pdf)
Rscript figure_premium_by_prior.R --out $OUT/Figure_premium_by_prior.pdf  # Figure S1
Rscript sim_null_calibration.R --out $OUT/tab_null_calibration.tex        # Table S12
# GEUVADIS
Rscript make_geuvadis_plan_tables.R --results ../results_geuvadis_real_ld.rds \
    --criteria ../results_geuvadis_real_criteria.rds --qtl ../results_qtltools_eval.rds \
    --rds_dir ../geuvadis_rds --semisynth .. --out $OUT                   # Tables 7-11, S14, S15
Rscript make_tab_timing.R --in ../results_geuvadis_real_timing.rds \
    --out $OUT/tab_timing.tex                                             # Table S13
Rscript make_geuvadis_cis.R --out $OUT/tab_geuvadis_ci.tex                # Table S16
Rscript figure_budget_curve.R --out $OUT/Figure_budget_curve.pdf          # Figure S2
Rscript make_tab_geuvadis_r2.R --out $OUT/tab_geuvadis_r2.tex             # Table S17
```

`sim_null_calibration.R` simulates its own data (B = 500 per sample size). Tables
1, 2, 3 and 12 are written by hand.

### 5. Rerunning a subset of methods

`rerun_from_config.R` reruns a script with the configuration stored in an
existing result file, for a subset of methods, and `merge_fixed_methods.R` puts
the recomputed rows back into the original file. A canary method recomputed
alongside checks that the data sets are regenerated identically.

```bash
Rscript rerun_from_config.R --orig ../full_plan/results/results_full_fixed_n80_uniform.rds \
    --script Benchmark_External.R --out ../rerun/results_full_fixed_n80_uniform.rds \
    --extra "--inhouse_only NaW,AsW,ExW,AsS --skip_susie TRUE --skip_lasso TRUE"
Rscript merge_fixed_methods.R --type external \
    --orig ../full_plan/results/results_full_fixed_n80_uniform.rds \
    --new ../rerun/results_full_fixed_n80_uniform.rds \
    --out ../merged/results_full_fixed_n80_uniform.rds --canary Naive_Wald --stamp my_fix
```

---

## Smoke run

`run_all.sh` runs a small synthetic AR(1) example (the six scores plus SuSiE) to
confirm that the installation works. It does not reproduce the manuscript.

```bash
bash run_all.sh
```

---

## License

Released under the MIT License (see `LICENSE`).

## Citation

If you use this code, please cite the accompanying manuscript. (Citation details
will be added upon publication.)
