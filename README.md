# MATLAB code for "Mathematical modeling of combination therapy for non-small cell lung cancer by integrating metabolic heterogeneity and immune checkpoint dynamics"

This repository contains the MATLAB implementation of the multiscale tumor–immune–metabolism model, the parameter fitting, the virtual-mouse cohort, and the intervention scans described in the manuscript by L. Du, C. Li, J. Qin and J. Lei (Tiangong University). It is the companion code for the paper; all figures in the manuscript were produced from the data shipped here.

The model couples two tumor phenotypes (oxidative `O`, glycolytic `Q`) with dendritic cells, CD4⁺/CD8⁺ T-cell subsets, five quasi-steady-state cytokines, glucose/lactate dynamics, the PD-1/PD-L1 checkpoint, and pulsed oxamate / pembrolizumab exposure. Nine state variables are integrated:

```
[O, Q, C, D, T_h, T_r, T_c, G, E]
```

---

## Contents at a glance

| Directory                           | What it does                                                    | Main entry point |
| ----------------------------------- | --------------------------------------------------------------- | ---------------- |
| `1. basic/src`                      | PSO joint fit to the four treatment arms                        | `run_fit`        |
| `1. basic/data`, `1. basic/results` | Experimental observations and fitted parameters                 | —                |
| `2. Model_sensitivity`              | LHS + PRCC global sensitivity (1000 runs, 70 parameters)        | `PRCC`           |
| `3. VP`                             | 1000 virtual mice → 119 selected, classification, densities     | `solve`          |
| `4. G`                              | High/low glucose and three mechanism-knockout scenarios         | `solve`          |
| `5. Drug/1. Time`                   | 7×7 first-dose timing scan                                      | `solve`          |
| `5. Drug/2. A`                      | 21×21 dose scan and HSA synergy surface                         | `solve`          |
| `6. AUC`                            | Day-22 biomarkers, ROC/AUC and bootstrap                        | `ROC`            |
| `Figure`                            | Plotting scripts, shared helpers, `.dat` inputs, `.png` outputs | `fig1` … `fig7`  |

The calculation and plotting stages are deliberately separated: the `export_*_data.m` functions compute every quantity a figure needs and write tab-separated `.dat` files; the `Figure/figN.m` scripts only read those files and draw. No fitting, integration or statistics is repeated at plot time.

---

## Requirements

- MATLAB **R2023b** (tested). Minimum practical version is R2022a (`clim` is used in the plotting scripts).
- **Global Optimization Toolbox** — `particleswarm`, `optimoptions`
- **Parallel Computing Toolbox** — `parpool`, `parfeval`, `fetchNext`, `addAttachedFiles` (an 8-worker local pool is used)
- **Statistics and Machine Learning Toolbox** — `tiedrank`, `ksdensity`, `corr`, `perfcurve`, `boxplot`
- `readmatrix`, `tiledlayout`/`nexttile`, `xline`/`yline`, `yyaxis` (base MATLAB in the versions above)
- About **25 MB** of disk space for the shipped `.mat`/`.dat` results and images

No external data download, no compiler and no third-party MATLAB package are required.

---

## Reproducing the figures from the shipped results

All intermediate results are included, so every figure can be replotted without rerunning the long computations. Set the repository root and call the plotting functions:

```matlab
root = '/path/to/this/repository';
addpath(fullfile(root, 'Figure'));
fig1; fig2; fig3; fig4; fig5; fig6; fig7;
```

Each `figN` writes `Figure/picture/figN.png` at 600 dpi. `Figure/config_paths.m` derives every path from its own location, so the current working directory does not matter. Helpers: `read_dat.m` / `write_dat.m` (tab-separated `.dat` with a leading `#` header), `Color_RdYlBu.m` (diverging colormap), `config_paths.m`.

> **Figure numbering.** Scripts, data folders and PNG files use *script* numbering; the manuscript uses *paper* numbering, offset by one: `figN.m` produces paper Figure N+1. Paper Figure 1 is a schematic of the regulatory network and has no plotting script.

| Paper figure | Plotting script              | Input data folder                        | Calculation module                |
| ------------ | ---------------------------- | ---------------------------------------- | --------------------------------- |
| Fig. 1       | *(schematic, not generated)* | —                                        | —                                 |
| Fig. 2       | `Figure/fig1.m`              | `Figure/fig1/data`, `Figure/shared/data` | `1. basic/src`                    |
| Fig. 3       | `Figure/fig2.m`              | `Figure/fig2/data`                       | `2. Model_sensitivity`            |
| Fig. 4       | `Figure/fig3.m`              | `Figure/fig3/data`                       | `1. basic/src`                    |
| Fig. 5       | `Figure/fig4.m`              | `Figure/fig4/data`, `Figure/shared/data` | `3. VP`                           |
| Fig. 6       | `Figure/fig5.m`              | `Figure/fig5/data`                       | `4. G`                            |
| Fig. 7       | `Figure/fig6.m`              | `Figure/fig6/data`                       | `5. Drug/1. Time`, `5. Drug/2. A` |
| Fig. 8       | `Figure/fig7.m`              | `Figure/fig7/data`                       | `6. AUC`                          |

**Running the calculation modules:** several modules contain a function named `solve` (and `solve_ODE`, `parameter_basis`, `data_P`). MATLAB resolves these by path order, so each module must be run from its own folder, in the order below.

```matlab
root = '/path/to/this/repository';

cd(fullfile(root,'1. basic','src'));           run_fit
cd(fullfile(root,'2. Model_sensitivity'));     PRCC
cd(fullfile(root,'3. VP'));                   solve
cd(fullfile(root,'4. G'));                    solve
cd(fullfile(root,'5. Drug','1. Time'));       solve
cd(fullfile(root,'5. Drug','2. A'));          solve
cd(fullfile(root,'6. AUC'));                  ROC
cd(fullfile(root,'Figure'));                  fig1; fig2; fig3; fig4; fig5; fig6; fig7
```

Each entry point calls its own `export_*_data.m` at the end, so the `.dat` inputs of the corresponding figure are refreshed automatically. The heaviest steps are `3. VP/solve` (1000 `ode15s` integrations), `5. Drug/2. A/solve` (441 regimens × 119 mice) and `5. Drug/1. Time/solve` (49 regimens × 119 mice); all are parallelised over 8 workers.

---

## Numerical settings

| Item                     | Value                                                                                                                                                                                                                                                                                                 |
| ------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| State vector             | 9 states, day 0–35                                                                                                                                                                                                                                                                                    |
| Fit integrator           | explicit forward Euler, `h = 0.01` day (`Euler_fit.m`)                                                                                                                                                                                                                                                |
| Cohort / scan integrator | `ode15s`, `RelTol = 1e-7`, `AbsTol = 1e-9`, daily output grid 0:1:35                                                                                                                                                                                                                                  |
| Tumor-volume conversion  | `V = (O+Q) * 2.572e-6 / 0.37` mm³                                                                                                                                                                                                                                                                     |
| Experimental data        | 4 arms × 7 days (`8 12 16 20 24 28 31`); arm doses `A`/`B` = `(0,0)`, `(6000,0)`, `(0,200)`, `(6000,200)`                                                                                                                                                                                             |
| PSO                      | `particleswarm`, 19 scaled parameters `q_i = p_i / base_i ∈ [0.1, 2]`, `SwarmSize = 60`, `MaxIterations = 200`, `MaxStallIterations = 30`, `FunctionTolerance = 1e-6`, `UseParallel = true`, 8 workers, `rng(2024,'twister')`; hard penalty `1e6` for `beta_Q <= beta_O` or non-physical trajectories |
| Fit quality              | `R² = 0.9859 / 0.9822 / 0.9505 / 0.9546` (arms 1–4); mean loss `0.0317`; 200 iterations, 12060 function evaluations                                                                                                                                                                                   |
| PRCC                     | 1000 LHS samples on `[0.5p, 1.5p]`, 70 scalar positive parameters, `rng(1,'twister')`, output = `C = O+Q` at day 35; Stein (1987) LHS                                                                                                                                                                 |
| Virtual cohort           | 1000 LHS samples of 6 parameters (`beta_O, beta_Q, rho_OQ, rho_QO, K_A, alpha_PB`) on `[0.5p, 1.5p]`, `rng(1,'twister')`                                                                                                                                                                              |
| Cohort screening         | keep mice whose **day-31** tumor volume lies in `[142.99, 214.63]` mm³ (the observed confidence interval) → **119** mice                                                                                                                                                                              |
| Response label           | median split of endpoint tumor burden (60 / 59)                                                                                                                                                                                                                                                       |
| Glucose scenarios        | `theta_G = 7` (high) or `1` (low) from day 15; plus `NoImmuneG`, `NoQ2O`, `NoO_Lac` knockouts; 5 × 119 = 595 trajectories                                                                                                                                                                             |
| Timing scan              | first doses 9:2:21 for both drugs (7×7 = 49 regimens), shifts `-6:2:6` around the standard schedule                                                                                                                                                                                                   |
| Dose scan                | `0:0.1:2` × standard dose (21×21 = 441 regimens); standard = 6000 µg oxamate, 200 µg pembrolizumab                                                                                                                                                                                                    |
| HSA                      | `S_hsa = min(B_oxamate, B_pembrolizumab) − B_observed`, with `B = Tumor / Tumor(1,1)`                                                                                                                                                                                                                 |
| Drug exposure            | `A(t) = Σ_i A_dose · exp(−d_A (t − t_o^i))` for `t ≥ t_o^i` (`d_A = 4`, `d_B = 0.2`) — the analytic solution of pulsed (Dirac) dosing into a linear elimination equation; `t_o = 15:28`, `t_l = [15 18 22 25]`                                                                                        |
| Cytokines                | quasi-steady-state algebraic relations, e.g. `I_2 = delta_I2Th·T_h / d_I2`; no independent cytokine ODEs or initial values                                                                                                                                                                            |
| ROC / bootstrap          | 8 day-22 biomarkers, `perfcurve`, `rng(4,'twister')`, `n_boot = 10`, 100 resamples each; same-cohort association analysis                                                                                                                                                                             |
| RNG seeds                | fit 2024, PRCC/VP 1, ROC/bootstrap 4                                                                                                                                                                                                                                                                  |

---

## Data formats

- **`.dat`** — tab-separated numeric tables with a single `#`-prefixed header naming the columns, written with 17 significant digits (`write_dat.m`) so that double precision round-trips exactly. Read with `read_dat.m`. `NaN` is written literally where a confidence bound is undefined.
- **`.mat`** — MATLAB v5/v7 compressed files. Key ones: `1. basic/results/fitted_params.mat` (fitted parameters, `bestPar`, trajectories `Y_best`, R², PSO output), `3. VP/data/VP_model_parameter.mat` (1000×6 samples), `3. VP/data/Number_VP_patients.mat` (`SampleLabel`, the 119 selected indices), `3. VP/data/Res.mat` (`response_label`), `3. VP/data/tumor.mat` (36×119 daily volumes), `3. VP/data/trajectories/mouse_*.mat` (36×9 trajectories), `5. Drug/*/data/drug_summary.mat` (endpoint grids), `6. AUC/VP_immune/immune.mat` and `AUC_results.mat`.
- **`.csv`** — `1. basic/data/experiment_data.csv` (observations), `2. Model_sensitivity/data_prcc/prcc_summary.csv` (PRCC table).
- **`.png`** — `Figure/picture/fig1.png` … `fig7.png`; `5. Drug/2. A/Regimen_Curves.png`.

The parameter names, base values and units are documented in the model-parameter table of the manuscript; `1. basic/src/parameter_basis.m` is the executable counterpart.

---

## Citation

If you use this code, please cite the accompanying manuscript:

> Du L, Li C, Qin J, Lei J. *Mathematical modeling of combination therapy for non-small cell lung cancer by integrating metabolic heterogeneity and immune checkpoint dynamics.* (Tiangong University).

The experimental tumor-volume data used for fitting are taken from the published mouse study cited in the manuscript; please cite that original work as well.

**Contact:** Jinzhi Lei ([jzlei@icloud.com](mailto:jzlei@tiangong.edu.cn)), School of Mathematical Sciences / Center for Applied Mathematics, Tiangong University, Tianjin, China.

---

## License

The MATLAB code and the result files generated by it are released under the [MIT License](LICENSE); see `LICENSE` for the full text. Please cite the accompanying manuscript when using the code.

The experimental tumor-volume observations in `1. basic/data/experiment_data.csv` come from the published mouse study cited in the manuscript and are not covered by this license; refer to the original publication for their terms of use.
