# Causal k-Means Clustering: Simulations & Illustrative Implementation

This repository accompanies the paper **“Causal k-Means Clustering”**  
(arXiv:2405.03083)

This repository provides fully reproducible R scripts used in the paper’s simulation study and case-study emulation. All datasets are synthetic and generated to mimic the structure of the real study while preserving privacy.

### Files
- **simulation_results.R** — Monte Carlo experiments evaluating plug-in and EIF-based causal k-means.
- **check_excess_risk.R** — Analysis and visualization of excess-risk behavior (Lemma 4.2) across sample sizes.
- **case-study-emulation.R** — End-to-end demonstration of our method on simulated case-study dataset.

### Requirements
R (≥ 4.0) 

### Reproducibility
“All figures and tables in the simulation sections can be fully reproduced (up to initialization and Monte Carlo randomness) by running the scripts directly. No external data are required.”
