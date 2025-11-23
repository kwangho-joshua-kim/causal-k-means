## ============================================================
##  EIF-based Semiparametric Causal k-Means (and Plug-in) Estimator
##  - Designed for simulated datasets emulating the case study
##  - Implements cross-fitted nuisance estimation via ranger
##  - Uses a block-coordinate descent procedure (generalized Lloyd algorithm)
## ============================================================

## ---------- packages ----------
library(MASS)
# packages
need <- c("ranger","ggplot2","plotly","tidyr","dplyr","RColorBrewer")
for (p in need) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({
  library(ranger)
  library(ggplot2)
  library(plotly)
  library(tidyr)
  library(dplyr)
  library(RColorBrewer)
})

expit <- function(x) 1 / (1 + exp(-x))


## ================================================================
## PROPEL-like DGP for synthetic dataset
## ================================================================
simulate_propel <- function(n = 650, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  levs  <- paste0("C", 1:6)
  p_cl  <- c(0.17, 0.18, 0.16, 0.17, 0.17, 0.15)
  S_true <- factor(sample(levs, n, replace = TRUE, prob = p_cl), levels = levs)
  
  ## potential outcome means
  mu1_mean   <- c(C1 =  0.10, C2 =  0.05, C3 =  0.70,
                  C4 =  0.30, C5 = -0.10, C6 = -0.50)
  tau21_mean <- c(C1 = -0.40, C2 =  0.30, C3 = -0.20,
                  C4 =  0.10, C5 = -0.10, C6 = -2.20)
  tau31_mean <- c(C1 = -0.10, C2 =  0.70, C3 = -1.20,
                  C4 =  0.40, C5 =  1.70, C6 = -1.00)
  
  mu_sd  <- 0.25
  tau_sd <- 0.25
  
  mu1 <- rnorm(n, mu1_mean[S_true],   mu_sd)
  t21 <- rnorm(n, tau21_mean[S_true], tau_sd)
  t31 <- rnorm(n, tau31_mean[S_true], tau_sd)
  mu2 <- mu1 + t21
  mu3 <- mu1 + t31
  
  ## baseline covariates
  clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)
  
  age_mean <- c(C1 = 55, C2 = 62, C3 = 48,
                C4 = 57, C5 = 68, C6 = 60)
  age_sd   <- 7
  
  bmi_mean <- c(C1 = 27, C2 = 28, C3 = 30,
                C4 = 27.5, C5 = 25, C6 = 32)
  bmi_sd   <- 3.5
  
  cpm_mean <- c(C1 =   0, C2 =  10, C3 = -20,
                C4 =  15, C5 =  30, C6 = -10)
  cpm_sd   <- 25
  
  tpt_mean <- c(C1 = 15, C2 = 16, C3 = 14,
                C4 = 16, C5 = 18, C6 = 19)
  tpt_sd   <- 4
  
  gender_p <- c(C1 = 0.55, C2 = 0.48, C3 = 0.52,
                C4 = 0.49, C5 = 0.50, C6 = 0.46)
  
  smoke_p  <- c(C1 = 0.20, C2 = 0.15, C3 = 0.30,
                C4 = 0.17, C5 = 0.10, C6 = 0.42)
  
  Gender <- rbinom(n, 1, gender_p[S_true])
  Age    <- clamp(rnorm(n, age_mean[S_true], age_sd), 20, 85)
  Smoke  <- rbinom(n, 1, smoke_p[S_true])
  BMI    <- clamp(rnorm(n, bmi_mean[S_true], bmi_sd), 18, 45)
  CPM    <- clamp(rnorm(n, cpm_mean[S_true], cpm_sd), -100, 100)
  TPT    <- clamp(rnorm(n, tpt_mean[S_true], tpt_sd), 0, 32)
  
  ## SNPs
  draw_snp <- function(n_i, probs) sample(1:3, n_i, replace = TRUE, prob = probs)
  
  comt_base  <- c(0.50, 0.35, 0.15)
  htr2a_base <- c(0.50, 0.35, 0.15)
  
  oprm1_by_cl <- list(
    C1 = c(0.55, 0.30, 0.15),
    C2 = c(0.50, 0.34, 0.16),
    C3 = c(0.52, 0.33, 0.15),
    C4 = c(0.48, 0.37, 0.15),
    C5 = c(0.38, 0.45, 0.17),
    C6 = c(0.65, 0.25, 0.10)
  )
  bdnf_by_cl <- list(
    C1 = c(0.45, 0.35, 0.20),
    C2 = c(0.42, 0.38, 0.20),
    C3 = c(0.46, 0.34, 0.20),
    C4 = c(0.40, 0.38, 0.22),
    C5 = c(0.32, 0.38, 0.30),
    C6 = c(0.52, 0.33, 0.15)
  )
  
  COMT_rs4680      <- integer(n)
  OPRM1_rs1799971  <- integer(n)
  BDNF_rs6265      <- integer(n)
  HTR2A_rs6311     <- integer(n)
  
  for (cl in levs) {
    idx <- which(S_true == cl); m <- length(idx)
    if (!m) next
    COMT_rs4680[idx]     <- draw_snp(m, comt_base)
    HTR2A_rs6311[idx]    <- draw_snp(m, htr2a_base)
    OPRM1_rs1799971[idx] <- draw_snp(m, oprm1_by_cl[[cl]])
    BDNF_rs6265[idx]     <- draw_snp(m, bdnf_by_cl[[cl]])
  }
  
  ## Benefit proxy
  pos <- function(z) pmax(z, 0)
  BenefitProxy <-
    0.70 * pos((Age - 40)/20) -
    0.35 * Smoke -
    0.30 * pos((BMI - 27)/8)
  
  ## treatment assignment & observed outcome
  logit2 <- -0.3 + 0.4 * BenefitProxy
  logit3 <- -0.3 + 0.7 * BenefitProxy
  den    <- 1 + exp(logit2) + exp(logit3)
  p1     <- 1 / den
  p2     <- exp(logit2) / den
  p3     <- exp(logit3) / den
  
  A <- vapply(
    seq_len(n),
    function(i) sample(1:3, 1, prob = c(p1[i], p2[i], p3[i])),
    integer(1)
  )
  
  mu_mat <- cbind(mu1, mu2, mu3)
  YAmean <- mu_mat[cbind(seq_len(n), A)]
  Y <- YAmean + rnorm(n, 0, 0.7)
  
  data.frame(
    id  = seq_len(n),
    S_true = S_true,
    A   = A,
    Y   = Y,
    mu1 = mu1,
    mu2 = mu2,
    mu3 = mu3,
    Gender = Gender,
    Age    = Age,
    Smoke  = Smoke,
    BMI    = BMI,
    CPM    = CPM,
    TPT    = TPT,
    COMT_rs4680     = factor(COMT_rs4680,     levels = 1:3),
    OPRM1_rs1799971 = factor(OPRM1_rs1799971, levels = 1:3),
    BDNF_rs6265     = factor(BDNF_rs6265,     levels = 1:3),
    HTR2A_rs6311    = factor(HTR2A_rs6311,    levels = 1:3),
    BenefitProxy    = BenefitProxy
  )
}


## ---------- helper: Euclidean assignment ----------
assign_idx <- function(U, C) {
  # U: n x m, C: K x m
  D <- sapply(1:nrow(C), function(j) {
    rowSums((U - matrix(C[j, ], nrow = nrow(U),
                        ncol = ncol(U), byrow = TRUE))^2)
  })
  max.col(-D)   # argmin distance
}

## ---------- cross-fitted nuisances + EIF blocks ----------
get_eif_blocks <- function(df, Kfold = 2) {
  stopifnot(all(c("Y", "A") %in% names(df)))
  
  trt_levels <- sort(unique(df$A))
  m          <- length(trt_levels)
  if (m != 3L)
    stop("This code expects 3 treatment arms.")
  
  ## covariates = all except these
  drop_vars <- intersect(
    c("Y", "A", "mu1", "mu2", "mu3", "cluster_true", "km_cluster"),
    names(df)
  )
  xvars <- setdiff(names(df), drop_vars)
  
  n     <- nrow(df)
  folds <- sample(rep(1:Kfold, length.out = n))
  
  mu_hat <- matrix(NA_real_, n, m)
  colnames(mu_hat) <- paste0("mu", trt_levels)
  p_hat  <- matrix(NA_real_, n, m)
  colnames(p_hat)  <- paste0("pi", trt_levels)
  
  for (k in 1:Kfold) {
    tr_id <- which(folds != k)
    te_id <- which(folds == k)
    tr    <- df[tr_id, , drop = FALSE]
    te    <- df[te_id, , drop = FALSE]
    Xte   <- te[, xvars, drop = FALSE]
    
    ## ---- μ_a(X) via ranger by arm ----
    for (a in trt_levels) {
      tr_a <- tr[tr$A == a, c(xvars, "Y"), drop = FALSE]
      # if very rare in this fold, fall back to all data in that arm
      if (nrow(tr_a) < 20L)
        tr_a <- df[df$A == a, c(xvars, "Y"), drop = FALSE]
      
      fit_mu <- ranger(
        formula   = as.formula(paste("Y ~", paste(xvars, collapse = "+"))),
        data      = tr_a,
        num.trees = 500,
        min.node.size = 5,
        mtry = max(1L, floor(length(xvars) / 3)),
        respect.unordered.factors = "partition",
        probability = FALSE
      )
      mu_hat[te_id, trt_levels == a] <-
        predict(fit_mu, data = Xte)$predictions
    }
    
    ## ---- π_a(X) via multi-class ranger ----
    tr_cls      <- tr[, c(xvars, "A"), drop = FALSE]
    tr_cls$A    <- factor(tr_cls$A, levels = trt_levels)
    fit_pi <- ranger(
      A ~ .,
      data      = tr_cls,
      num.trees = 500,
      min.node.size = 5,
      mtry = max(1L, floor(length(xvars) / 3)),
      respect.unordered.factors = "partition",
      probability = TRUE
    )
    pred_pi <- predict(fit_pi, data = Xte)$predictions
    pred_pi <- pred_pi[, as.character(trt_levels), drop = FALSE]
    p_hat[te_id, ] <- pmax(pmin(pred_pi, 0.98), 0.02)  # truncate
  }
  
  ## ---------- EIF pieces φ1, φ22 ----------
  A <- df$A
  Y <- df$Y
  
  phi1  <- matrix(NA_real_, n, m)
  phi22 <- matrix(NA_real_, n, m)
  colnames(phi1)  <- paste0("phi1_",  trt_levels)
  colnames(phi22) <- paste0("phi22_", trt_levels)
  
  for (j in seq_along(trt_levels)) {
    a    <- trt_levels[j]
    mu_a <- mu_hat[, j]
    pi_a <- p_hat[, j]
    Ia   <- as.numeric(A == a)
    
    phi1[, j]  <- mu_a + Ia / pi_a * (Y - mu_a)
    phi22[, j] <- mu_a^2 + 2 * mu_a * Ia / pi_a * (Y - mu_a)
  }
  
  list(
    mu_hat = mu_hat,   # n x 3
    phi1   = phi1,     # n x 3
    phi22  = phi22     # n x 3   (not needed for Lloyd updates but kept)
  )
}

## ---------- plug-in clustering (baseline) ----------
plugin_ckmeans <- function(mu_hat, K = 6,
                           nstart = 50, iter.max = 100) {
  km <- kmeans(mu_hat, centers = K, nstart = nstart, iter.max = iter.max)
  list(
    centers = km$centers,
    cluster = km$cluster
  )
}

## ---------- EIF-based semiparametric clustering ----------
eif_ckmeans <- function(mu_hat, phi1, K = 6,
                        nstart = 1, maxit = 50, tol = 1e-6) {
  ## init centers: start from plug-in k-means on μ̂
  km  <- kmeans(mu_hat, centers = K, nstart = max(10, nstart), iter.max = 50)
  C   <- km$centers
  it  <- 0L
  
  repeat {
    it  <- it + 1L
    idx <- assign_idx(mu_hat, C)     # Voronoi regions in μ̂-space
    
    Cnew <- C
    for (j in 1:K) {
      Ij <- which(idx == j)
      if (length(Ij) == 0L) {
        ## re-seed empty cluster from a random φ1-row
        Cnew[j, ] <- phi1[sample.int(nrow(phi1), 1L), ]
      } else {
        ## EIF centroid = average φ1 over that region
        Cnew[j, ] <- colMeans(phi1[Ij, , drop = FALSE])
      }
    }
    
    if (max(abs(Cnew - C)) < tol || it >= maxit) {
      C <- Cnew
      break
    }
    C <- Cnew
  }
  
  ## final labels still defined via proximity in μ̂
  cl <- assign_idx(mu_hat, C)
  list(
    centers = C,
    cluster = cl,
    it      = it
  )
}

## ============================================================
##  Case-study emulation on the simulated dataset
## ============================================================

##--- 0) generate data ---
df <- simulate_propel(n = 650, seed = 2025)

##--- 1) estimate nuisances and EIF blocks ---
blocks <- get_eif_blocks(df, Kfold = 2)   # returns mu_hat (n x 3), phi1, phi22

## for convenience, attach μ̂ columns to df
df$mu1_hat <- blocks$mu_hat[, 1]
df$mu2_hat <- blocks$mu_hat[, 2]
df$mu3_hat <- blocks$mu_hat[, 3]

##--- 2) plug-in clustering (for comparison) ---
fit_plug <- plugin_ckmeans(blocks$mu_hat, K = 6)
df$cluster_plug <- factor(paste0("C", fit_plug$cluster),
                          levels = paste0("C", 1:6))

##--- 3) EIF-based clustering ---
fit_eif <- eif_ckmeans(blocks$mu_hat, blocks$phi1, K = 6)
df$cluster_eif <- factor(paste0("C", fit_eif$cluster),
                         levels = paste0("C", 1:6))

## ============================================================
## 3D scatter of μ̂ with plug-in clusters
## ============================================================

# palette shared across plots
cl_levs <- paste0("C", 1:6)
pal     <- brewer.pal(length(cl_levs), "Set2")
col_map <- setNames(pal, cl_levs)

plot3d_muhat <- function(cluster_var, title = "Plug-in causal k-means") {
  cl <- df[[cluster_var]]
  stopifnot(all(levels(cl) == cl_levs))
  
  p <- plot_ly(type = "scatter3d", mode = "markers")
  
  for (lab in cl_levs) {
    idx <- which(cl == lab)
    p <- add_trace(
      p,
      x = df$mu1_hat[idx],
      y = df$mu2_hat[idx],
      z = df$mu3_hat[idx],
      type = "scatter3d",
      mode = "markers",
      marker = list(size = 4, opacity = 0.9, color = col_map[[lab]]),
      name   = lab,
      showlegend = TRUE
    )
  }
  
  layout(
    p,
    scene = list(
      xaxis = list(title = "μ̂1"),
      yaxis = list(title = "μ̂2"),
      zaxis = list(title = "μ̂3"),
      aspectmode = "data"
    ),
    legend = list(
      title = list(text = "Clusters"),
      font  = list(size = 14),
      itemsizing = "constant"
    ),
    title = list(text = title)
  )
}

## ============================================================
## 3D scatter plots 
## (Note that the cluster labels are arbitrary)
## ============================================================

p3d_plug <- plot3d_muhat("cluster_plug",
                         title = "Plug-in k-means on μ̂")
p3d_plug


p3d_eif <- plot3d_muhat("cluster_eif",
                        title = "EIF-based causal k-means on μ̂")
p3d_eif


## ============================================================
##    CATE density plots
## ============================================================
tau21_hat <- df$mu2_hat - df$mu1_hat
tau31_hat <- df$mu3_hat - df$mu1_hat

make_cate_density <- function(cluster, method_label) {
  dat <- data.frame(
    cluster = cluster,
    tau21   = tau21_hat,
    tau31   = tau31_hat
  )
  
  dat_long <- dat |>
    mutate(cluster = factor(cluster)) |>
    pivot_longer(
      cols      = c("tau21", "tau31"),
      names_to  = "contrast",
      values_to = "tau"
    )
  
  dat_long$contrast <- factor(
    dat_long$contrast,
    levels = c("tau21", "tau31"),
    labels = c("tau[21](X)==mu[2]-mu[1]",
               "tau[31](X)==mu[3]-mu[1]")
  )
  
  pal <- brewer.pal(max(3, nlevels(dat_long$cluster)), "Set2")
  
  ggplot(dat_long, aes(x = tau, color = cluster, fill = cluster)) +
    geom_density(alpha = 0.30, adjust = 1.10, linewidth = 0.9) +
    facet_wrap(~ contrast, ncol = 1, scales = "free", labeller = label_parsed) +
    scale_color_manual(values = pal, name = "Clusters") +
    scale_fill_manual(values = pal, name = "Clusters") +
    labs(
      x = "CATE (based on μ̂)",
      y = "Density",
      title = paste("Estimated CATE densities (", method_label, ")", sep = "")
    ) +
    theme_bw(13) +
    theme(
      legend.text       = element_text(size = 11),
      legend.title      = element_text(size = 11),
      legend.key.width  = unit(18, "pt"),
      legend.key.height = unit(12, "pt"),
      strip.text        = element_text(size = 14, face = "bold")
    ) +
    guides(
      color = guide_legend(override.aes = list(linewidth = 1.3)),
      fill  = guide_legend(override.aes = list(alpha = 0.5))
    )
}

g_cate_plug <- make_cate_density(df$cluster_plug, "plug-in")
g_cate_eif  <- make_cate_density(df$cluster_eif,  "EIF-based")

print(g_cate_plug)
print(g_cate_eif)

## ============================================================
## Cluster-level covariate heatmaps (standardized means)
## ============================================================
covars <- c(
  "Gender", "Age", "Smoke", "BMI", "CPM", "TPT",
  "COMT_rs4680", "OPRM1_rs1799971", "BDNF_rs6265", "HTR2A_rs6311"
)

make_heatmap <- function(df, cluster_var, method_label) {
  d2 <- df
  
  # convert factors to numeric codes; keep binaries as numeric
  fac_vars <- intersect(c("COMT_rs4680", "OPRM1_rs1799971",
                          "BDNF_rs6265", "HTR2A_rs6311"),
                        names(d2))
  d2[fac_vars] <- lapply(d2[fac_vars], function(z) as.numeric(z))
  
  # matrix of covariates
  X <- d2[, covars]
  Xs <- scale(X)                        # z-score over all units
  colnames(Xs) <- covars
  
  d_long <- as.data.frame(Xs) |>
    mutate(cluster = d2[[cluster_var]]) |>
    group_by(cluster) |>
    summarise(across(all_of(covars), mean), .groups = "drop") |>
    pivot_longer(
      cols      = all_of(covars),
      names_to  = "covariate",
      values_to = "std_mean"
    )
  
  ggplot(d_long, aes(x = covariate, y = cluster, fill = std_mean)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(
      name = "Std. mean",
      low = "#4575B4", mid = "white", high = "#D73027",
      midpoint = 0
    ) +
    labs(
      x = "Covariate",
      y = "Cluster",
      title = paste("Cluster profiles (z-scored means,", method_label, ")")
    ) +
    theme_bw(12) +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 1),
      panel.grid   = element_blank()
    )
}

g_heat_plug <- make_heatmap(df, "cluster_plug", "plug-in")
g_heat_eif  <- make_heatmap(df, "cluster_eif",  "EIF-based")

print(g_heat_plug)
print(g_heat_eif)

