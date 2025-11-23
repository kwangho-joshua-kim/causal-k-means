## ================================================================
## Causal k-means via cross-fitted EIF risk + gradient-descent centers
## Empirical check of Lemma 4.2 on simple strong-margin k-center DGP
## ================================================================

set.seed(20251106)

## -------- Packages --------
need <- c("ranger","ggplot2","clue")
for (p in need) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({
  library(ranger)
  library(ggplot2)
  library(clue)   # Hungarian assignment
})

expit <- function(x) 1/(1+exp(-x))
PI    <- base::pi  # avoid any masking of pi

## ================================================================
## Choose number of centers here: 3 or 6
## ================================================================
k_centers <- 6  ## <- change to 6 for the 6-center case

## -------- True centers C* (2-dim codebook) --------
get_Cstar <- function(k){
  if (k == 3){
    C <- rbind(
      c(-4,  1),
      c( 4,  9),
      c( 9, -2)
    )
  } else if (k == 6){
    C <- rbind(
      c(-5,  1),
      c(-1,  5),
      c( 3,  9),
      c( 7,  5),
      c(11,  1),
      c( 3, -3)
    )
  } else {
    stop("get_Cstar only implemented for k = 3 or 6")
  }
  rownames(C) <- paste0("c", 1:nrow(C))
  C
}

Cstar <- get_Cstar(k_centers)

## -------- Utilities --------
assign_idx <- function(U, C){
  # U: n x p matrix; C: k x p
  D <- sapply(1:nrow(C), function(j){
    R <- sweep(U, 2, C[j,], "-"); rowSums(R*R)
  })
  max.col(-D) # argmin
}

project_rows <- function(U, C, idx = NULL){
  if (is.null(idx)) idx <- assign_idx(U,C)
  C[idx,,drop=FALSE]
}

align_C <- function(Chat, Cstar){
  # permute rows of Chat to best match Cstar (min total L2)
  D <- as.matrix(
    dist(rbind(Chat, Cstar))
  )[1:nrow(Chat), (nrow(Chat)+1):(nrow(Chat)+nrow(Cstar))]
  perm <- clue::solve_LSAP(D)
  Chat[as.vector(perm), , drop = FALSE]
}

## -------- DGP: general k-center (k = 3 or 6), p = 2 potential means --------
gen_data <- function(n, d = 6, jitter = 0.01, sigma = 0.3, Cstar){
  k <- nrow(Cstar)
  if (!k %in% c(3,6)) stop("gen_data only implemented for k = 3 or 6 centers.")
  
  X <- matrix(runif(n*d, -1, 1), n, d)
  colnames(X) <- paste0("X.", 1:d)
  
  ## latent groups S with thick margins in X1-X2 plane
  if (k == 3){
    # 3 regions (similar to original code)
    S <- 1L + (X[,1] > 0) + (X[,2] > 0)  # {1,2,3}
    S[S == 3 & X[,1] <= 0] <- 2L
  } else { # k == 6
    # 6 regions: 3 vertical × 2 horizontal bands
    S <- 1L +
      (X[,1] > -1/3) +          # second column if X1 > -1/3
      (X[,1] >  1/3) +          # third column if X1 > 1/3
      3L*(X[,2] > 0)            # add 3 if in upper half
    # S ∈ {1,2,3,4,5,6}
  }
  
  ## small bounded jitters -> strong margin (centers well separated)
  j0 <- jitter * (sin(PI*X[,3]) + 0.5*cos(PI*X[,4]))/1.5
  j1 <- jitter * (cos(PI*X[,5]) + 0.5*sin(PI*X[,6]))/1.5
  
  mu0 <- Cstar[S,1] + j0
  mu1 <- Cstar[S,2] + j1
  mu  <- cbind(mu0, mu1)
  
  ## treatment mechanism (positivity enforced)
  p1 <- pmin(pmax(expit(-0.3 + 0.6*X[,1] - 0.2*X[,2] + 0.2*X[,3]), 0.05), 0.95)
  A  <- rbinom(n, 1, p1)
  Y  <- ifelse(A==1, mu1, mu0) + rnorm(n, 0, sigma)
  
  df <- data.frame(X, S=S, A=A, Y=Y, mu0=mu0, mu1=mu1, p1=p1)
  df
}

## -------- Cross-fitted nuisances and EIF blocks --------
phi_blocks_cf <- function(df, K = 2){
  stopifnot(K >= 2)
  n <- nrow(df)
  xcols <- grep("^X\\.", names(df), value = TRUE)
  d <- length(xcols)
  folds <- sample(rep(1:K, length.out = n))
  
  muhat <- matrix(NA_real_, n, 2)
  p1hat <- rep(NA_real_, n)
  
  for (k in 1:K){
    tr <- df[folds!=k,]
    te <- df[folds==k,]
    
    # μ_a(X): RF by arm a
    fit0 <- ranger::ranger(
      as.formula(paste("Y ~", paste(xcols, collapse = "+"))),
      data = subset(tr, A==0), num.trees = 500, min.node.size = 5,
      mtry = min(3, d), respect.unordered.factors = "ignore"
    )
    fit1 <- ranger::ranger(
      as.formula(paste("Y ~", paste(xcols, collapse = "+"))),
      data = subset(tr, A==1), num.trees = 500, min.node.size = 5,
      mtry = min(3, d), respect.unordered.factors = "ignore"
    )
    
    # π1(X): GLM
    glm1 <- glm(as.formula(paste("A ~", paste(xcols, collapse = "+"))),
                data = tr, family = binomial())
    
    idx <- which(folds==k)
    Xte <- te[, xcols, drop = FALSE]
    muhat[idx,1] <- predict(fit0, data = Xte)$predictions
    muhat[idx,2] <- predict(fit1, data = Xte)$predictions
    p1hat[idx]   <- pmin(pmax(predict(glm1, newdata = Xte, type="response"), 0.02), 0.98)
  }
  p0hat <- 1 - p1hat
  
  # EIF φ1, φ22 (ℓ=2)
  A <- df$A; Y <- df$Y
  mu0h <- muhat[,1]; mu1h <- muhat[,2]
  
  phi1_0 <- mu0h + (A==0)/p0hat * (Y - mu0h)
  phi1_1 <- mu1h + (A==1)/p1hat * (Y - mu1h)
  phi1 <- cbind(phi1_0, phi1_1)
  
  phi22_0 <- mu0h^2 + 2*mu0h * (A==0)/p0hat * (Y - mu0h)
  phi22_1 <- mu1h^2 + 2*mu1h * (A==1)/p1hat * (Y - mu1h)
  phi22 <- cbind(phi22_0, phi22_1)
  
  list(mu_hat = muhat, phi1 = phi1, phi22 = phi22)
}

## -------- Objective and “centroid” GD step --------
Rhat <- function(C, mu_hat, phi1, phi22){
  idx <- assign_idx(mu_hat, C)
  Pi  <- C[idx,,drop=FALSE]
  mean(rowSums(phi22 - 2*phi1*Pi + Pi*Pi))
}

gd_step <- function(C, mu_hat, phi1){
  idx <- assign_idx(mu_hat, C)
  k <- nrow(C)
  Cnew <- C
  for (j in 1:k){
    Ij <- which(idx==j)
    if (length(Ij)==0){
      # re-seed empty center at random EIF mean
      Cnew[j,] <- phi1[sample.int(nrow(phi1),1),]
    } else {
      Cnew[j,] <- colMeans(phi1[Ij,,drop=FALSE])
    }
  }
  Cnew
}

eif_optimize <- function(mu_hat, phi1, phi22, k, maxit = 200, tol = 1e-6){
  km <- kmeans(mu_hat, centers = k, nstart = 10, iter.max = 50)
  C  <- km$centers
  val <- Rhat(C, mu_hat, phi1, phi22)
  for (it in 1:maxit){
    Cnew <- gd_step(C, mu_hat, phi1)
    valn <- Rhat(Cnew, mu_hat, phi1, phi22)
    if (max(abs(Cnew - C)) < tol) {
      C <- Cnew; val <- valn
      break
    }
    C <- Cnew; val <- valn
  }
  list(C=C, value=val, it=it)
}

## -------- Plug-in baseline (k-means on μ-hat) --------
plugin_fit <- function(mu_hat, k){
  kmeans(mu_hat, centers = k, nstart = 50, iter.max = 100)$centers
}

## -------- Risk and error --------
risk_true <- function(C, mu_true){
  idx <- assign_idx(mu_true, C)
  Pi  <- C[idx,,drop=FALSE]
  mean(rowSums((mu_true - Pi)^2))
}

## -------- One Monte Carlo run for given n and k_centers --------
one_run <- function(n, Cstar, k_centers){
  df   <- gen_data(n, Cstar = Cstar)
  blk  <- phi_blocks_cf(df)
  opt  <- eif_optimize(blk$mu_hat, blk$phi1, blk$phi22, k = k_centers)
  C_eif <- align_C(opt$C, Cstar)
  C_pl  <- align_C(plugin_fit(blk$mu_hat, k_centers), Cstar)
  
  mu_true <- cbind(df$mu0, df$mu1)
  
  errL1_eif <- mean(rowSums(abs(C_eif - Cstar)))
  errL1_pl  <- mean(rowSums(abs(C_pl  - Cstar)))
  
  exrisk_eif <- risk_true(C_eif, mu_true) - risk_true(Cstar, mu_true)
  exrisk_pl  <- risk_true(C_pl,  mu_true) - risk_true(Cstar, mu_true)
  
  data.frame(errL1_eif = errL1_eif,
             errL1_pl  = errL1_pl,
             exrisk_eif = exrisk_eif,
             exrisk_pl  = exrisk_pl)
}

## -------- Preflight (quick sanity) --------
cat("\n[Preflight] small run ...\n")
df0   <- gen_data(400, Cstar = Cstar)
blk0  <- phi_blocks_cf(df0)
opt0  <- eif_optimize(blk0$mu_hat, blk0$phi1, blk0$phi22, k = k_centers)
C0    <- align_C(opt0$C, Cstar)
Cpl0  <- align_C(plugin_fit(blk0$mu_hat, k_centers), Cstar)
muT0  <- cbind(df0$mu0, df0$mu1)
cat(sprintf("  EIF  risk: %.4f\n", risk_true(C0,   muT0)))
cat(sprintf("  Plug risk: %.4f\n", risk_true(Cpl0, muT0)))
cat(sprintf("  Iters used: %d\n", opt0$it))

## -------- Monte Carlo over n (fixed k_centers) --------
nvec <- c(500, 1000, 2500, 5000)
B    <- 200   # reps per n; reduce if too slow

RES <- do.call(rbind, lapply(nvec, function(n){
  cat(sprintf("\n[MC] k = %d, n = %d, reps = %d\n", k_centers, n, B))
  lst <- replicate(B, one_run(n, Cstar = Cstar, k_centers = k_centers),
                   simplify = FALSE)
  M <- do.call(rbind, lst)
  M[] <- lapply(M, as.numeric)
  out <- as.data.frame(as.list(colMeans(M)))
  out$n <- n
  out$k_centers <- k_centers
  out[, c("k_centers","n","errL1_eif","errL1_pl","exrisk_eif","exrisk_pl")]
}))

print(RES, digits = 4, row.names = FALSE)

## -------- Slopes (log-log) for Theorem 4.4 metrics --------
df_err_eif <- aggregate(errL1_eif ~ n, RES, mean)
df_err_pl  <- aggregate(errL1_pl  ~ n, RES, mean)

s_eif <- coef(lm(log(errL1_eif) ~ log(n), data=df_err_eif))[2]
s_pl  <- coef(lm(log(errL1_pl)  ~ log(n), data=df_err_pl))[2]

cat("\nEmpirical slopes for codebook L1 error (log mean ~ α log n):\n")
cat(sprintf("  EIF/Semi   α ≈ %.3f\n", s_eif))
cat(sprintf("  Plug-in  α ≈ %.3f\n", s_pl))

## -------- Plot: excess risk (log–log and original) --------
ER <- aggregate(cbind(exrisk_eif, exrisk_pl) ~ n, RES, mean)
ERm <- data.frame(
  n = rep(ER$n, 2),
  method = rep(c("EIF/Semi","Plug-in"), each = nrow(ER)),
  excess_risk = c(ER$exrisk_eif, ER$exrisk_pl)
)

p1 <- ggplot(ERm, aes(x=n, y=excess_risk, color=method)) +
  geom_line() + geom_point() +
  scale_x_log10() + scale_y_log10() +
  labs(title=sprintf("Excess risk vs n (log–log), k = %d", k_centers),
       x="n", y="mean excess risk") +
  theme_bw(12)
print(p1)

p2 <- ggplot(ERm, aes(x=n, y=excess_risk, color=method)) +
  geom_line(linewidth=1.1) + geom_point(size=2) +
  scale_x_continuous(breaks = nvec) +
  labs(title=sprintf("Excess risk vs n (original scale), k = %d", k_centers),
       x="n", y="mean excess risk") +
  theme_bw(12)
print(p2)