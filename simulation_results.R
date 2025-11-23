## ======================================================================
## Causal k-means (k = 6) — Sharper EIF gains via misspecified μ-models
## and correctly specified π-model + strong margin + low noise
## ======================================================================

## -------- Packages --------
need <- c("ggplot2","clue","patchwork")
for (p in need) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({
  library(ggplot2)
  library(clue)   # Hungarian assignment
  library(patchwork)
})


## -------- math constant & function --------
PI <- base::pi
expit <- function(x) 1/(1+exp(-x))

## -------- Utilities --------
assign_idx <- function(U, C){
  D <- sapply(1:nrow(C), function(j){
    R <- sweep(U, 2, C[j,], "-"); rowSums(R*R)
  })
  max.col(-D)
}

align_C <- function(Chat, Cstar){
  k <- nrow(Cstar)
  cost <- outer(1:k, 1:k, Vectorize(function(i,j) sum((Chat[i,]-Cstar[j,])^2)))
  p <- clue::solve_LSAP(cost)
  Chat[match(1:k, as.vector(p)), , drop = FALSE]
}

risk_true <- function(C, mu_true){
  idx <- assign_idx(mu_true, C)
  Pi  <- C[idx,,drop=FALSE]
  mean(rowSums((mu_true - Pi)^2))
}

## -------- k = 6 true centers (well-separated hexagon) --------
gen_hex_centers <- function(side = 6, center = c(0, 0)) {
  r <- side  # for a regular hexagon, circumradius = side length
  phi0 <- runif(1, 0, 2 * PI)  # random global rotation
  k <- 0:5
  x <- center[1] + r * cos(phi0 + 2 * PI * k / 6)
  y <- center[2] + r * sin(phi0 + 2 * PI * k / 6)
  cbind(x, y)
}

Cstar <- gen_hex_centers(side = 6, center = c(0, 0))
# Cstar <- rbind(
#   c(-6,  0),
#   c(-4,  6),
#   c( 4,  6),
#   c( 6,  0),
#   c( 3, -6),
#   c(-3, -6)
# )
rownames(Cstar) <- paste0("c", 1:6)
k_true <- nrow(Cstar)


## -------- DGP: six wedges + tiny bounded jitter (strong margin) --------
gen_data <- function(n, d=6, jitter=0.004, sigma=0.15){
  X <- matrix(runif(n*d, -1, 1), n, d)
  colnames(X) <- paste0("X.", 1:d)
  
  theta <- atan2(X[,2], X[,1])
  brks  <- seq(-PI, PI, length.out = 7)
  S <- as.integer(cut(theta, breaks = brks, include.lowest = TRUE, labels = FALSE))
  
  j0 <- jitter * (sin(PI*X[,3]) + 0.5*cos(PI*X[,4]))/1.5
  j1 <- jitter * (cos(PI*X[,5]) + 0.5*sin(PI*X[,6]))/1.5
  
  mu0 <- Cstar[S,1] + j0
  mu1 <- Cstar[S,2] + j1
  mu  <- cbind(mu0, mu1)
  
  ## Correct propensity (used by DR)
  linp <- -0.2 + 0.6*X[,1] - 0.25*X[,2] + 0.2*X[,3]
  p1   <- pmin(pmax(expit(linp), 0.05), 0.95)
  A    <- rbinom(n, 1, p1)
  
  Y <- ifelse(A==1, mu1, mu0) + rnorm(n, 0, sigma)
  
  data.frame(X, S=S, A=A, Y=Y, mu0=mu0, mu1=mu1, p1=p1)
}

## -------- Cross-fitted nuisances & EIF pieces --------------------------
## Mis-specified outcome GLMs; correctly specified π-GLM.
phi_blocks_cf <- function(df, K=5){
  stopifnot(K >= 2)
  n <- nrow(df)
  xcols <- grep("^X\\.", names(df), value = TRUE)
  folds <- sample(rep(1:K, length.out = n))
  
  muhat <- matrix(NA_real_, n, 2)
  p1hat <- rep(NA_real_, n)
  
  for (k in 1:K){
    tr <- df[folds!=k,]; te <- df[folds==k,]
    Xte <- te[, xcols, drop = FALSE]
    
    ## Intentionally underfit μ-models: linear, only X1+X2
    f_lin <- as.formula("Y ~ X.1 + X.2")
    g0 <- tryCatch(glm(f_lin, data = subset(tr, A==0), family = gaussian()),
                   error = function(e) NULL)
    g1 <- tryCatch(glm(f_lin, data = subset(tr, A==1), family = gaussian()),
                   error = function(e) NULL)
    
    muhat[folds==k,1] <- if (!is.null(g0)) predict(g0, newdata = Xte, type="response") else mean(tr$Y[tr$A==0])
    muhat[folds==k,2] <- if (!is.null(g1)) predict(g1, newdata = Xte, type="response") else mean(tr$Y[tr$A==1])
    
    ## Correct π(X): logistic with X1+X2+X3
    gpi <- glm(A ~ X.1 + X.2 + X.3, data = tr, family = binomial())
    p1hat[folds==k] <- pmin(pmax(predict(gpi, newdata = Xte, type="response"), 0.02), 0.98)
  }
  p0hat <- 1 - p1hat
  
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

## -------- EIF objective + centroid update (Lloyd on φ1) ----------------
Rhat <- function(C, mu_hat, phi1, phi22){
  idx <- assign_idx(mu_hat, C)
  Pi  <- C[idx,,drop=FALSE]
  mean(rowSums(phi22 - 2*phi1*Pi + Pi*Pi))
}

gd_step <- function(C, mu_hat, phi1){
  idx <- assign_idx(mu_hat, C)
  k <- nrow(C)
  Cn <- C
  for (j in 1:k){
    Ij <- which(idx==j)
    Cn[j,] <- if (length(Ij)==0) phi1[sample.int(nrow(phi1),1),] else colMeans(phi1[Ij,,drop=FALSE])
  }
  Cn
}

eif_optimize <- function(mu_hat, phi1, phi22, k=6, maxit=250, tol=1e-7, nstart=20){
  MU <- mu_hat
  if (nrow(unique(MU)) < k) {
    MU <- MU + matrix(rnorm(length(MU), sd = 1e-8), nrow = nrow(MU), ncol = ncol(MU))
  }
  
  starts <- vector("list", nstart)
  starts[[1]] <- kmeans(MU, centers = k, nstart = 30, iter.max = 50)$centers
  for (s in 2:nstart) starts[[s]] <- phi1[sample.int(nrow(phi1), k), , drop=FALSE]
  
  best <- list(value = Inf)
  for (s in 1:nstart){
    C <- starts[[s]]
    it <- 0L
    repeat{
      it <- it + 1L
      Cn <- gd_step(C, mu_hat, phi1)
      if (max(abs(Cn - C)) < tol || it >= maxit){ C <- Cn; break }
      C <- Cn
    }
    val <- Rhat(C, mu_hat, phi1, phi22)
    if (val < best$value) best <- list(C=C, value=val, it=it, start=s)
  }
  best
}

plugin_fit <- function(mu_hat, k=6){
  MU <- mu_hat
  if (nrow(unique(MU)) < k) {
    MU <- MU + matrix(rnorm(length(MU), sd = 1e-8), nrow = nrow(MU), ncol = ncol(MU))
  }
  kmeans(MU, centers = k, nstart = 60, iter.max = 100)$centers
}

## -------- One replicate: train -> independent test ---------------------
one_run <- function(n, n_test=20000L){
  df  <- gen_data(n)
  blk <- phi_blocks_cf(df, K = 5)
  
  muT_tr <- cbind(df$mu0, df$mu1)
  flip_rate <- mean(assign_idx(blk$mu_hat, Cstar) != assign_idx(muT_tr, Cstar))
  
  opt   <- eif_optimize(blk$mu_hat, blk$phi1, blk$phi22, k = k_true, nstart = 20)
  C_eif <- align_C(opt$C, Cstar)
  C_pl  <- align_C(plugin_fit(blk$mu_hat, k = k_true), Cstar)
  
  dft  <- gen_data(n_test)
  muTe <- cbind(dft$mu0, dft$mu1)
  R_star <- risk_true(Cstar, muTe)
  R_eif  <- risk_true(C_eif,  muTe)
  R_pl   <- risk_true(C_pl,   muTe)
  
  data.frame(
    errL1_eif = mean(rowSums(abs(C_eif - Cstar))),
    errL1_pl  = mean(rowSums(abs(C_pl  - Cstar))),
    errL2_eif = mean(sqrt(rowSums((C_eif - Cstar)^2))),
    errL2_pl  = mean(sqrt(rowSums((C_pl  - Cstar)^2))),
    exrisk_eif = R_eif - R_star,
    exrisk_pl  = R_pl  - R_star,
    flips = flip_rate,
    it = opt$it
  )
}

## -------- Monte Carlo across n -----------------------------------------
nvec <- c(500, 1000, 2500, 5000)
B    <- 200

RES <- do.call(rbind, lapply(nvec, function(n){
  cat(sprintf("\n[MC] n = %d, reps = %d\n", n, B))
  M <- do.call(rbind, replicate(B, one_run(n), simplify = FALSE))
  out <- as.data.frame(as.list(colMeans(M)))
  out$n <- n
  out[, c("n","errL1_eif","errL1_pl","errL2_eif","errL2_pl","exrisk_eif","exrisk_pl","flips")]
}))
print(RES, digits = 4, row.names = FALSE)

## -------- Plots (interactive, no saving) --------
stopifnot(exists("RES"), is.data.frame(RES))
suppressPackageStartupMessages(library(ggplot2))

## helper
all_pos <- function(x) all(is.finite(x) & x > 0)
n_breaks <- sort(unique(RES$n))
k_per_center <- if (exists("k_true")) as.integer(get("k_true")) else 1L
if (!is.finite(k_per_center) || k_per_center <= 0) k_per_center <- 1L

## ================= Excess risk =================
ERm <- data.frame(
  n = rep(RES$n, 2),
  method = rep(c("Semi/EIF","Plug-in"), each = nrow(RES)),
  excess_risk = c(RES$exrisk_eif, RES$exrisk_pl)
)

p_ex_lin <- ggplot(ERm, aes(x = n, y = excess_risk, color = method)) +
  geom_line(linewidth = 1.1) + geom_point(size = 2) +
  scale_x_continuous(breaks = n_breaks) +
  labs(title = "Excess risk  R(Ĉ) − R(C*)  vs  n",
       x = "n", y = "mean excess risk", color = "method") +
  theme_bw(12)
print(p_ex_lin)

if (all_pos(ERm$n) && all_pos(ERm$excess_risk)) {
  p_ex_ll <- p_ex_lin +
    scale_x_log10(breaks = n_breaks) + scale_y_log10() +
    labs(title = "Excess risk  (log–log)")
  print(p_ex_ll)
} else {
  message("Skipped log–log excess-risk plot (nonpositive values present).")
}

## ================= Codebook error =================
CE <- data.frame(
  n      = rep(RES$n, 2),
  err    = c(RES$errL1_eif, RES$errL1_pl) / k_per_center,
  method = rep(c("Semi/EIF","Plug-in"), each = nrow(RES))
)

title_cb_lin <- bquote("Codebook error  (1/" * .(k_per_center) * ")·"
                       * "\u2016" * (hat(C) - C^"*") * "\u2016"[1] * "  vs  n")
p_cb_lin <- ggplot(CE, aes(x = n, y = err, color = method)) +
  geom_line(linewidth = 1.1) + geom_point(size = 2) +
  scale_x_continuous(breaks = n_breaks) +
  labs(title = title_cb_lin, x = "n", y = "mean per-center L1 error",
       color = "method") +
  theme_bw(12)
print(p_cb_lin)

if (all_pos(CE$n) && all_pos(CE$err)) {
  title_cb_ll <- bquote("Codebook error  (log–log)  (1/" * .(k_per_center) * ")·"
                        * "\u2016" * (hat(C) - C^"*") * "\u2016"[1])
  p_cb_ll <- p_cb_lin +
    scale_x_log10(breaks = n_breaks) + scale_y_log10() +
    labs(title = title_cb_ll)
  print(p_cb_ll)
} else {
  message("Skipped log–log codebook plot (nonpositive values present).")
}

## Optional summaries
cat("\nExcess risk means by n:\n")
print(aggregate(cbind(exrisk_eif, exrisk_pl) ~ n, RES, mean), row.names = FALSE)

cat("\nCodebook L1 error (per-center) means by n:\n")
tmp <- data.frame(n = RES$n,
                  errL1_eif = RES$errL1_eif / k_per_center,
                  errL1_pl  = RES$errL1_pl  / k_per_center)
print(aggregate(. ~ n, tmp, mean), row.names = FALSE)

## Per-center plot using k_true
CE2 <- data.frame(
  n      = rep(RES$n, 2),
  err    = c(RES$errL1_eif, RES$errL1_pl) / k_true,
  method = rep(c("Semi/EIF","Plug-in"), each = nrow(RES))
)

title_cb2 <- bquote("Codebook error  (1/" * .(k_true) * ")·"
                    * "\u2016" * (hat(C) - C^"*") * "\u2016"[1] * "  vs  n")
p2 <- ggplot(CE2, aes(x = n, y = err, color = method)) +
  geom_line(linewidth = 1.1) + geom_point(size = 2) +
  scale_x_continuous(breaks = n_breaks) +
  labs(title = title_cb2, x = "n", y = "mean per-center L1 error",
       color = "method") +
  theme_bw(12)
print(p2)



## ===================== Vertical panels w/ legend at the BOTTOM =====================
stopifnot(exists("RES"), is.data.frame(RES))
if (!exists("n_breaks")) n_breaks <- sort(unique(RES$n))

# per-center normalizer
k_per_center <- if (exists("k_per_center") && is.finite(k_per_center) && k_per_center > 0) {
  as.integer(k_per_center)
} else if (exists("k_true") && is.finite(k_true) && k_true > 0) {
  as.integer(k_true)
} else 1L

all_pos <- function(x) all(is.finite(x) & x > 0)

## ---------- Excess risk (original colors; stacked vertically) ----------

method_levels <- c("Semi/EIF","Plug-in")  # lock legend order

ERm <- data.frame(
  n      = rep(RES$n, 2),
  method = rep(method_levels, each = nrow(RES)),
  excess_risk = c(RES$exrisk_eif, RES$exrisk_pl)
)
ERm$method <- factor(ERm$method, levels = method_levels)

title_ex_lin <- bquote("Excess risk  " * R(hat(C)) - R(C^"*") * "  vs  n")

p_ex_lin <- ggplot(ERm, aes(x = n, y = excess_risk, color = method)) +
  geom_line(linewidth = 1.1) + geom_point(size = 2) +
  scale_x_continuous(breaks = n_breaks) +
  scale_color_discrete(breaks = method_levels, name = "method") +
  labs(title = title_ex_lin, x = "n", y = "mean excess risk") +
  theme_bw(12)

title_ex_ll <- bquote("Excess risk  (log–log)  " * R(hat(C)) - R(C^"*"))

p_ex_ll <- if (all_pos(ERm$n) && all_pos(ERm$excess_risk)) {
  p_ex_lin +
    scale_x_log10(breaks = n_breaks) + scale_y_log10() +
    labs(title = title_ex_ll)
} else {
  ggplot() +
    annotate("text", x = 0, y = 0,
             label = "log–log omitted:\nnonpositive values present",
             size = 5) +
    theme_void()
}

# Stack vertically; single compact legend at the bottom
p_ex_vert <- (p_ex_lin / p_ex_ll) +
  patchwork::plot_layout(guides = "collect", heights = c(1, 1)) &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(6, 0, 0, 0),
    legend.key.height = unit(8, "pt"),
    legend.key.width  = unit(18, "pt")
  )
print(p_ex_vert)

## ---------- Codebook error (original stacked over log–log) ----------
# Colorblind-friendly Okabe–Ito palette
cb_okabe_ito <- c("Semi/EIF" = "#0072B2",  # blue
                  "Plug-in"  = "#D55E00")  # vermillion
method_levels <- c("Semi/EIF","Plug-in")

CE <- data.frame(
  n      = rep(RES$n, 2),
  err    = c(RES$errL1_eif, RES$errL1_pl) / k_per_center,
  method = rep(method_levels, each = nrow(RES))
)
CE$method <- factor(CE$method, levels = method_levels)

title_cb_lin <- bquote("Codebook error  (1/" * .(k_per_center) * ")·"
                       * "\u2016" * (hat(C) - C^"*") * "\u2016"[1] * "  vs  n")

p_cb_lin <- ggplot(CE, aes(x = n, y = err, color = method)) +
  geom_line(linewidth = 1.1) + geom_point(size = 2) +
  scale_x_continuous(breaks = n_breaks) +
  scale_color_manual(values = cb_okabe_ito, breaks = method_levels, name = "method") +
  labs(title = title_cb_lin, x = "n", y = "mean per-center L1 error") +
  theme_bw(12)

title_cb_ll <- bquote("Codebook error  (log–log)  (1/" * .(k_per_center) * ")·"
                      * "\u2016" * (hat(C) - C^"*") * "\u2016"[1])

p_cb_ll <- if (all_pos(CE$n) && all_pos(CE$err)) {
  p_cb_lin +
    scale_x_log10(breaks = n_breaks) + scale_y_log10() +
    labs(title = title_cb_ll)
} else {
  ggplot() +
    annotate("text", x = 0, y = 0,
             label = "log–log omitted:\nnonpositive values present",
             size = 5) +
    theme_void()
}

p_cb_vert <- (p_cb_lin / p_cb_ll) +
  patchwork::plot_layout(guides = "collect", heights = c(1, 1)) &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(6, 0, 0, 0),
    legend.key.height = unit(8, "pt"),
    legend.key.width  = unit(18, "pt")
  )
print(p_cb_vert)
