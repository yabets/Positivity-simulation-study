## =====================================================================
## Simulation study: the POSITIVITY condition
## Implements the ADEMP plan "Positivity simulation study: ADEMP plan".
##
## Set-up follows ISDS Lecture 2: one fixed finite population of potential
## outcomes, random sampling of n units, treatment assignment, and repeated
## sampling to study the estimators of the ATE.
##
## Running example: 10,000 patients after hip surgery.
##   A = NSAID painkiller (1) or standard pain care (0)
##   Y = days in hospital (lower is better)
##   X = chronic kidney disease (CKD, 1) or normal kidneys (0);
##       NSAIDs are avoided / contraindicated in CKD.
##
## Part 1 (main study, aims A1-A3): two strata, pi(1) = 0.30, 0.10, 0.02, 0
## Part 2 (extension, aim A4):      K = 2, 4, 8, 16 strata
##
## Output: results_main.csv, results_extension.csv, raw_estimates.rds,
##         fig1_sampling_distributions_n200.png, fig2_coverage_main.png,
##         fig3_extension.png
## Figures show coverage and bias only when at least 100 of the 2,000 runs
## gave an estimate.
## =====================================================================

n.sim  <- 2000                 # repetitions per condition (P: MCSE coverage ~0.5%)
m      <- 10000                # population size (fixed, as in the lecture)
n.list <- c(50, 200, 1000)     # sample sizes
z      <- qnorm(0.975)         # Wald 95% CI: estimate +/- 1.96 SE

## =====================================================================
## M - Methods: the estimators of the ATE
## =====================================================================
## Arguments
##   Y, A    : outcome and treatment of the sampled patients
##   Z       : matrix of binary confounders (one column = main study)
##   S       : stratum number of each patient (1, ..., K)
##   p.true  : true propensity pi(x) of each patient (for IPTW with known pi)
##   ps.logit: TRUE = estimate the PS with logistic regression on the main
##             effects of Z (extension); FALSE = proportion treated per stratum
## Every estimator returns an estimate and an SE; NA = missing.

welch <- function(y1, y0) {
  # difference in means with Welch SE; missing if a group has < 2 patients
  if (length(y1) < 2 || length(y0) < 2) return(c(NA, NA))
  c(mean(y1) - mean(y0), sqrt(var(y1) / length(y1) + var(y0) / length(y0)))
}

estimate_all <- function(Y, A, Z, S, p.true, ps.logit = FALSE) {
  n   <- length(Y)
  est <- c(naive = NA, strat = NA, iptw.known = NA, iptw.strat = NA,
           iptw.logit = NA, reg = NA, aipw = NA, ate0 = NA)
  se  <- est
  diag <- c(any.empty = NA, maxw = NA)

  # strata in the sample with no treated or no untreated patient
  n1x <- tapply(A, S, sum); nx <- tapply(A, S, length); n0x <- nx - n1x
  diag["any.empty"] <- any(n1x == 0 | n0x == 0)

  # no treated or no untreated patients at all: every estimator missing
  if (sum(A) == 0 || sum(A) == n) return(list(est = est, se = se, diag = diag))

  ## (1) naive difference in means
  r <- welch(Y[A == 1], Y[A == 0]); est["naive"] <- r[1]; se["naive"] <- r[2]

  ## (2) stratified estimator: sum_x n(x)/n * (ybar1(x) - ybar0(x))
  ##     missing if a group in a stratum has fewer than 2 patients
  if (all(n1x >= 2 & n0x >= 2)) {
    d <- v <- 0
    for (s in names(nx)) {
      w <- nx[s] / n
      r <- welch(Y[S == s & A == 1], Y[S == s & A == 0])
      d <- d + w * r[1]; v <- v + w^2 * r[2]^2
    }
    est["strat"] <- d; se["strat"] <- sqrt(v)
  }

  ## (3)-(5) IPTW (Horvitz-Thompson form of the lecture)
  ##     Z_i = A Y / pi - (1 - A) Y / (1 - pi); weight 0/0 contributes nothing
  ##     SE: known pi -> sd(Z_i)/sqrt(n).
  ##     Estimated pi (logistic model with design matrix Xps) -> sandwich SE
  ##     that accounts for estimating pi:
  ##       phi_i = Z_i - theta + H' I^{-1} U_i,
  ##       U_i = Xps_i (A_i - pi_i)            (score of the PS model)
  ##       I   = mean(pi (1 - pi) Xps Xps')    (information of the PS model)
  ##       H   = mean(dZ_i / dbeta) = -mean((t1 (1 - pi) + t0 pi) Xps)
  iptw <- function(p, Xps = NULL) {
    t1 <- ifelse(A == 1, Y / p, 0); t0 <- ifelse(A == 0, Y / (1 - p), 0)
    Zi <- t1 - t0; theta <- mean(Zi); phi <- Zi - theta
    if (!is.null(Xps)) {
      ok <- p > 1e-8 & p < 1 - 1e-8          # units in a stratum with pi-hat 0 or 1: no correction
      Xo <- Xps[ok, , drop = FALSE]
      Xo <- Xo[, colSums(abs(Xo)) > 0, drop = FALSE]
      H  <- -colSums((t1[ok] * (1 - p[ok]) + t0[ok] * p[ok]) * Xo) / n
      I  <- crossprod(Xo * (p[ok] * (1 - p[ok])), Xo) / n
      U  <- matrix(0, n, ncol(Xo)); U[ok, ] <- Xo * (A[ok] - p[ok])
      Iinv <- tryCatch(solve(I), error = function(e) NULL)
      if (is.null(Iinv)) return(c(theta, NA))
      phi <- phi + drop(U %*% (Iinv %*% H))
    }
    c(theta, sd(phi) / sqrt(n))
  }
  r <- iptw(p.true); est["iptw.known"] <- r[1]; se["iptw.known"] <- r[2]

  p.strat <- as.vector((n1x / nx)[as.character(S)])   # proportion treated per stratum
  Xstrat  <- outer(S, sort(unique(S)), "==") * 1      # = logistic regression on factor(S)
  r <- iptw(p.strat, Xstrat); est["iptw.strat"] <- r[1]; se["iptw.strat"] <- r[2]
  w <- ifelse(A == 1, 1 / p.strat, 1 / (1 - p.strat))
  diag["maxw"] <- max(w[is.finite(w)]) / n             # largest weight as share of n

  if (ps.logit) {
    p.logit <- suppressWarnings(glm.fit(cbind(1, Z), A, family = binomial())$fitted.values)
    r <- iptw(p.logit, cbind(1, Z)); est["iptw.logit"] <- r[1]; se["iptw.logit"] <- r[2]
    p.aipw <- p.logit
  } else {
    p.aipw <- p.strat
  }

  ## (6) regression standardisation: beta_A from lm(Y ~ A + Z), model-based SE
  D   <- cbind(1, A, Z)
  fit <- lm.fit(D, Y)
  keep <- !is.na(fit$coefficients)            # drops a confounder constant in the sample
  D   <- D[, keep, drop = FALSE]
  fit <- lm.fit(D, Y)
  beta <- fit$coefficients
  sigma2 <- sum(fit$residuals^2) / (n - ncol(D))
  V <- sigma2 * solve(crossprod(D))
  est["reg"] <- beta[2]; se["reg"] <- sqrt(V[2, 2])

  ## (7) AIPW: outcome model = the regression, PS model = p.aipw
  ##     phi_i = b1 - b0 + A (Y - b1) / pi - (1 - A) (Y - b0) / (1 - pi)
  D1 <- D; D1[, 2] <- 1
  D0 <- D; D0[, 2] <- 0
  b1 <- drop(D1 %*% beta); b0 <- drop(D0 %*% beta)
  phi <- b1 - b0 + ifelse(A == 1, (Y - b1) / p.aipw, 0) -
                   ifelse(A == 0, (Y - b0) / (1 - p.aipw), 0)
  est["aipw"] <- mean(phi); se["aipw"] <- sd(phi) / sqrt(n)

  ## (8) secondary estimand: ATE in X = 0 (first confounder = CKD)
  r <- welch(Y[Z[, 1] == 0 & A == 1], Y[Z[, 1] == 0 & A == 0])
  est["ate0"] <- r[1]; se["ate0"] <- r[2]

  list(est = est, se = se, diag = diag)
}

## =====================================================================
## P - Performance measures with Monte Carlo SEs (Morris et al. 2019)
## =====================================================================
performance <- function(est, se, target) {
  ok <- !is.na(est) & !is.na(se)
  k  <- sum(ok)
  missing <- 1 - k / length(est)
  if (k < 2) {
    return(data.frame(n.est = k, bias = NA, mcse.bias = NA, emp.se = NA,
                      mcse.emp.se = NA, rmse = NA, coverage = NA,
                      mcse.coverage = NA, ci.width = NA, pct.missing = 100 * missing,
                      mcse.pct.missing = 100 * sqrt(missing * (1 - missing) / length(est))))
  }
  e <- est[ok]; s <- se[ok]
  cover <- mean(e - z * s <= target & target <= e + z * s)
  data.frame(
    n.est         = k,
    bias          = mean(e) - target,
    mcse.bias     = sd(e) / sqrt(k),
    emp.se        = sd(e),
    mcse.emp.se   = sd(e) / sqrt(2 * (k - 1)),
    rmse          = sqrt(mean((e - target)^2)),
    coverage      = 100 * cover,
    mcse.coverage = 100 * sqrt(cover * (1 - cover) / k),
    ci.width      = mean(2 * z * s),
    pct.missing   = 100 * missing,
    mcse.pct.missing = 100 * sqrt(missing * (1 - missing) / length(est)))
}

## One condition: n.sim repeated samples from a fixed population
run_condition <- function(pop, pi.pop, n, ps.logit, seed) {
  set.seed(seed)
  EST <- SE <- matrix(NA, n.sim, 8)
  DIAG <- matrix(NA, n.sim, 3,
                 dimnames = list(NULL, c("any.empty", "maxw", "n1.ckd")))
  for (i in 1:n.sim) {
    units <- sample(1:m, n, replace = FALSE)                 # random sampling
    Z  <- pop$Z[units, , drop = FALSE]
    S  <- pop$S[units]
    p  <- pi.pop[units]
    A  <- rbinom(n, 1, p)                                    # assignment pi(x)
    Y  <- A * pop$P1[units] + (1 - A) * pop$P0[units]        # consistency
    r  <- estimate_all(Y, A, Z, S, p, ps.logit)
    EST[i, ] <- r$est; SE[i, ] <- r$se
    DIAG[i, ] <- c(r$diag, sum(A == 1 & Z[, 1] == 1))
  }
  colnames(EST) <- colnames(SE) <- names(r$est)
  list(est = EST, se = SE, diag = DIAG)
}

summarise_condition <- function(res, pop, info) {
  out <- do.call(rbind, lapply(colnames(res$est), function(e) {
    target <- if (e == "ate0") pop$ATE0 else pop$ATE
    if (all(is.na(res$est[, e])) && e == "iptw.logit") return(NULL)
    cbind(info, estimator = e, target = target,
          performance(res$est[, e], res$se[, e], target))
  }))
  out$pct.empty.stratum <- 100 * mean(res$diag[, "any.empty"], na.rm = TRUE)
  out$median.max.weight <- median(res$diag[, "maxw"], na.rm = TRUE)
  out
}

## =====================================================================
## D - Data-generating mechanism, PART 1: main study with two strata
## =====================================================================
set.seed(2026)
X  <- rbinom(m, 1, 0.30)                          # CKD in 30% of the population
P0 <- round(10 + 4 * X + rnorm(m, 0, 2), 1)       # untreated stay (days)
e1 <- rnorm(m, 0, 1)

delta.list <- list(none = c(-2, -2),              # same effect in both strata
                   yes  = c(-2, -5))              # effect modification by CKD
pi1.list   <- c(0.30, 0.10, 0.02, 0)              # pi(1); pi(0) = 0.5 fixed

raw <- list(); results.main <- list(); cond <- 0
for (em in names(delta.list)) {
  P1  <- round(P0 + delta.list[[em]][X + 1] + e1, 1)   # treated stay (days)
  pop <- list(Z = matrix(X), S = X + 1, P0 = P0, P1 = P1,
              ATE = mean(P1 - P0),                     # E: population ATE
              ATE0 = mean((P1 - P0)[X == 0]))          # E: ATE in X = 0
  for (pi1 in pi1.list) {
    pi.pop <- ifelse(X == 1, pi1, 0.5)
    for (n in n.list) {
      cond <- cond + 1
      res  <- run_condition(pop, pi.pop, n, ps.logit = FALSE, seed = 1000 + cond)
      info <- data.frame(effect.mod = em, pi1 = pi1, n = n)
      raw[[paste("main", em, pi1, n, sep = "|")]] <- res
      results.main[[cond]] <- summarise_condition(res, pop, info)
      results.main[[cond]]$mean.treated.ckd <- mean(res$diag[, "n1.ckd"])
      cat("main", cond, "of 24 done\n")
    }
  }
}
results.main <- do.call(rbind, results.main)

## =====================================================================
## D - Data-generating mechanism, PART 2: extension with K = 2^p strata
## =====================================================================
set.seed(2027)
Zfull <- cbind(CKD   = rbinom(m, 1, 0.30),
               Age75 = rbinom(m, 1, 0.40),
               Diab  = rbinom(m, 1, 0.25),
               HF    = rbinom(m, 1, 0.15))
eps0 <- rnorm(m, 0, 2); eps1 <- rnorm(m, 0, 1)
b.ps  <- c(-0.8, -0.5, 0.3, -0.6)    # logit pi(x) = 0.3 + Z b.ps
b.y0  <- c( 4,    2,   1.5,  3  )    # y0 = 10 + Z b.y0 + noise
b.em  <- c(-3,    0,   0,   -1  )    # effect differs: delta = -2 + Z b.em

results.ext <- list(); cond <- 0
for (em in c("none", "yes")) {
  for (p in 1:4) {
    Z  <- Zfull[, 1:p, drop = FALSE]
    S  <- drop(Z %*% 2^(0:(p - 1))) + 1                  # stratum 1, ..., 2^p
    P0x <- round(10 + drop(Z %*% b.y0[1:p]) + eps0, 1)
    delta <- if (em == "none") rep(-2, m) else -2 + drop(Z %*% b.em[1:p])
    P1x <- round(P0x + delta + eps1, 1)
    pi.pop <- plogis(0.3 + drop(Z %*% b.ps[1:p]))
    pop <- list(Z = Z, S = S, P0 = P0x, P1 = P1x,
                ATE = mean(P1x - P0x), ATE0 = mean((P1x - P0x)[Z[, 1] == 0]))
    for (n in n.list) {
      cond <- cond + 1
      res  <- run_condition(pop, pi.pop, n, ps.logit = TRUE, seed = 5000 + cond)
      info <- data.frame(effect.mod = em, K = 2^p, n = n)
      raw[[paste("ext", em, 2^p, n, sep = "|")]] <- res
      results.ext[[cond]] <- summarise_condition(res, pop, info)
      cat("extension", cond, "of 24 done\n")
    }
  }
}
results.ext <- do.call(rbind, results.ext)

## =====================================================================
## Save results
## =====================================================================
num <- sapply(results.main, is.numeric); results.main[num] <- round(results.main[num], 3)
num <- sapply(results.ext,  is.numeric); results.ext[num]  <- round(results.ext[num], 3)
write.csv(results.main, "results_main.csv", row.names = FALSE)
write.csv(results.ext,  "results_extension.csv", row.names = FALSE)
saveRDS(raw, "raw_estimates.rds")

## =====================================================================
## Figures
## =====================================================================
col.n <- c("#257de0", "#f47230", "#00b894")     # n = 50, 200, 1000
ink   <- "#3d3d3d"; grid.col <- "#e6e6e6"
labs  <- c(naive = "Naive", strat = "Stratified", iptw.known = "IPTW known pi",
           iptw.strat = "IPTW est. pi", iptw.logit = "IPTW logistic pi",
           reg = "Regression", aipw = "AIPW", ate0 = "ATE in X = 0")

## Figure 1: sampling distributions at n = 200 (as the lecture's histograms)
png("fig1_sampling_distributions_n200.png", width = 1800, height = 1000, res = 130)
par(mfrow = c(2, 4), mar = c(7, 4, 3, 1), col.axis = ink, col.lab = ink, col.main = ink)
for (em in names(delta.list)) for (pi1 in pi1.list) {
  res <- raw[[paste("main", em, pi1, 200, sep = "|")]]
  ATE <- results.main$target[results.main$effect.mod == em &
                             results.main$estimator == "reg"][1]
  ests <- res$est[, c("naive", "strat", "iptw.known", "iptw.strat", "reg", "aipw")]
  colnames(ests) <- labs[colnames(ests)]
  ests[, colSums(!is.na(ests)) == 0] <- NA
  boxplot(ests, las = 2, outline = FALSE, ylim = c(-10, 4), col = "#cce3fd",
          border = "#1757ac", ylab = "ATE estimate (days)", cex.axis = 0.85,
          main = paste0("pi(1) = ", pi1, ", effect modification: ", em))
  abline(h = ATE, col = "#ec4647", lwd = 2)
  miss <- round(100 * colMeans(is.na(ests)))
  text(1:6, 3.5, ifelse(miss > 0, paste0(miss, "% NA"), ""), cex = 0.75, col = ink)
}
dev.off()

## Figure 2: coverage of the 95% CI, main study
png("fig2_coverage_main.png", width = 1900, height = 950, res = 130)
ests <- c("strat", "iptw.known", "iptw.strat", "reg", "aipw", "ate0")
par(mfrow = c(2, 6), mar = c(4.5, 4, 3, 1), oma = c(2.5, 0, 0, 0),
    col.axis = ink, col.lab = ink, col.main = ink)
for (em in c("none", "yes")) for (e in ests) {
  plot(NA, xlim = c(1, 4), ylim = c(0, 100), xaxt = "n", xlab = "pi(1)",
       ylab = "Coverage (%)", main = paste0(labs[e], "\neffect mod.: ", em), cex.main = 0.9)
  axis(1, at = 1:4, labels = pi1.list)
  abline(h = seq(0, 100, 20), col = grid.col); abline(h = 95, lty = 2, col = ink)
  for (j in seq_along(n.list)) {
    d <- results.main[results.main$effect.mod == em & results.main$estimator == e &
                      results.main$n == n.list[j], ]
    d <- d[match(pi1.list, d$pi1), ]
    d$coverage[d$n.est < 100] <- NA          # too few estimates to show coverage
    lines(1:4, d$coverage, col = col.n[j], lwd = 2)
    points(1:4, d$coverage, col = col.n[j], pch = 16, cex = 1.2)
  }
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom", legend = paste("n =", n.list), col = col.n, lwd = 2, pch = 16,
       horiz = TRUE, bty = "n", text.col = ink)
dev.off()

## Figure 3: extension (no effect modification) against the number of strata K
##   top row: % missing (stratified), % samples with an empty group, bias
##   bottom row: coverage of the 95% CI
png("fig3_extension.png", width = 1900, height = 950, res = 130)
par(mfrow = c(2, 5), mar = c(4.5, 4, 3, 1), oma = c(2.5, 0, 0, 0),
    col.axis = ink, col.lab = ink, col.main = ink)
panel <- function(e, meas, ylab, ylim, main, ref = NULL) {
  plot(NA, xlim = c(1, 4), ylim = ylim, xaxt = "n", xlab = "Number of strata K",
       ylab = ylab, main = main, cex.main = 0.9)
  axis(1, at = 1:4, labels = c(2, 4, 8, 16))
  abline(h = pretty(ylim), col = grid.col)
  if (!is.null(ref)) abline(h = ref, lty = 2, col = ink)
  for (j in seq_along(n.list)) {
    d <- results.ext[results.ext$effect.mod == "none" & results.ext$estimator == e &
                     results.ext$n == n.list[j], ]
    d <- d[match(c(2, 4, 8, 16), d$K), ]
    if (meas %in% c("bias", "coverage")) d[[meas]][d$n.est < 100] <- NA
    lines(1:4, d[[meas]], col = col.n[j], lwd = 2)
    points(1:4, d[[meas]], col = col.n[j], pch = 16, cex = 1.2)
  }
}
panel("strat", "pct.missing", "Missing estimates (%)", c(0, 100), "Stratified: missing")
panel("strat", "pct.empty.stratum", "Samples (%)", c(0, 100),
      "Samples with a stratum\nlacking treated or untreated")
panel("iptw.strat", "bias", "Bias (days)", c(-1, 0.25), "IPTW est. pi (per stratum): bias", 0)
panel("iptw.logit", "bias", "Bias (days)", c(-1, 0.25), "IPTW logistic pi: bias", 0)
panel("reg", "bias", "Bias (days)", c(-1, 0.25), "Regression: bias", 0)
for (e in c("strat", "iptw.strat", "iptw.logit", "reg", "aipw"))
  panel(e, "coverage", "Coverage (%)", c(0, 100), paste0(labs[e], ": coverage"), 95)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom", legend = paste("n =", n.list), col = col.n, lwd = 2, pch = 16,
       horiz = TRUE, bty = "n", text.col = ink)
dev.off()
