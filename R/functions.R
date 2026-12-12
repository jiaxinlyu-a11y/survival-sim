library(survival)
library(mvtnorm)

# Generate data: event time = piecewise exponential (hazard h1 before tau, h2 after)
gen_data2 <- function(n, rate_old, hr1, hr2, tau, cens_rate) {
  group <- rep(c("old", "new"), each = n)
  h1 <- ifelse(group == "old", rate_old, rate_old * hr1)   # hazard before tau
  h2 <- ifelse(group == "old", rate_old, rate_old * hr2)   # hazard after tau
  
  e <- rexp(2 * n, 1)    # random "risk budget" for each patient
  t_event <- ifelse(e <= h1 * tau, e / h1, tau + (e - h1 * tau) / h2)
  
  t_cens <- rexp(2 * n, cens_rate)
  data.frame(
    group = factor(group, levels = c("old", "new")),
    time  = pmin(t_event, t_cens),
    event = as.integer(t_event <= t_cens)
  )
}

# Cox HR and p-value, log-rank p-value
run_methods <- function(d) {
  cox <- summary(coxph(Surv(time, event) ~ group, data = d))
  lr  <- survdiff(Surv(time, event) ~ group, data = d)
  c(HR        = as.numeric(cox$coefficients[1, "exp(coef)"]),
    p_cox     = as.numeric(cox$coefficients[1, "Pr(>|z|)"]),
    p_logrank = 1 - pchisq(lr$chisq, df = 1))
}

# RMST difference (new - old) up to tau, and its p-value
rmst_diff <- function(d, tau = 24) {
  fit  <- survfit(Surv(time, event) ~ group, data = d)
  tb   <- summary(fit, rmean = tau)$table
  diff <- tb["group=new", "rmean"] - tb["group=old", "rmean"]
  se   <- sqrt(tb["group=new", "se(rmean)"]^2 + tb["group=old", "se(rmean)"]^2)
  c(rmst_diff = diff, p_rmst = 2 * (1 - pnorm(abs(diff / se))))
}

# True survival curve: hazard h1 before tau, h2 after
S <- function(t, h1, h2, tau = 6) {
  ifelse(t <= tau, exp(-h1 * t), exp(-h1 * tau - h2 * (t - tau)))
}

# True RMST: area under the true curve from 0 to L
rmst_true <- function(h1, h2, L = 24) {
  curve_fn <- function(t) S(t, h1, h2)
  integrate(curve_fn, 0, L)$value
}

# Censoring rate that makes a target share of the old group censored
cens_rate_for <- function(target, rate_old = 0.05) {
  target * rate_old / (1 - target)
}

# Monte Carlo standard error of a proportion
mc_se <- function(p, nsim) sqrt(p * (1 - p) / nsim)

# hr1 (before month 6) and hr2 (after month 6) for each scenario
hr_table <- list(
  null         = c(1, 1),
  proportional = c(0.7, 0.7),
  delayed      = c(1, 0.5),
  crossing     = c(1.5, 0.5)
)
# ---- Weighted log-rank tests and MaxCombo ----
# Fleming-Harrington weight at event time t: w(t) = S(t-)^rho * (1 - S(t-))^gamma,
# where S(t-) is the pooled Kaplan-Meier estimate just before t.
#   rho = 0, gamma = 0: ordinary log-rank (equal weight at every time)
#   rho = 1, gamma = 0: more weight on early differences
#   rho = 0, gamma = 1: more weight on late differences
#   rho = 1, gamma = 1: more weight on differences in the middle
# Returns the standardized statistic Z for each weight and the correlation matrix of the Z's.
wlr_stats <- function(d, rg = list(c(0, 0), c(1, 0), c(0, 1), c(1, 1))) {
  is_new <- d$group == "new"
  ut  <- sort(unique(d$time))        # every distinct time
  idx <- match(d$time, ut)           # position of each patient's time in ut
  m   <- length(ut)

  leave_all <- tabulate(idx, m)                        # patients leaving the risk set at each time
  leave_new <- tabulate(idx[is_new], m)
  d_all <- tabulate(idx[d$event == 1], m)              # events at each time
  d_new <- tabulate(idx[d$event == 1 & is_new], m)

  risk_all <- nrow(d) - c(0, cumsum(leave_all))[1:m]   # number at risk just before each time
  risk_new <- sum(is_new) - c(0, cumsum(leave_new))[1:m]
  s_prev   <- c(1, cumprod(1 - d_all / risk_all))[1:m] # pooled KM just before each time

  # keep only the times where at least one event happened
  keep <- d_all > 0
  dd <- d_all[keep]; rn <- risk_all[keep]; r1 <- risk_new[keep]
  o1 <- d_new[keep]; s  <- s_prev[keep]

  p1 <- r1 / rn
  e1 <- dd * p1                                          # expected events in the new group
  v  <- dd * p1 * (1 - p1) * (rn - dd) / pmax(rn - 1, 1) # variance at each time

  W <- sapply(rg, function(p) s^p[1] * (1 - s)^p[2])     # one column of weights per test
  u <- colSums(W * (o1 - e1))                            # weighted (observed - expected)
  C <- crossprod(W * sqrt(v))                            # covariance matrix of the u's
  sdv <- sqrt(diag(C))
  list(z = u / sdv, corr = C / outer(sdv, sdv))
}

# p-values of the weighted log-rank test FH(0, 1) and of MaxCombo (largest |Z| of the four tests)
run_weighted <- function(d) {
  st <- wlr_stats(d)
  z_max <- max(abs(st$z))
  # pmvnorm() draws random numbers internally. Save the random-number state and restore it
  # afterwards, so that this function does not change the data that are generated later.
  seed_before <- get(".Random.seed", envir = .GlobalEnv)
  # P(all four |Z| <= z_max); the four correlated Z's are the MaxCombo null distribution
  p_in <- pmvnorm(lower = rep(-z_max, 4), upper = rep(z_max, 4), corr = st$corr)
  assign(".Random.seed", seed_before, envir = .GlobalEnv)
  c(p_wlr      = 2 * (1 - pnorm(abs(st$z[3]))),
    p_maxcombo = max(1 - as.numeric(p_in), 0))
}
