## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,
                      fig.width = 7, fig.height = 3.6, fig.align = "center",
                      out.width = "\\linewidth")
library(splines)
set.seed(139)
pct <- function(x, k = 1) sprintf(paste0("%.", k, "f%%"), 100 * x)
options(knitr.table.format = "latex")
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))

d <- read.csv("data/online_shoppers_intention.csv")
stopifnot(nrow(d) == 12330L, ncol(d) == 18L, !anyNA(d))
a <- subset(d, VisitorType %in% c("New_Visitor", "Returning_Visitor"))
a$y <- as.integer(a$Revenue)
a$New <- as.integer(a$VisitorType == "New_Visitor")
a$Month <- sub("June", "Jun", a$Month)
a$Month <- factor(a$Month, levels = intersect(month.abb, a$Month))
traffic_n <- table(a$TrafficType)
sparse_traffic <- names(traffic_n)[traffic_n < 50]
a$Traffic <- factor(ifelse(a$TrafficType %in% sparse_traffic, "Pooled", a$TrafficType))
a$L <- log1p(a$ProductRelated_Duration)
a$Z <- as.integer(a$ProductRelated_Duration == 0)

# Natural cubic spline in log(1 + seconds) for sessions with recorded time.
# Knots at the quartiles of positive durations; zero-duration sessions get
# basis value 0 and their own level through Z.
pos <- a$L[a$Z == 0]
spline_basis <- ns(pos, knots = quantile(pos, c(.25, .5, .75)),
                   Boundary.knots = range(pos))
S <- matrix(0, nrow(a), 4, dimnames = list(NULL, paste0("S", 1:4)))
S[a$Z == 0, ] <- spline_basis
a <- cbind(a, S)
basis_at <- function(l) as.numeric(predict(spline_basis, l))

n_new <- sum(a$New); n_ret <- sum(1 - a$New)

# Readable labels for R coefficient names in tables.
term_label <- function(x) sapply(strsplit(x, ":", fixed = TRUE), function(parts) {
  lab <- c("(Intercept)" = "Intercept", L = "log(1 + seconds)", New = "New visitor",
           ProductRelated = "Product pages", WeekendTRUE = "Weekend", Weekend = "Weekend",
           Month = "Month", Traffic = "Traffic source", Z = "Zero recorded time",
           TrafficPooled = "Traffic source: pooled")
  one <- function(t) {
    if (t %in% names(lab)) return(unname(lab[t]))
    t <- sub("^Month(.+)$", "Month: \\1", t)
    t <- sub("^Traffic(\\d+)$", "Traffic source \\1", t)
    sub("^S(\\d)$", "Spline basis \\1", t)
  }
  if (length(parts) == 1) return(one(parts))
  parts <- c(intersect(parts, "New"), setdiff(parts, "New"))  # "New x ..." first
  paste(c("New", tolower(sapply(parts[-1], one))), collapse = " × ")
})


## ----models, include=FALSE----------------------------------------------------
ctrl <- " + ProductRelated + Month + Weekend + Traffic"
forms <- list(
  M0 = "y ~ L + New",
  M1 = "y ~ L * New",
  M2 = "y ~ L + I(L^2) + New",
  M3 = "y ~ L + Z + New",
  M4 = "y ~ New + Z + S1 + S2 + S3 + S4",
  M5 = "y ~ New * (Z + S1 + S2 + S3 + S4)")
forms <- lapply(forms, function(f) as.formula(paste(f, ctrl)))
fits <- lapply(forms, glm, family = binomial, data = a)
lrt <- function(m0, m1) {
  t <- anova(fits[[m0]], fits[[m1]], test = "LRT")
  c(LR = t$Deviance[2], df = t$Df[2], p = t$`Pr(>Chi)`[2])
}
lrt_lin <- lrt("M0", "M1"); lrt_flex <- lrt("M4", "M5")
lrt_quad <- lrt("M0", "M2"); lrt_zero <- lrt("M0", "M3")
m4z <- glm(update(forms$M4, . ~ . + New:Z), family = binomial, data = a)  # common curve shape, separate zero levels
t_shape <- anova(m4z, fits$M5, test = "LRT")
lrt_shape <- c(LR = t_shape$Deviance[2], df = t_shape$Df[2], p = t_shape$`Pr(>Chi)`[2])
b4 <- coef(fits$M1)["L:New"]; se4 <- sqrt(vcov(fits$M1)["L:New", "L:New"])
ror <- exp(b4 + c(0, -1, 1) * qnorm(.975) * se4)
or_dur <- exp(coef(fits$M1)["L"]); or_new_mid <- exp(coef(fits$M1)["New"] + b4 * median(pos))

# Heteroskedasticity-robust (HC0 sandwich) covariance, computed directly.
robust_vcov <- function(m) {
  X <- model.matrix(m); p <- fitted(m); r <- m$y - p
  bread <- solve(crossprod(X * sqrt(p * (1 - p))))
  bread %*% crossprod(X * r) %*% bread
}
wald_p <- function(m, V, idx) {
  b <- coef(m)[idx]
  W <- drop(t(b) %*% solve(V[idx, idx, drop = FALSE]) %*% b)
  pchisq(W, length(idx), lower.tail = FALSE)
}
flex_terms <- grep("^New:", names(coef(fits$M5)), value = TRUE)
shape_terms <- setdiff(flex_terms, "New:Z")


## ----tabdesc------------------------------------------------------------------
desc <- function(s) {
  dd <- a[s, ]; q <- function(x) sprintf("%.1f (%.1f, %.1f)", median(x), quantile(x, .25), quantile(x, .75))
  c(Sessions = format(nrow(dd), big.mark = ","), Purchase = pct(mean(dd$y)),
    Dur = q(dd$ProductRelated_Duration / 60), Zero = pct(mean(dd$Z)),
    Pages = q(dd$ProductRelated), Weekend = pct(mean(dd$Weekend)),
    Nov = pct(mean(dd$Month == "Nov")), May = pct(mean(dd$Month == "May")),
    T2 = pct(mean(dd$TrafficType == 2)))
}
tb <- cbind(desc(a$New == 0), desc(a$New == 1))
rownames(tb) <- c("Sessions", "Purchase rate", "Product-page minutes, median (IQR)",
                  "Zero recorded time", "Product pages, median (IQR)", "Weekend",
                  "November sessions", "May sessions", "Traffic source 2")
knitr::kable(tb, booktabs = TRUE, col.names = c("Returning", "New"), align = "rr",
  caption = "Descriptive statistics by visitor type (analysis sample). November and May are the two busiest months; traffic source 2 is the most common source.")


## ----fig1, fig.cap = "Observed purchase rate by product-page time, with Wilson 95\\% intervals. The left-most bin is sessions with zero recorded time; the other bins are deciles of positive time (pooled across groups), labeled by their upper bound in minutes. The new-visitor rate is flat up to about 5 minutes, rises steeply to about 15 minutes, then roughly levels off; the returning-visitor rate rises steadily across the whole range."----
dec <- quantile(pos, seq(0.1, 0.9, 0.1))
a$bin <- cut(a$L, c(-Inf, 0, dec, Inf), labels = FALSE)
bin_lab <- c("0", sprintf("%.1f", expm1(dec) / 60), "max")
wilson <- function(x, n) {
  z <- qnorm(.975); p <- x / n; den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den; hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  cbind(p, ctr - hw, ctr + hw)
}
par(mar = c(4.2, 4.2, 1, 1))
plot(NA, xlim = c(0.7, 11.3), ylim = c(0, 0.6), xaxt = "n", yaxt = "n",
     xlab = "Product-page time (bin upper bound, minutes)", ylab = "Observed purchase rate")
axis(1, at = 1:11, labels = bin_lab, cex.axis = 0.85)
axis(2, at = seq(0, 0.6, 0.1), labels = paste0(seq(0, 60, 10), "%"), las = 1)
cols <- c("#2077A5", "#BD6C2F")
for (g in 0:1) {
  s <- a$New == g
  w <- wilson(tapply(a$y[s], a$bin[s], sum), tapply(a$y[s], a$bin[s], length))
  x <- 1:11 + c(-0.1, 0.1)[g + 1]
  arrows(x, w[, 2], x, w[, 3], angle = 90, code = 3, length = 0.03, col = cols[g + 1])
  lines(x, w[, 1], type = "b", pch = c(16, 17)[g + 1], col = cols[g + 1])
}
legend("topleft", c("Returning visitors", "New visitors"), col = cols, pch = c(16, 17),
       lty = 1, bty = "n")


## ----boot---------------------------------------------------------------------
set.seed(1391)
boot_lrt <- function(m0, m1, B = 1000) {
  if (is.character(m0)) m0 <- fits[[m0]]
  if (is.character(m1)) m1 <- fits[[m1]]
  X0 <- model.matrix(m0); X1 <- model.matrix(m1); p0 <- fitted(m0)
  obs <- deviance(m0) - deviance(m1)
  sims <- replicate(B, {
    ys <- rbinom(length(p0), 1, p0)
    glm.fit(X0, ys, family = binomial())$deviance - glm.fit(X1, ys, family = binomial())$deviance
  })
  (1 + sum(sims >= obs)) / (B + 1)
}
boot_p_lin <- boot_lrt("M0", "M1"); boot_p_flex <- boot_lrt("M4", "M5")
boot_p_shape <- boot_lrt(m4z, fits$M5)
# Parametric bootstrap interval for the ratio of odds ratios exp(beta4),
# resampling outcomes from the fitted pre-specified model M1.
X1 <- model.matrix(fits$M1); p1 <- fitted(fits$M1); j4 <- which(colnames(X1) == "L:New")
b4_boot <- replicate(1000, glm.fit(X1, rbinom(length(p1), 1, p1), family = binomial())$coefficients[j4])
ror_boot <- exp(quantile(b4_boot, c(.025, .975)))


## ----tab1---------------------------------------------------------------------
show <- c("L", "New", "L:New", "ProductRelated", "WeekendTRUE")
ci <- exp(cbind(coef(fits$M1), confint.default(fits$M1)))[show, ]
pv <- summary(fits$M1)$coefficients[show, 4]
knitr::kable(data.frame(
  Term = c("log(1 + seconds), returning visitors", "New visitor (at zero seconds)",
           "New × log(1 + seconds)", "Product pages (per page)", "Weekend"),
  OR = sprintf("%.3f", ci[, 1]), CI = sprintf("(%.3f, %.3f)", ci[, 2], ci[, 3]),
  p = fmt_p(pv)), booktabs = TRUE, align = "lrrr", row.names = FALSE,
  col.names = c("Term", "Odds ratio", "95% CI", "p-value"),
  caption = "Pre-specified model (log-linear duration with interaction). Month and traffic-source effects are in Table \\ref{tab:tabA2} in the Appendix.")


## ----fig2, fig.height = 5.4, fig.cap = "Binned residuals by visitor type, using up to 20 bins of log(1 + seconds) per group. Dashed lines are $\\pm 2$ standard errors. Top: the pre-specified log-linear model leaves a wave in new visitors' residuals (the model over-predicts purchase for visits of about 1 to 6 minutes and under-predicts it for visits of about 8 to 20 minutes). Bottom: the flexible model removes most of it."----
binres <- function(m, g) {
  s <- a$New == g; p <- fitted(m)[s]; r <- (a$y - fitted(m))[s]; x <- a$L[s]
  q <- cut(x, unique(quantile(x, seq(0, 1, length.out = 21))), include.lowest = TRUE)
  data.frame(x = tapply(x, q, mean), r = tapply(r, q, mean),
             se = 2 * sqrt(as.numeric(tapply(p * (1 - p), q, mean)) / as.numeric(table(q))))
}
par(mfrow = c(2, 2), mar = c(4, 4.2, 2, 1))
for (nm in c("M1", "M5")) for (g in 0:1) {
  b <- binres(fits[[nm]], g)
  plot(b$x, b$r, pch = 16, col = cols[g + 1], ylim = range(c(b$r, b$se, -b$se)),
       xlab = "log(1 + seconds), bin mean", ylab = "Average residual",
       main = paste(c("Log-linear model:", "Flexible model:")[(nm == "M5") + 1],
                    c("returning", "new")[g + 1]), cex.main = 0.95)
  lines(b$x, b$se, lty = 2); lines(b$x, -b$se, lty = 2); abline(h = 0, col = "grey50")
}
par(mfrow = c(1, 1))


## ----tab2---------------------------------------------------------------------
set.seed(1392)
cv_fold <- sample(rep(1:10, length.out = nrow(a)))
cv_ll <- lapply(forms, function(f) {
  ll <- numeric(nrow(a))
  for (k in 1:10) {
    m <- glm(f, binomial, a[cv_fold != k, ])
    p <- predict(m, a[cv_fold == k, ], type = "response"); y <- a$y[cv_fold == k]
    ll[cv_fold == k] <- -(y * log(p) + (1 - y) * log(1 - p))
  }
  ll
})
cv_loss <- sapply(cv_ll, mean)
mod_tab <- data.frame(
  Model = c("M0: log-linear, no interaction", "M1: log-linear + interaction (pre-specified)",
            "M2: M0 + quadratic", "M3: M0 + zero indicator",
            "M4: zero level + spline, no interaction", "M5: M4 with all terms × New"),
  k = sapply(fits, function(m) length(coef(m))),
  Deviance = sapply(fits, deviance), AIC = sapply(fits, AIC), BIC = sapply(fits, BIC),
  CV = cv_loss)
cv_pair <- function(m1, m2) { dl <- cv_ll[[m1]] - cv_ll[[m2]]; c(est = mean(dl), se = sd(dl) / sqrt(length(dl))) }
cv_dif <- cv_pair("M4", "M5"); cv_dif0 <- cv_pair("M0", "M4")
knitr::kable(mod_tab, booktabs = TRUE, row.names = FALSE, digits = c(0, 0, 1, 1, 1, 4),
  col.names = c("Model", "k", "Deviance", "AIC", "BIC", "CV log loss"),
  caption = "Model comparison on all 12,245 sessions. All models include page count, month, weekend, and traffic source. k is the number of parameters. CV log loss is the mean out-of-fold negative log-likelihood per session from 10-fold cross-validation (lower is better).")


## ----tab3---------------------------------------------------------------------
qs <- quantile(pos, c(.10, .25, .50, .75, .90))
b5 <- coef(fits$M5); V5 <- vcov(fits$M5)
seg <- do.call(rbind, lapply(1:4, function(i) {
  dB <- basis_at(qs[i + 1]) - basis_at(qs[i])
  v_ret <- setNames(numeric(length(b5)), names(b5)); v_ret[paste0("S", 1:4)] <- dB
  v_new <- v_ret; v_new[paste0("New:S", 1:4)] <- dB
  v_dif <- v_new - v_ret
  est <- function(v) { e <- sum(v * b5); s <- sqrt(drop(t(v) %*% V5 %*% v))
    sprintf("%.2f (%.2f, %.2f)", exp(e), exp(e - 1.96 * s), exp(e + 1.96 * s)) }
  data.frame(Change = sprintf("%.1f to %.1f min", expm1(qs[i]) / 60, expm1(qs[i + 1]) / 60),
             Ret = est(v_ret), New = est(v_new), Ratio = est(v_dif),
             p = 2 * pnorm(-abs(sum(v_dif * b5)) / sqrt(drop(t(v_dif) %*% V5 %*% v_dif))))
}))
new_in_upper_segment <- sum(a$New == 1 & a$L > qs[4] & a$L <= qs[5])
seg_p <- seg$p; seg$p <- NULL
knitr::kable(seg, booktabs = TRUE, row.names = FALSE, align = "lrrr",
  col.names = c("Browsing time change", "Returning: OR", "New: OR", "Ratio (new / returning)"),
  caption = "Adjusted odds ratios for purchase when product-page time moves between the 10th, 25th, 50th, 75th, and 90th percentiles of positive durations, from the flexible model M5 (Wald 95\\% intervals).")


## ----curves-------------------------------------------------------------------
set.seed(1393)
# Average predicted probability (standardized over the sample's controls), with
# pointwise 95% percentile bands from a nonparametric bootstrap: resample sessions
# with replacement within each visitor type and refit M5, 1,000 times.
X5 <- model.matrix(fits$M5)
by_group <- split(seq_len(nrow(a)), a$New)
draws <- t(replicate(1000, {
  i <- unlist(lapply(by_group, sample, replace = TRUE))
  glm.fit(X5[i, ], a$y[i], family = binomial())$coefficients
}))
draws <- draws[complete.cases(draws), , drop = FALSE]
grid <- seq(quantile(pos, .10), quantile(pos, .98), length.out = 40)
avg_prob <- function(l, g) {
  nd <- a; nd$New <- g; nd$Z <- as.integer(l == 0)
  bl <- if (l == 0) rep(0, 4) else basis_at(l)
  for (k in 1:4) nd[[paste0("S", k)]] <- bl[k]
  X <- model.matrix(delete.response(terms(fits$M5)), nd)
  colMeans(plogis(X %*% t(draws)))
}
curve_sims <- lapply(0:1, function(g) sapply(c(0, grid), avg_prob, g = g))
# Standardized probability gap under M0, which constrains the slopes to be equal.
common_slope_gap <- sapply(grid, function(l) {
  nd <- a; nd$L <- l; nd$New <- 1; p_new <- mean(predict(fits$M0, nd, type = "response"))
  nd$New <- 0; p_new - mean(predict(fits$M0, nd, type = "response"))
})


## ----fig3, fig.height = 3.4, fig.cap = "Average adjusted purchase probability from the flexible model, setting every session to each visitor type and browsing time while keeping its other covariates (left), and the new-minus-returning difference (right). The dashed red line on the right is the same difference under M0, which constrains the two log-odds slopes to be equal. Points labeled 0 are sessions with zero recorded time. The curves start at the 10th percentile of positive time. Bands are pointwise 95\\% bootstrap percentile intervals (1,000 resamples). Page counts are held at their observed values, so the longest durations are an extrapolation for sessions with few pages."----
band <- function(m) apply(m, 2, quantile, c(.5, .025, .975))
xs <- expm1(grid) / 60; x0 <- min(xs) * 0.4
zero_axis <- function() { axis(1, at = c(x0, 2, 10, 50), labels = c("0", "2", "10", "50")); abline(v = sqrt(x0 * min(xs)), col = "grey70", lty = 3) }
par(mfrow = c(1, 2), mar = c(4.2, 5.2, 1, 1))
plot(NA, xlim = c(x0, max(xs)), ylim = c(0, 0.5), log = "x", xaxt = "n", yaxt = "n",
     xlab = "Product-page minutes (log scale)", ylab = "Purchase probability")
axis(2, at = seq(0, 0.5, 0.1), labels = paste0(seq(0, 50, 10), "%"), las = 1); zero_axis()
for (g in 1:2) {
  bd <- band(curve_sims[[g]])
  polygon(c(xs, rev(xs)), c(bd[2, -1], rev(bd[3, -1])), col = adjustcolor(cols[g], 0.25), border = NA)
  lines(xs, bd[1, -1], col = cols[g], lwd = 2)
  points(x0, bd[1, 1], pch = c(16, 17)[g], col = cols[g])
  arrows(x0, bd[2, 1], x0, bd[3, 1], angle = 90, code = 3, length = 0.03, col = cols[g])
}
legend("topleft", c("Returning", "New"), col = cols, lwd = 2, bty = "n")
dif <- band(curve_sims[[2]] - curve_sims[[1]])
plot(NA, xlim = c(x0, max(xs)), ylim = range(dif, common_slope_gap), log = "x", xaxt = "n", yaxt = "n",
     xlab = "Product-page minutes (log scale)", ylab = "")
title(ylab = "New minus returning", line = 3.9)
axis(2, at = pretty(dif), labels = paste0(100 * pretty(dif), " pp"), las = 1); zero_axis()
polygon(c(xs, rev(xs)), c(dif[2, -1], rev(dif[3, -1])), col = "grey85", border = NA)
lines(xs, dif[1, -1], lwd = 2); abline(h = 0, lty = 2)
lines(xs, common_slope_gap, lwd = 2, lty = 2, col = "#B2182B")
legend("bottomright", c("Flexible model M5", "M0 (equal slopes)"),
       lty = c(1, 2), lwd = 2, col = c("black", "#B2182B"), bty = "n", cex = 0.8)
points(x0, dif[1, 1], pch = 15)
arrows(x0, dif[2, 1], x0, dif[3, 1], angle = 90, code = 3, length = 0.03)
par(mfrow = c(1, 1))
gap_at <- function(min) { j <- which.min(abs(xs - min)); dif[, j + 1] }
gap_peak <- max(dif[1, -1]); gap_peak_min <- xs[which.max(dif[1, -1])]
gap_q <- sapply(quantile(pos, c(.25, .5, .75)), function(l) quantile(avg_prob(l, 1) - avg_prob(l, 0), c(.5, .025, .975)))
gap_txt <- paste(sprintf("%.0f (%.0f to %.0f)", 100 * gap_q[1, ], 100 * gap_q[2, ], 100 * gap_q[3, ]), collapse = ", ")
gap_txt <- paste(gap_txt, "percentage points")


## ----tab4---------------------------------------------------------------------
refit_tests <- function(dd, fs = forms) {
  f <- lapply(fs[c("M0", "M1", "M4", "M5")], glm, family = binomial, data = dd)
  f4z <- glm(update(fs$M4, . ~ . + New:Z), family = binomial, data = dd)
  c(b4 = unname(coef(f$M1)["L:New"]),
    p_lin = anova(f$M0, f$M1, test = "LRT")$`Pr(>Chi)`[2],
    p_shape = anova(f4z, f$M5, test = "LRT")$`Pr(>Chi)`[2],
    p_flex = anova(f$M4, f$M5, test = "LRT")$`Pr(>Chi)`[2])
}
drop_forms <- function(fs) lapply(fs, function(f) update(f, . ~ . - ProductRelated))
cd5 <- cooks.distance(fits$M5)
odd <- with(a, Administrative + Informational + ProductRelated == 0 | (y == 1 & ProductRelated == 0))
rows <- list(
  "Main analysis" = refit_tests(a),
  "Drop exact duplicate rows" = refit_tests(a[!duplicated(a[, 1:18]), ]),
  "Drop sessions over 5 hours" = refit_tests(a[a$ProductRelated_Duration <= 5 * 3600, ]),
  "Drop no-page / no-product-page purchases" = refit_tests(a[!odd, ]),
  "Drop 20 largest Cook's distances (M5)" = refit_tests(a[-order(-cd5)[1:20], ]))
rob <- do.call(rbind, rows)
# Robust (sandwich) Wald tests on the full sample.
V5r <- robust_vcov(fits$M5)
rob <- rbind(rob, "Robust (HC0) Wald tests" = c(b4, wald_p(fits$M1, robust_vcov(fits$M1), "L:New"),
                                                wald_p(fits$M5, V5r, shape_terms),
                                                wald_p(fits$M5, V5r, flex_terms)))
# Traffic source as a random intercept.
g_forms <- lapply(c(forms[c("M0", "M1", "M4", "M5")], list(M4z = update(forms$M4, . ~ . + New:Z))),
  function(f) update(f, . ~ . - Traffic + (1 | TrafficType)))
gf <- lapply(g_forms, lme4::glmer, family = binomial, data = a)
rob <- rbind(rob, "Traffic source as random intercept" =
  c(unname(lme4::fixef(gf$M1)["L:New"]), anova(gf$M0, gf$M1)$`Pr(>Chisq)`[2],
    anova(gf$M4z, gf$M5)$`Pr(>Chisq)`[2], anova(gf$M4, gf$M5)$`Pr(>Chisq)`[2]))
rob <- rbind(rob, "Without page-count control" = refit_tests(a, drop_forms(forms)))
# Page count on the log scale or as a spline instead of linearly.
pc_forms <- function(rhs) lapply(forms, function(f)
  update(f, as.formula(paste(". ~ . - ProductRelated +", rhs))))
f_logpc <- pc_forms("log1p(ProductRelated)")
f_nspc <- pc_forms("ns(log1p(ProductRelated), 3)")
rob <- rbind(rob,
  "Page count as log(1 + pages)" = refit_tests(a, f_logpc),
  "Page count as spline in log(1 + pages)" = refit_tests(a, f_nspc))
aic_spline_pc <- AIC(glm(f_nspc$M5, family = binomial, data = a)) - AIC(fits$M5)
# Overall calibration: binned residuals against fitted probability (50 bins).
calib <- function(m, nb = 50) {
  p <- fitted(m); r <- a$y - p
  q <- cut(p, unique(quantile(p, seq(0, 1, length.out = nb + 1))), include.lowest = TRUE)
  data.frame(x = tapply(p, q, mean), r = tapply(r, q, mean),
             se = 2 * sqrt(as.numeric(tapply(p * (1 - p), q, mean)) / as.numeric(table(q))))
}
calib_out <- sapply(c("M1", "M5"), function(nm) {
  b <- calib(fits[[nm]]); c(out = sum(abs(b$r) > b$se), n = nrow(b))
})
tau <- sqrt(unlist(lme4::VarCorr(gf$M5)))
knot_p <- sapply(1:5, function(nk) {
  kn <- quantile(pos, seq(0, 1, length.out = nk + 2)[-c(1, nk + 2)])
  Bk <- ns(pos, knots = kn, Boundary.knots = range(pos))
  Tm <- matrix(0, nrow(a), ncol(Bk), dimnames = list(NULL, paste0("T", 1:ncol(Bk))))
  Tm[a$Z == 0, ] <- Bk; dk <- cbind(a, Tm); tt <- paste(colnames(Tm), collapse = " + ")
  k0 <- glm(as.formula(paste("y ~ New + Z +", tt, ctrl)), family = binomial, data = dk)
  k1 <- glm(as.formula(paste("y ~ New * (Z +", tt, ")", ctrl)), family = binomial, data = dk)
  k0_shape <- update(k0, . ~ . + New:Z)
  anova(k0_shape, k1, test = "LRT")$`Pr(>Chi)`[2]
})
# Knot-free check: penalized spline with a REML-smoothed difference curve for
# new visitors, on sessions with positive recorded time.
ap <- subset(a, Z == 0); ap$NewF <- ordered(ap$New)
gam_fit <- mgcv::gam(y ~ NewF + s(L) + s(L, by = NewF) + ProductRelated + Month + Weekend + Traffic,
                     family = binomial, data = ap, method = "REML")
gam_p <- summary(gam_fit)$s.table[2, "p-value"]
knitr::kable(data.frame(Check = rownames(rob), b4 = sprintf("%.3f", rob[, 1]),
  p_lin = fmt_p(rob[, 2]), p_shape = fmt_p(rob[, 3]), p_flex = fmt_p(rob[, 4])),
  booktabs = TRUE, row.names = FALSE, align = "lrrrr",
  col.names = c("Check", "$\\hat\\beta_4$", "Slope", "Shape (4 df)", "Joint (5 df)"), escape = FALSE,
  caption = "Robustness of the tests. $\\hat\\beta_4$ is the linear interaction estimate on the log-odds scale. The last three columns give p-values for the slope, shape, and joint interaction tests. The HC0 row uses Wald tests. The 1-df test is pre-specified. The 4-df and 5-df tests are exploratory.")


## ----split--------------------------------------------------------------------
set.seed(1394)
f_shape0 <- update(forms$M4, . ~ . + New:Z)
lrt_p <- function(dd, fa, fb) {
  dd$Traffic <- droplevels(dd$Traffic)
  anova(glm(fa, family = binomial, data = dd), glm(fb, family = binomial, data = dd),
        test = "LRT")$`Pr(>Chi)`[2]
}
strata <- interaction(a$New, a$y)
split_p <- t(replicate(200, {
  half <- ave(seq_len(nrow(a)), strata, FUN = function(i) sample(rep(1:2, length.out = length(i))))
  hb <- a[half == 2, ]
  c(shape = lrt_p(hb, f_shape0, forms$M5), lin = lrt_p(hb, forms$M0, forms$M1))
}))
p_m5 <- fitted(fits$M5)
half_power <- mean(replicate(200, {
  idx <- sample(nrow(a), floor(nrow(a) / 2)); hb <- a[idx, ]
  hb$y <- rbinom(nrow(hb), 1, p_m5[idx])
  lrt_p(hb, f_shape0, forms$M5)
}) < 0.05)


## ----tabA1--------------------------------------------------------------------
v <- car::vif(fits$M0)
knitr::kable(data.frame(Term = term_label(rownames(v)), GVIF = v[, 1], df = v[, 2], adj = v[, 3]),
  booktabs = TRUE, row.names = FALSE, digits = 2, escape = FALSE, position = "!hb",
  col.names = c("Term", "GVIF", "df", "$\\mathrm{GVIF}^{1/(2\\,\\mathrm{df})}$"),
  caption = "Generalized variance inflation factors for the baseline model M0.")


## ----tabA2--------------------------------------------------------------------
co <- summary(fits$M1)$coefficients
knitr::kable(data.frame(Term = term_label(rownames(co)), Estimate = co[, 1], SE = co[, 2],
                        OR = exp(co[, 1]), p = fmt_p(co[, 4])),
  booktabs = TRUE, row.names = FALSE, digits = 3, position = "!hb",
  col.names = c("Term", "Estimate (log-odds)", "SE", "Odds ratio", "p-value"),
  caption = "All coefficients of the pre-specified model M1. Reference levels: returning visitor, February, weekday, traffic source 1.")


## ----tabA3--------------------------------------------------------------------
alt <- list(M1 = fits$M1,
            quad = glm(update(forms$M2, . ~ . + L:New), family = binomial, data = a),
            zero = glm(update(forms$M3, . ~ . + L:New), family = binomial, data = a),
            both = glm(update(forms$M0, . ~ . + I(L^2) + Z + L:New), family = binomial, data = a))
knitr::kable(data.frame(
  Model = c("Pre-specified (M1)", "+ quadratic in L", "+ zero-duration indicator", "+ both"),
  b4 = sapply(alt, function(m) coef(m)["L:New"]),
  se = sapply(alt, function(m) sqrt(vcov(m)["L:New", "L:New"])),
  p = sapply(alt, function(m) fmt_p(summary(m)$coefficients["L:New", 4]))),
  booktabs = TRUE, row.names = FALSE, digits = 3,
  col.names = c("Model", "Interaction estimate", "SE", "p-value"),
  caption = "The linear interaction under the model-building steps in the analysis plan.")


## ----tabA4--------------------------------------------------------------------
co5 <- summary(fits$M5)$coefficients
keep <- c("New", "Z", paste0("S", 1:4), flex_terms)
knitr::kable(data.frame(Term = term_label(keep), Estimate = co5[keep, 1], SE = co5[keep, 2], p = fmt_p(co5[keep, 4])),
  booktabs = TRUE, row.names = FALSE, digits = 3,
  col.names = c("Term", "Estimate (log-odds)", "SE", "p-value"),
  caption = "Duration and visitor-type coefficients of the flexible model M5 (controls omitted). Spline basis 1 to 4 are $B_1, \\dots, B_4$ from Section 3.2; individual spline coefficients are not directly interpretable, see Table \\ref{tab:tab3} and Figure \\ref{fig:fig3}.")


## ----figA1, fig.height = 3.2, fig.cap = "Cook's distance and leverage for the flexible model M5. Table 5 reports the check after refitting without the 20 sessions with the largest Cook's distances."----
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1, 1))
plot(cd5, pch = 16, cex = 0.4, col = cols[a$New + 1], xlab = "Session index", ylab = "Cook's distance")
plot(hatvalues(fits$M5), cd5, pch = 16, cex = 0.4, col = cols[a$New + 1],
     xlab = "Leverage", ylab = "Cook's distance")
legend("topleft", c("Returning", "New"), col = cols, pch = 16, bty = "n")
par(mfrow = c(1, 1))


## ----figA2, fig.height = 3.2, fig.cap = "Binned residuals against fitted purchase probability (50 equal-size bins) for the pre-specified model M1 (left) and the flexible model M5 (right). Dashed lines are $\\pm 2$ standard errors; about 5\\% of bins are expected outside them by chance."----
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1))
for (nm in c("M1", "M5")) {
  b <- calib(fits[[nm]])
  plot(b$x, b$r, pch = 16, ylim = range(c(b$r, b$se, -b$se)),
       xlab = "Fitted probability, bin mean", ylab = "Average residual",
       main = c(M1 = "Pre-specified model M1", M5 = "Flexible model M5")[nm], cex.main = 0.95)
  lines(b$x, b$se, lty = 2); lines(b$x, -b$se, lty = 2); abline(h = 0, col = "grey50")
}
par(mfrow = c(1, 1))


## ----figA0, fig.height = 3, fig.cap = "Left: log product-page time by visitor type (zero-duration sessions at 0). Middle and right: bounce and exit rates by purchase outcome; both pile up at the cap of 0.2. These two rates are not used in the models."----
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 1, 1))
hist(a$L[a$New == 0], breaks = 40, freq = FALSE, col = adjustcolor(cols[1], 0.5), border = NA,
     main = "", xlab = "log(1 + seconds)", ylim = c(0, 0.5))
hist(a$L[a$New == 1], breaks = 40, freq = FALSE, col = adjustcolor(cols[2], 0.5), border = NA, add = TRUE)
legend("topleft", c("Returning", "New"), fill = adjustcolor(cols, 0.5), border = NA, bty = "n")
boxplot(BounceRates ~ Revenue, data = a, names = c("No purchase", "Purchase"), xlab = "", ylab = "Bounce rate", pch = 16, cex = 0.3)
boxplot(ExitRates ~ Revenue, data = a, names = c("No purchase", "Purchase"), xlab = "", ylab = "Exit rate", pch = 16, cex = 0.3)
par(mfrow = c(1, 1))
