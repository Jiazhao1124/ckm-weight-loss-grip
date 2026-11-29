## Weighted Cox and Fine-Gray models per cohort, random-effects pooling (validation of the Python pipeline)
suppressPackageStartupMessages({library(data.table); library(survival)})
d <- fread("derived/r_input.csv")
d[, grp := factor(grp, levels = c("stable", "gain", "loss_pres", "loss_cat"))]
G <- c("gain", "loss_pres", "loss_cat")
cohorts <- c("CHARLS", "HRS", "ELSA")

coef_tab <- function(fit, outcome, cohort) {
  s <- summary(fit)$coefficients
  rn <- paste0("grp", G)
  data.table(cohort = cohort, outcome = outcome, group = G,
             b = s[rn, "coef"], se = s[rn, "robust se"])
}

fg_fit <- function(dd, cause) {
  dd <- dd[!is.na(Tc) & Tc > 0]
  dd[, ev := factor(Ec, levels = 0:2, labels = c("cens", "cvd", "death"))]
  fg <- finegray(Surv(Tc, ev) ~ ., data = dd[, .(pid, Tc, ev, grp, w)], etype = cause)
  coxph(Surv(fgstart, fgstop, fgstatus) ~ grp, data = fg, weights = fgwt * w, cluster = pid)
}

res <- rbindlist(lapply(cohorts, function(co) {
  dd <- d[cohort == co]
  m1 <- coxph(Surv(futime, death) ~ grp, data = dd, weights = w, robust = TRUE)
  rbind(coef_tab(m1, "death", co),
        coef_tab(fg_fit(copy(dd), "cvd"), "cvd", co),
        coef_tab(fg_fit(copy(dd), "death"), "noncvd_death", co))
}))

dl <- function(b, se) {
  w <- 1 / se^2; bf <- sum(w * b) / sum(w); Q <- sum(w * (b - bf)^2); k <- length(b)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (se^2 + tau2); br <- sum(wr * b) / sum(wr); ser <- sqrt(1 / sum(wr))
  list(b = br, se = ser, I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0)
}
pooled <- res[, {p <- dl(b, se); .(cohort = "Pooled", b = p$b, se = p$se, I2 = p$I2)}, by = .(outcome, group)]
out <- rbind(res[, I2 := NA_real_], pooled, use.names = TRUE)
out[, `:=`(hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))]
fwrite(out, "derived/r_models.csv")
print(out[, .(outcome, cohort, group, est = sprintf("%.2f (%.2f-%.2f)", hr, lo, hi), I2 = round(I2, 2))])
