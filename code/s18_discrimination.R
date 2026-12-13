## S18: single-occasion vs confirmed indicator, discrimination on the model risk sets.
## Also prints the weight-construction diagnostic for Section 2.6.
## Aggregates only; no microdata leaves this machine.
suppressMessages({library(pROC); library(survival)})
CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")

wauc <- function(y, p, w) {
  o <- order(p, decreasing = TRUE); y <- y[o]; w <- w[o]
  neg_below <- sum(w[y == 0]) - cumsum(ifelse(y == 0, w, 0))
  sum(w[y == 1] * neg_below[y == 1]) / (sum(w[y == 1]) * sum(w[y == 0]))
}
AUC <- function(y, p) as.numeric(pROC::auc(pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)))
dP  <- function(y, p1, p2) {
  r1 <- pROC::roc(y, p1, levels = c(0,1), direction = "<", quiet = TRUE)
  r2 <- pROC::roc(y, p2, levels = c(0,1), direction = "<", quiet = TRUE)
  pROC::roc.test(r1, r2, method = "delong")$p.value
}

B <- readRDS(file.path(CHARLS_DATA, "cohort_w.rds"))
B$com <- substr(B$key, 1, 5)
B$low11 <- as.integer(ifelse(B$sex == 1, B$grip_11 < 28, B$grip_11 < 18))
B$low13 <- as.integer(ifelse(B$sex == 1, B$grip_13 < 28, B$grip_13 < 18))
B$low15 <- as.integer(ifelse(B$sex == 1, B$grip_15 < 28, B$grip_15 < 18))
B$w <- ifelse(is.na(B$w_bio), B$w_ind, B$w_bio)
B$w[is.na(B$w)] <- median(B$w, na.rm = TRUE)
B$wn <- B$w / mean(B$w, na.rm = TRUE)

## ---- weight diagnostic ---------------------------------------------------
cat("=== weight construction (backward landmark, core-complete) ===\n")
L <- subset(B, n_obs_13 == 6 & n_any_13 == 0)
L$conf <- as.integer(L$low13 == 1 & L$low11 == 1)
L$single <- as.integer(L$low13 == 1)
cc <- L[complete.cases(L[, c("age13", "sex", "bmi")]), ]
cat("landmark n =", nrow(L), " core-complete n =", nrow(cc), "\n")
cat(sprintf("  w_bio present: %4d (%.1f%%) | w_bio missing, w_ind used: %4d | both missing (median-filled): %3d\n",
            sum(!is.na(cc$w_bio)), 100*mean(!is.na(cc$w_bio)),
            sum(is.na(cc$w_bio) & !is.na(cc$w_ind)),
            sum(is.na(cc$w_bio) & is.na(cc$w_ind))))
cc$w_hyb <- ifelse(is.na(cc$w_bio), cc$w_ind, cc$w_bio)
cc$w_hyb[is.na(cc$w_hyb)] <- median(cc$w_hyb, na.rm = TRUE)
cc$wn_hyb <- cc$w_hyb / mean(cc$w_hyb, na.rm = TRUE)
cc$wn_bio <- cc$w_bio / mean(cc$w_bio, na.rm = TRUE)
cc$wn_ind <- cc$w_ind / mean(cc$w_ind, na.rm = TRUE)
cc$st <- as.integer(cc$dead23)
cc$tp <- ifelse(cc$dead18 == 1, 5, ifelse(cc$dead20 == 1, 7, 10)); cc$tp[is.na(cc$tp)] <- 10
fit <- function(term, wcol) {
  f <- as.formula(paste0("Surv(tp,st) ~ ", term, " + age13 + sex + bmi"))
  m <- if (is.null(wcol)) coxph(f, data = cc, cluster = com)
       else coxph(f, data = cc, weights = cc[[wcol]], cluster = com)
  s <- summary(m)$coefficients
  c(exp(s[1,1]), exp(s[1,1]-1.96*s[1,4]), exp(s[1,1]+1.96*s[1,4]))
}
for (lab in c("hybrid (published)", "w_bio only", "w_ind only", "unweighted")) {
  wcol <- switch(lab, "hybrid (published)" = "wn_hyb", "w_bio only" = "wn_bio", "w_ind only" = "wn_ind", "unweighted" = NULL)
  a <- try(fit("conf", wcol), silent = TRUE)
  if (inherits(a, "try-error")) { cat(sprintf("  %-20s failed\n", lab)); next }
  b <- fit("single", wcol)
  cat(sprintf("  %-20s conf %.2f (%.2f-%.2f) | single %.2f (%.2f-%.2f) | retained %.0f%%\n",
              lab, a[1], a[2], a[3], b[1], b[2], b[3], 100*log(b[1])/log(a[1])))
}

## ---- discrimination frames ----------------------------------------------
mk <- function(d, yvar, gvar, y) {
  d <- d[!is.na(d[[yvar]]), ]
  s <- d[!is.na(d[[gvar]]) & !is.na(d$age13) & !is.na(d$sex), ]
  s$y <- as.integer(s[[yvar]] == y)
  s
}
report <- function(s, gvar, label) {
  gC <- glm(as.formula(paste("y ~", gvar, "+ age13 + sex")), data = s, family = binomial)
  g1 <- glm("y ~ single + age13 + sex", data = s, family = binomial)
  g2 <- glm("y ~ conf + age13 + sex", data = s, family = binomial)
  g4 <- glm("y ~ def + age13 + sex", data = s, family = binomial)
  pC <- fitted(gC); p1 <- fitted(g1); p2 <- fitted(g2); p4 <- fitted(g4)
  cat(sprintf("%-22s n=%4d ev=%3d | cont %.3f single %.3f conf %.3f four %.3f | d(conf-single) %+.3f p=%.3f | d(four-single) %+.3f p=%.3f | d(cont-conf) %+.3f p=%.3f | wt %.3f %.3f\n",
              label, nrow(s), sum(s$y), AUC(s$y,pC), AUC(s$y,p1), AUC(s$y,p2), AUC(s$y,p4),
              AUC(s$y,p2)-AUC(s$y,p1), dP(s$y,p1,p2),
              AUC(s$y,p4)-AUC(s$y,p1), dP(s$y,p1,p4),
              AUC(s$y,pC)-AUC(s$y,p2), dP(s$y,p2,pC),
              wauc(s$y,p1,s$wn), wauc(s$y,p2,s$wn)))
  invisible(c(n=nrow(s), ev=sum(s$y), auc_c=AUC(s$y,pC), auc_s=AUC(s$y,p1), auc_k=AUC(s$y,p2), auc_4=AUC(s$y,p4),
              p_ks=dP(s$y,p1,p2), p_4s=dP(s$y,p1,p4)))
}

cat("\n=== S18: discrimination on the model risk sets (covariates age + sex) ===\n")
B$def <- factor(ifelse(B$low13 == 1 & B$low11 == 1, "confirmed",
              ifelse(B$low13 == 1, "unconfirmed",
              ifelse(B$low11 == 1, "remitted", "never"))),
              levels = c("never","remitted","unconfirmed","confirmed"))
B$single <- B$low13; B$conf <- as.integer(B$def == "confirmed")
d1 <- mk(subset(B, n_obs_13 == 6 & n_any_13 == 0), "sev18", "grip_13", 1)
report(d1, "grip_13", "disability, backward")

## forward frame: three valid readings, ADL-free at 2015
three <- subset(B, !is.na(grip_11) & !is.na(grip_13) & !is.na(grip_15))
cat("three-reading sample:", nrow(three), "\n")
F <- subset(three, n_obs_15 == 6 & n_any_15 == 0)
cat("forward landmark:", nrow(F), "\n")
F$def <- factor(ifelse(F$low13 == 1 & F$low15 == 1, "confirmed",
              ifelse(F$low15 == 1, "unconfirmed",
              ifelse(F$low13 == 1, "incident", "never"))),
              levels = c("never","unconfirmed","incident","confirmed"))
F$single <- F$low15; F$conf <- as.integer(F$def == "confirmed")
d2 <- mk(F, "sev18", "grip_15", 1)
report(d2, "grip_15", "disability, forward")

d3 <- mk(subset(B, n_obs_13 == 6 & n_any_13 == 0), "dead23", "grip_13", 1)
report(d3, "grip_13", "mortality, backward")

d4 <- mk(F, "dead23", "grip_15", 1)
report(d4, "grip_15", "mortality, forward")
cat("\n(deaths by 2023 in the forward frame: ", sum(d4$y), ")\n", sep="")
