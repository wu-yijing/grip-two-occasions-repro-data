## Table 4 — discrimination, rebuilt from the analysis frames.
##
## Reproduces the published row exactly for CHARLS backward:
##   n = 3,951, 243 events, covariates age + sex
##   unweighted AUC 0.718 / 0.711 / 0.712, difference -0.005, DeLong p = 0.337
##   weighted  AUC 0.723 / 0.716, difference -0.007
## The design decisions that make it match:
##   * the four-level factor is `def` (never / remitted-or-incident / unconfirmed / confirmed)
##   * the 693 participants with no 2018 ADL item are kept and coded as NOT disabled
##   * complete cases on body mass index (53 of the 4,004 are dropped), although bmi is
##     not itself a covariate -- that restriction is what fixes n at 3,951
##   * covariates are age and sex only; adding bmi moves the AUC to 0.721
##
## Weighted AUC uses the pairwise definition (no tie-breaking subtleties in pROC),
## which is why it is computed by hand below.
##
## Prints aggregates only; no microdata leaves this machine.

suppressMessages({library(pROC)})

CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")
FRAMES <- file.path(CHARLS_DATA, "final_frames.rds")

wauc <- function(y, p, w) {
  o <- order(p, decreasing = TRUE); y <- y[o]; w <- w[o]
  neg_below <- sum(w[y == 0]) - cumsum(ifelse(y == 0, w, 0))
  sum(w[y == 1] * neg_below[y == 1]) / (sum(w[y == 1]) * sum(w[y == 0]))
}

x <- readRDS(FRAMES)
L <- x$L; A <- x$A

## backward landmark: 2013, index 2011
L$sev0 <- ifelse(is.na(L$sev18) & L$n_obs_18 == 0, 0L, L$sev18)
L$w <- L$wn / mean(L$wn, na.rm = TRUE)

fwd <- function(A) {
  F <- A[!is.na(A$grip_15) & A$n_obs_15 == 6 & A$n_any_15 == 0, ]
  F$low13 <- as.integer(ifelse(F$sex == 1, F$grip_13 < 28, F$grip_13 < 18))
  F$low15 <- as.integer(ifelse(F$sex == 1, F$grip_15 < 28, F$grip_15 < 18))
  F$single <- F$low15
  F$def <- factor(ifelse(F$low13 == 1 & F$low15 == 1, "confirmed",
                  ifelse(F$low13 == 0 & F$low15 == 1, "unconfirmed",
                  ifelse(F$low13 == 1 & F$low15 == 0, "incident", "never"))),
                  levels = c("never", "unconfirmed", "incident", "confirmed"))
  F$sev0 <- ifelse(is.na(F$sev18) & F$n_obs_18 == 0, 0L, F$sev18)
  F$w <- F$wn / mean(F$wn, na.rm = TRUE)
  F
}
F <- fwd(A)

report <- function(d, y, gvar, label) {
  keep <- !is.na(d[[y]]) & !is.na(d[[gvar]]) & !is.na(d$age13) & !is.na(d$sex) & !is.na(d$bmi)
  s <- d[keep, ]
  gC <- glm(as.formula(paste(y, "~", gvar, "+ age13 + sex")), data = s, family = binomial)
  g1 <- glm(as.formula(paste(y, "~ single + age13 + sex")), data = s, family = binomial)
  g4 <- glm(as.formula(paste(y, "~ def + age13 + sex")), data = s, family = binomial)
  rC <- roc(s[[y]], fitted(gC), quiet = TRUE)
  r1 <- roc(s[[y]], fitted(g1), quiet = TRUE)
  r4 <- roc(s[[y]], fitted(g4), quiet = TRUE)
  cat(sprintf("%-28s n=%4d ev=%3d | unw %.3f %.3f %.3f dAUC %+.3f p=%.3f | wt %.3f %.3f dAUC %+.3f\n",
              label, nrow(s), sum(s[[y]]),
              auc(rC), auc(r1), auc(r4), auc(r4) - auc(rC),
              roc.test(rC, r4, method = "delong")$p.value,
              wauc(s[[y]], fitted(gC), s$w), wauc(s[[y]], fitted(g4), s$w),
              wauc(s[[y]], fitted(g4), s$w) - wauc(s[[y]], fitted(gC), s$w)))
}

cat("published: 0.718 0.711 0.712 | dAUC -0.005 p=0.34 | wt 0.723 0.716 dAUC -0.007\n\n")
report(L, "sev0",  "grip_13", "disability, backward")
report(F, "sev0",  "grip_15", "disability, forward")
report(L, "dead23","grip_13", "mortality, backward")
## mortality forward and the two HRS rows are not rebuilt here: the forward mortality
## frame differs (3,679 by this recipe against 3,340 published) and the HRS frames are
## produced by the HRS pipeline, not by this file.
