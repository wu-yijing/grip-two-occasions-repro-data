## S19 Panel C: disability at 2018, complete cases versus inverse-probability
## weighting for the probability that an ADL record was obtained.
##
## Frame: both definitions referred to participants never low (Table 3, Panel D).
## Covariates multiply imputed over 20 datasets; variance cluster-robust by
## county-level unit; estimates combined with Rubin's rules.
suppressMessages({library(mice); library(sandwich); library(mitools)})
CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")

L <- readRDS(file.path(CHARLS_DATA, "final_frames.rds"))$L
I <- readRDS(file.path(CHARLS_DATA, "imp20.rds"))

L$conf     <- as.integer(L$low13 == 1 & L$low11 == 1)
L$onetwo   <- as.integer(L$def != "never")
L$never    <- as.integer(L$def == "never")
L$interviewed <- as.integer(!is.na(L$n_obs_18))
L$observed    <- as.integer(!is.na(L$sev18))

## --- selection model: who has an ADL record among the 2018 survivors?
iv <- L[L$interviewed == 1 & complete.cases(L[, c("age13", "sex", "bmi")]), ]
sel <- glm(observed ~ onetwo + age13 + sex + bmi, data = iv, family = binomial())
print(round(summary(sel)$coefficients, 3))
q <- quantile(1 / fitted(sel), c(.01, .99))
L$ipw <- NA
L$ipw[match(iv$key, L$key)] <- pmin(pmax(1 / fitted(sel), q[1]), q[2])

## --- pooled fit over the 20 imputations
pool <- function(bs, Vs) {
  m <- length(bs); b <- mean(bs)
  W <- mean(vapply(Vs, function(V) V[2, 2], numeric(1))); Bv <- var(bs)
  T <- W + (1 + 1 / m) * Bv
  c(b, sqrt(T))
}
fit_mi <- function(expo, keep, ipw = FALSE) {
  bs <- numeric(0); Vs <- list()
  for (i in 1:20) {
    ci <- complete(I, i)
    ci$sev <- L$sev18; ci$conf <- L$conf; ci$onetwo <- L$onetwo
    ci$never <- L$never; ci$ipw <- L$ipw; ci$com <- L$com
    d <- ci[!is.na(ci$sev) & keep(ci), ]
    w <- if (ipw) d$wn * d$ipw else d$wn
    fit <- glm(as.formula(paste0("sev ~ ", expo, " + age13 + sex + bmi")),
               data = d, weights = w, family = quasibinomial())
    V <- vcovCL(fit, cluster = d$com, type = "HC0")
    bs <- c(bs, coef(fit)[2]); Vs[[i]] <- V
  }
  p <- pool(bs, Vs)
  c(exp(p[1]), exp(p[1] - 1.96 * p[2]), exp(p[1] + 1.96 * p[2]))
}

for (lab in c("complete case", "IPW")) {
  w <- lab == "IPW"
  a <- fit_mi("conf",   function(d) d$never == 1 | d$conf == 1, w)
  b <- fit_mi("onetwo", function(d) d$never == 1 | d$onetwo == 1, w)
  cat(sprintf("%-14s conf %.2f (%.2f-%.2f) | single %.2f (%.2f-%.2f) | retained %.0f%%\n",
              lab, a[1], a[2], a[3], b[1], b[2], b[3], 100 * log(b[1]) / log(a[1])))
}
