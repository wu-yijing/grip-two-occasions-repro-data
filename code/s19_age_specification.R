## S19 Panel A: the age term replaced by splines and age bands.
##
## Risk set, exposure definitions, weights and clustering are those of
## code/m4_reproduce_table3.R, so the first row reproduces Table 3, Panel B
## (1.71 / 1.48 weighted, 1.35 / 1.23 unweighted, retained 73% and 67%).
suppressMessages({library(survival); library(splines)})
CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")

B <- readRDS(file.path(CHARLS_DATA, "cohort_w.rds"))
B$com   <- substr(B$key, 1, 5)
B$low11 <- as.integer(ifelse(B$sex == 1, B$grip_11 < 28, B$grip_11 < 18))
B$low13 <- as.integer(ifelse(B$sex == 1, B$grip_13 < 28, B$grip_13 < 18))
B$w  <- ifelse(is.na(B$w_bio), B$w_ind, B$w_bio)
B$w[is.na(B$w)] <- median(B$w, na.rm = TRUE)
B$wn <- B$w / mean(B$w, na.rm = TRUE)

L <- subset(B, n_obs_13 == 6 & n_any_13 == 0)
L$conf   <- as.integer(L$low13 == 1 & L$low11 == 1)
L$single <- as.integer(L$low13 == 1)
L$st <- as.integer(L$dead23)
L$tp <- ifelse(L$dead18 == 1, 5, ifelse(L$dead20 == 1, 7, 10)); L$tp[is.na(L$tp)] <- 10
cc <- L[complete.cases(L[, c("age13", "sex", "bmi")]), ]

specs <- c("linear" = "age13",
           "spline3" = "ns(age13, df = 2)",
           "spline4" = "ns(age13, df = 3)",
           "bands" = "cut(age13, c(-Inf, 55, 65, 75, Inf))")

hr <- function(expo, age, weighted) {
  f <- as.formula(paste0("Surv(tp, st) ~ ", expo, " + ", age, " + sex + bmi"))
  m <- if (weighted) coxph(f, data = cc, weights = wn, cluster = com) else coxph(f, data = cc, cluster = com)
  s <- summary(m)$coefficients
  c(exp(s[1, 1]), exp(s[1, 1] - 1.96 * s[1, 4]), exp(s[1, 1] + 1.96 * s[1, 4]))
}

cat(sprintf("n = %d, deaths = %d\n", nrow(cc), sum(cc$st)))
for (wt in c(TRUE, FALSE)) {
  cat(if (wt) "\nweighted\n" else "\nunweighted\n")
  for (k in names(specs)) {
    a <- hr("conf", specs[[k]], wt); b <- hr("single", specs[[k]], wt)
    cat(sprintf("%-9s conf %.2f (%.2f-%.2f) | single %.2f (%.2f-%.2f) | retained %.0f%%\n",
                k, a[1], a[2], a[3], b[1], b[2], b[3], 100 * log(b[1]) / log(a[1])))
  }
}
