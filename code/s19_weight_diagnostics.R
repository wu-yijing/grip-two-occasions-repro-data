## S19 Panel B: the survey weight and the estimate it produces.
##
## Reports the distribution of the normalised biomarker weight, the Kish
## effective sample size, its correlation with exposure and outcome, and the
## confirmed contrast after the largest weights are trimmed at 3.
## NOTE. the weight vector is stored as a column of the data frame (wt3) so that
## coxph() resolves it inside `data`; passing a free-standing vector named `w`
## would silently bind the raw survey weight already present in the frame.
suppressMessages(library(survival))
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

q <- quantile(cc$wn, c(.05, .50, .95))
cat(sprintf("weight: median %.2f (5th-95th %.2f-%.2f), range %.2f-%.2f, above 5: %d\n",
            q[2], q[1], q[3], min(cc$wn), max(cc$wn), sum(cc$wn > 5)))
cat(sprintf("Kish effective n = %.0f (%.1f%% of %d)\n",
            sum(cc$wn)^2 / sum(cc$wn^2), 100 * (sum(cc$wn)^2 / sum(cc$wn^2)) / nrow(cc), nrow(cc)))
cat(sprintf("correlation with age %.3f, grip %.3f, death %.3f\n",
            cor(cc$wn, cc$age13), cor(cc$wn, cc$grip_13), cor(cc$wn, cc$st)))

fit <- function(term, trim) {
  cc$wt3 <- if (trim) pmin(cc$wn, 3) else cc$wn
  s <- summary(coxph(as.formula(paste0("Surv(tp, st) ~ ", term, " + age13 + sex + bmi")),
                     data = cc, weights = wt3, cluster = com))$coefficients
  c(exp(s[1, 1]), exp(s[1, 1] - 1.96 * s[1, 4]), exp(s[1, 1] + 1.96 * s[1, 4]))
}
for (tr in c(FALSE, TRUE)) {
  a <- fit("conf", tr); b <- fit("single", tr)
  cat(sprintf("%-9s conf %.2f (%.2f-%.2f) | single %.2f (%.2f-%.2f) | retained %.0f%%\n",
              ifelse(tr, "trimmed", "supplied"), a[1], a[2], a[3], b[1], b[2], b[3],
              100 * log(b[1]) / log(a[1])))
}
