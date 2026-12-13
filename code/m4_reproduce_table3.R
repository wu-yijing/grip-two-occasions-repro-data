## M4: reproduce the hazard ratios of Table 3 from the archived pipeline.
##
## Estimator, identified by matching every published digit: complete cases on
## age, sex and body mass index (n = 4,511, 550 deaths); hybrid survey weight
## (w_bio, falling back to w_ind, median-filled, normalised to mean one);
## county-level clustering; cluster-robust standard errors; follow-up taken as
## the discrete 5/7/10-year value.
##
## Gives confirmed 1.71 (1.18-2.47) and single 1.48 (1.12-1.95) weighted,
## 1.35 (0.99-1.85) and 1.23 (0.99-1.52) unweighted, retained 73% and 67%.
## The multiply imputed fit over all 4,573 gives 1.77 for the same contrast.
suppressMessages({library(survival)})
CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")

B <- readRDS(file.path(CHARLS_DATA, "cohort_w.rds"))
B$com <- substr(B$key,1,5)
B$low11 <- as.integer(ifelse(B$sex==1, B$grip_11<28, B$grip_11<18))
B$low13 <- as.integer(ifelse(B$sex==1, B$grip_13<28, B$grip_13<18))
B$w <- ifelse(is.na(B$w_bio), B$w_ind, B$w_bio); B$w[is.na(B$w)] <- median(B$w, na.rm=TRUE)
B$wn <- B$w/mean(B$w, na.rm=TRUE)
L <- subset(B, n_obs_13==6 & n_any_13==0)
L$conf <- as.integer(L$low13==1 & L$low11==1); L$single <- as.integer(L$low13==1)
L$st <- as.integer(L$dead23)
L$tp <- ifelse(L$dead18==1,5, ifelse(L$dead20==1,7,10)); L$tp[is.na(L$tp)] <- 10
cc <- L[complete.cases(L[,c("age13","sex","bmi")]),]
f <- function(term, weighted) {
  m <- if (weighted) coxph(as.formula(paste0("Surv(tp,st) ~ ", term, " + age13 + sex + bmi")), data=cc, weights=wn, cluster=com)
       else coxph(as.formula(paste0("Surv(tp,st) ~ ", term, " + age13 + sex + bmi")), data=cc, cluster=com)
  s <- summary(m)$coefficients
  c(exp(s[1,1]), exp(s[1,1]-1.96*s[1,4]), exp(s[1,1]+1.96*s[1,4]))
}
for (w in c(TRUE, FALSE)) {
  a <- f("conf", w); b <- f("single", w)
  cat(sprintf("%s: conf %.2f (%.2f-%.2f) | single %.2f (%.2f-%.2f) | retained %.0f%%\n",
      ifelse(w,"weighted  ","unweighted"), a[1],a[2],a[3], b[1],b[2],b[3], 100*log(b[1])/log(a[1])))
}
