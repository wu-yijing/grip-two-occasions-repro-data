## Re-run: retained fraction of the log hazard ratio, two designs x two reference frames.
## Matched frame    : two-group models on the full landmark (conf vs rest; single vs rest).
## Never-low frame  : three-level factor model on the full landmark (never low = reference).
## Intervals        : percentile, 1,000 cluster-bootstrap resamples of county-level units.
suppressMessages(library(survival))
DATA <- Sys.getenv("CHARLS_DATA", unset = "data")
OUT  <- Sys.getenv("OUT_DIR", unset = "out")
dir.create(OUT, showWarnings = FALSE)
B <- readRDS(file.path(DATA, "cohort_w.rds"))
cut <- function(g) as.integer(ifelse(B$sex==1, g<28, g<18))
B$low11 <- cut(B$grip_11); B$low13 <- cut(B$grip_13); B$low15 <- cut(B$grip_15)
B$w  <- ifelse(is.na(B$w_bio), B$w_ind, B$w_bio); B$w[is.na(B$w)] <- median(B$w, na.rm=TRUE)
B$wn <- B$w/mean(B$w, na.rm=TRUE)
mkD <- function(idx, lowi, lowl, age, tp) {
  D <- data.frame(sex=B$sex[idx], bmi=B$bmi[idx], age=age[idx], wn=B$wn[idx], com=B$com[idx],
                  dead=B$dead23[idx], tp=tp[idx], lowi=lowi[idx], lowl=lowl[idx])
  D$tp[is.na(D$tp)] <- max(D$tp, na.rm=TRUE)
  D$conf <- as.integer(D$lowi==1 & D$lowl==1); D$single <- as.integer(D$lowl==1)
  D$once <- as.integer(xor(D$lowi==1, D$lowl==1)); D$never <- as.integer(D$lowi==0 & D$lowl==0)
  D$g3 <- factor(ifelse(D$conf==1,"conf", ifelse(D$once==1,"once","never")),
                 levels=c("never","once","conf"))
  D
}
kb <- which(!is.na(B$n_obs_13) & B$n_obs_13==6 & B$n_any_13==0)
kf <- which(!is.na(B$n_obs_15) & B$n_obs_15==6 & B$n_any_15==0 &
            !is.na(B$grip_11) & !is.na(B$grip_13) & !is.na(B$grip_15))
Db <- mkD(kb, B$low11, B$low13, B$age13,     ifelse(B$dead18==1,5, ifelse(B$dead20==1,7,10)))
Df <- mkD(kf, B$low13, B$low15, B$age13 + 2, ifelse(B$dead18==1,3, ifelse(B$dead20==1,5,8)))

est <- function(D) {
  dd <- D[complete.cases(D[, c("age","sex","bmi","tp","dead","wn")]), ]
  m1 <- coxph(Surv(tp,dead) ~ conf + age + sex + bmi, data=dd, weights=wn, cluster=com)
  m2 <- coxph(Surv(tp,dead) ~ single + age + sex + bmi, data=dd, weights=wn, cluster=com)
  m3 <- coxph(Surv(tp,dead) ~ g3 + age + sex + bmi, data=dd, weights=wn, cluster=com)
  b1 <- unname(coef(m1)[1]); b2 <- unname(coef(m2)[1]); b3 <- unname(coef(m3)[1:2])
  c(matched = 100*b2/b1, neverlow = 100*b3[1]/b3[2],
    cm = exp(b1), sm = exp(b2), cn = exp(b3[2]), on = exp(b3[1]))
}
e_b <- est(Db); e_f <- est(Df)
cat(sprintf("backward: conf(m)=%.2f single(m)=%.2f once(nl)=%.2f conf(nl)=%.2f | %.1f%% / %.1f%%\n",
            e_b["cm"], e_b["sm"], e_b["on"], e_b["cn"], e_b["matched"], e_b["neverlow"]))
cat(sprintf("forward : conf(m)=%.2f single(m)=%.2f once(nl)=%.2f conf(nl)=%.2f | %.1f%% / %.1f%%\n",
            e_f["cm"], e_f["sm"], e_f["on"], e_f["cn"], e_f["matched"], e_f["neverlow"]))

R <- as.integer(Sys.getenv("NR","1000")); set.seed(20261214)
boot <- function(D, R) {
  cl <- unique(D$com); res <- matrix(NA_real_, R, 2)
  for (r in seq_len(R)) {
    idx <- unlist(lapply(sample(cl, length(cl), replace=TRUE), function(k) which(D$com==k)),
                  use.names=FALSE)
    v <- try(suppressWarnings(est(D[idx, , drop=FALSE])), silent=TRUE)
    if (!inherits(v,"try-error") && all(is.finite(v[1:2]))) res[r, ] <- v[1:2]
  }
  res
}
t0 <- Sys.time(); bb <- boot(Db, R); bf <- boot(Df, R)
cat("elapsed min:", round(as.numeric(difftime(Sys.time(), t0, units="mins")),2),
    " valid:", sum(!is.na(bb[,1])), "/", sum(!is.na(bf[,1])), "\n")
q <- function(x) as.numeric(round(quantile(x, c(.025,.975), na.rm=TRUE)))
cat("\nRE-RUN INTERVALS (percentile, 1,000 cluster resamples)\n")
cat(sprintf("CHARLS backward: matched %.1f (%d-%d) | never-low %.1f (%d-%d)\n",
            e_b["matched"], q(bb[,1])[1], q(bb[,1])[2], e_b["neverlow"], q(bb[,2])[1], q(bb[,2])[2]))
cat(sprintf("CHARLS forward : matched %.1f (%d-%d) | never-low %.1f (%d-%d)\n",
            e_f["matched"], q(bf[,1])[1], q(bf[,1])[2], e_f["neverlow"], q(bf[,2])[1], q(bf[,2])[2]))
saveRDS(list(bb = bb, bf = bf, e_b = e_b, e_f = e_f, R = R), file.path(OUT, "retained_boot.rds"))
