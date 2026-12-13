## M3 residual: settle 244 vs 243 and 3,311 vs 3,951 for the disability analysis.
## Uses final_frames.rds (A = 9,102 agreement sample, L = 4,573 backward landmark).
## Prints aggregates only.
CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")

x <- readRDS(file.path(CHARLS_DATA, "final_frames.rds"))
A <- x$A; L <- x$L

cat("=== BACKWARD landmark (2013) ===\n")
cat("n landmark:", nrow(L), "\n")
cat("n_obs_18 == 0 :", sum(L$n_obs_18 == 0, na.rm = TRUE), "\n")
cat("  of which died before 2018:", sum(L$n_obs_18 == 0 & L$dead18 == 1, na.rm = TRUE), "\n")
cat("dis18 observed:", sum(!is.na(L$dis18)), " events:", sum(L$dis18 == 1, na.rm = TRUE), "\n")
cat("dis18 observed & bmi observed: n =", sum(!is.na(L$dis18) & !is.na(L$bmi)),
    " events =", sum(L$dis18 == 1 & !is.na(L$bmi), na.rm = TRUE), "\n")

## candidate definitions
cat("\n-- candidates (backward) --\n")
c <- list(
  "outcome observed"        = !is.na(L$dis18),
  "outcome + bmi observed"  = !is.na(L$dis18) & !is.na(L$bmi),
  "n_obs_18 > 0"            = L$n_obs_18 > 0,
  "n_obs_18 > 0 & bmi"      = L$n_obs_18 > 0 & !is.na(L$bmi)
)
for (nm in names(c)) {
  s <- c[[nm]]
  cat(sprintf("  %-24s n = %4d  events = %3d\n", nm, sum(s, na.rm = TRUE),
              sum(L$dis18[s] == 1, na.rm = TRUE)))
}

## the 693: interviewed in 2018 but no ADL item
cat("\n693 check: n_obs_18 == 0 & died18 == 0 :", sum(L$n_obs_18 == 0 & L$dead18 == 0, na.rm = TRUE), "\n")
cat("           n_obs_18 == 0 & died18 == 1 :", sum(L$n_obs_18 == 0 & L$dead18 == 1, na.rm = TRUE), "\n")

## what 3,951 could be
cat("\n4,573 - 3,951 =", 4573 - 3951, "\n")
cat("4,573 - 569 - 693 =", 4573 - 569 - 693, "\n")
cat("4,573 - 622 =", 4573 - 622, "\n")

cat("\n=== FORWARD landmark (2015) ===\n")
F <- A[A$n_obs_15 == 6 & A$n_any_15 == 0, ]
cat("n forward landmark:", nrow(F), "\n")
cat("dis18 observed:", sum(!is.na(F$dis18)), " events:", sum(F$dis18 == 1, na.rm = TRUE), "\n")
cat("dis18 & bmi observed: n =", sum(!is.na(F$dis18) & !is.na(F$bmi)),
    " events =", sum(F$dis18 == 1 & !is.na(F$bmi), na.rm = TRUE), "\n")
cat("n_obs_18 == 0:", sum(F$n_obs_18 == 0, na.rm = TRUE),
    " (died before 2018:", sum(F$n_obs_18 == 0 & F$dead18 == 1, na.rm = TRUE), ")\n")
