## generate_synthetic.R
##
## Deterministically generates a synthetic cohort with the SAME structure and
## missingness pattern as the analysed frames, so that every analysis script in
## code/ can be exercised end to end WITHOUT restricted individual-level data.
##
## The generator uses only fixed seeds and published aggregate quantities. It
## reads no individual record and writes no individual record that corresponds
## to a real participant: identifiers are newly generated and all values are
## independently simulated. Nothing here is derived from any real person's data.
##
## Output: data/synthetic/ (created locally; not redistributed).
## Run:    Rscript code/generate_synthetic.R
## =====================================================================

set.seed(20261213)
OUT <- Sys.getenv("SYNTHETIC_DATA", unset = "data/synthetic")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

N_A <- 9102L   # agreement sample
N_L <- 4573L   # backward landmark frame

## ---- helper: simulate a column with a target missing rate ----------------
sim_col <- function(n, miss, gen) {
  x <- gen(n)
  x[runif(n) < miss] <- NA
  x
}

## ---- core covariates ------------------------------------------------------
sex    <- rbinom(N_A, 1, 0.48)                 # 1 = men, 2 = women in frames; recoded below
sex2   <- ifelse(sex == 1, 1L, 2L)
birthy <- round(runif(N_A, 1918, 1976))
bmi    <- sim_col(N_A, 0.01, function(n) round(rnorm(n, 23.5, 3.6), 2))
cesd   <- sim_col(N_A, 0.03, function(n) round(runif(n, 10, 39)))
educ   <- sim_col(N_A, 0.001, function(n) sample(1:10, n, TRUE))
hukou  <- sim_col(N_A, 0.001, function(n) sample(1:4, n, TRUE))
smoke  <- sim_col(N_A, 0.001, function(n) sample(1:2, n, TRUE))

## ---- grip with sex-specific thresholds and realistic missingness ---------
grip11 <- sim_col(N_A, 0.00, function(n) round(pmax(0.2, rnorm(n, ifelse(sex2 == 1, 32, 26), 9)), 2))
grip13 <- sim_col(N_A, 0.00, function(n) round(pmax(0.2, grip11 + rnorm(N_A, -0.6, 5)), 2))
grip15 <- sim_col(N_A, 0.093, function(n) round(pmax(0.2, grip13 + rnorm(N_A, -0.4, 5)), 2))
ntrial11 <- sample(1:4, N_A, TRUE)
ntrial13 <- sample(1:4, N_A, TRUE)
ntrial15 <- sample(1:4, N_A, TRUE)

low11 <- as.integer(ifelse(sex2 == 1, grip11 < 28, grip11 < 18))
low13 <- as.integer(ifelse(sex2 == 1, grip13 < 28, grip13 < 18))

## ---- outcomes with the observed missingness pattern -----------------------
dead18 <- sim_col(N_A, 0.042, function(n) rbinom(n, 1, 0.09))
dis18  <- sim_col(N_A, 0.276, function(n) rbinom(n, 1, 0.12))
w_ind  <- round(runif(N_A, 9000, 3.0e6), 1)
w_bio  <- round(runif(N_A, 9000, 3.0e6), 1)
wn <- w_ind / mean(w_ind, na.rm = TRUE)
com <- sprintf("C%04d", sample(1:150, N_A, TRUE))

A <- data.frame(
  key = sprintf("SYN-A-%05d", seq_len(N_A)),
  birthy, sex = sex2, educ, hukou, cesd, smoke, bmi,
  grip_11 = grip11, grip_13 = grip13, grip_15 = grip15,
  ntrial_11 = ntrial11, ntrial_13 = ntrial13, ntrial_15 = ntrial15,
  low11, low13, dead18, dis18, w_ind, w_bio, wn, com,
  stringsAsFactors = FALSE
)

## ---- backward landmark frame L (subset with derived case definition) -----
idx <- sample(seq_len(N_A), N_L)
L <- A[idx, ]
L$key <- sprintf("SYN-L-%05d", seq_len(N_L))
L$single <- L$low13
L$def <- factor(
  ifelse(L$low13 == 1 & L$low11 == 1, "confirmed",
  ifelse(L$low13 == 1,               "unconfirmed",
  ifelse(L$low11 == 1,               "remitted", "never"))),
  levels = c("never", "remitted", "unconfirmed", "confirmed"))

## ---- write ----------------------------------------------------------------
saveRDS(A, file.path(OUT, "final_frames_A_synthetic.rds"))
saveRDS(L, file.path(OUT, "final_frames_L_synthetic.rds"))
write.csv(A, file.path(OUT, "frames_A_synthetic.csv"), row.names = FALSE, na = "")
write.csv(L, file.path(OUT, "frames_L_synthetic.csv"), row.names = FALSE, na = "")
cat("Wrote synthetic frames to", OUT, "\n")
cat("A:", nrow(A), "rows;", ncol(A), "columns\n")
cat("L:", nrow(L), "rows;", ncol(L), "columns\n")
cat("def:", paste(names(table(L$def)), table(L$def), sep = "=", collapse = " "), "\n")
