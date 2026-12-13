## =====================================================================
## s9_bounded_correction.R
##
## Reproduces Supplementary Table S8 (implied true prevalence of confirmed
## low grip under assumed operating characteristics), documents why the
## hazard-ratio correction is NOT identified, and reproduces the E-value
## inputs of Supplementary Table S13.
##
## Inputs are published quantities only; no microdata are used:
##   p_obs  = 0.031  weighted prevalence of confirmed low grip (Table 2)
##   R0     = 0.086  weighted ten-year mortality among participants never
##                   low (Table 3, Panel A), i.e. the reference risk
##   R_case = 0.422  weighted ten-year mortality in the confirmed group
##                   (Table 3, Panel A)
##   HR_obs = 1.94   confirmed vs never-low, complete cases, weighted
##                   (Table 3, Panel B)
##   HR_lo  = 1.30   its lower confidence limit
##
## Run: Rscript s9_bounded_correction.R
## =====================================================================

p_obs  <- 0.031
R0     <- 0.086
R_case <- 0.422
HR_obs <- 1.94
HR_lo  <- 1.30
S0     <- 1 - R0          # reference survival at ten years

se_grid <- c(0.98, 0.94, 0.90, 0.85)
sp_grid <- c(0.995, 0.990, 0.980)

## ---- 1. implied true prevalence (identified) --------------------------
prev <- function(se, sp, p = p_obs) (p - (1 - sp)) / (se - (1 - sp))

cat("Table S8 -- implied true prevalence of confirmed low grip\n")
cat(sprintf("%-6s %-8s %-12s\n", "sens", "spec", "true prev"))
for (se in se_grid) for (sp in sp_grid)
  cat(sprintf("%-6.2f %-8.3f %-12.1f%%\n", se, sp, 100 * prev(se, sp)))

## ---- 2. the hazard-ratio correction is not identified -----------------
## Two implementations of the same matrix method, both defensible, differ
## by up to a factor of 1.8 on these cells.

## (a) Reference risk held at its observed value; only the contrast is
##     translated. Treats the hazard ratio as a risk ratio and mixes the
##     two groups without renormalising.
corr_a <- function(se, sp, rr = HR_obs, r0 = R0) {
  b <- 1 - sp
  rr + (1 - sp) / (r0 * (se + sp - 1)) * (rr - 1)
}

## (b) Case-group risk matched directly, with the reference risk fixed and
##     the misclassified groups renormalised to their observed sizes.
corr_b <- function(se, sp) {
  p  <- prev(se, sp)
  A  <- se * p;                 B  <- (1 - sp) * (1 - p)
  A2 <- (1 - se) * p;           B2 <- sp * (1 - p)
  r1 <- (HR_obs * (A2 * R0 + B2 * R0) * (A + B) / (A2 + B2) - B * R0) / A
  r1 / R0
}

cat("\nCorrected hazard ratio under two implementations\n")
cat(sprintf("%-6s %-8s %-10s %-10s\n", "sens", "spec", "(a)", "(b)"))
for (se in se_grid) for (sp in sp_grid)
  cat(sprintf("%-6.2f %-8.3f %-10.2f %-10.2f\n", se, sp, corr_a(se, sp), corr_b(se, sp)))
cat("\nrange (a):", sprintf("%.2f-%.2f", min(sapply(se_grid, function(s) min(sapply(sp_grid, function(p) corr_a(s, p))))),
                                 max(sapply(se_grid, function(s) max(sapply(sp_grid, function(p) corr_a(s, p)))))), "\n")
cat("range (b):", sprintf("%.2f-%.2f", min(sapply(se_grid, function(s) min(sapply(sp_grid, function(p) corr_b(s, p))))),
                                 max(sapply(se_grid, function(s) max(sapply(sp_grid, function(p) corr_b(s, p)))))), "\n")
cat("=> the spread is too wide to be reported as a bound, which is why Table S8\n   reports the identified prevalence only.\n")

## ---- 3. E-value (Supplementary Table S13) -----------------------------
evalue <- function(rr) rr + sqrt(rr * (rr - 1))
rr_from_hr <- function(hr, s0) (1 - s0^hr) / (1 - s0)

rr_pt <- rr_from_hr(1.93, S0)   # 1.93: confirmed vs never-low, four-level, Table 3 Panel C
rr_lo <- rr_from_hr(HR_lo, S0)
cat("\nE-value inputs (S0 =", S0, ")\n")
cat(sprintf("point estimate : HR 1.93 -> RR %.3f -> E %.2f\n", rr_pt, evalue(rr_pt)))
cat(sprintf("lower limit    : HR %.2f -> RR %.3f -> E %.2f\n", HR_lo, rr_lo, evalue(rr_lo)))
cat(sprintf("HR taken as RR : E %.2f and %.2f (%.0f%% higher)\n",
            evalue(1.93), evalue(HR_lo), 100 * (evalue(1.93) / evalue(rr_pt) - 1)))
