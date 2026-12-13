## =====================================================================
## HRS addendum: agreement indices and prevalence reconciliation
## Closes review item M6 (HRS kappa/PA/NA never reported) and tests the
## M8 anomaly (473/6,482 = 7.3% at 2010 vs 15.5-16.9% at the landmark).
##
## Reuses the variable derivations of HRS_replication_v2.R verbatim
## (2010 -> 2014, four-trial maximum, <28/<18 kg, tracker sex/age).
## Prints ONLY aggregate quantities. No microdata leaves this machine.
## =====================================================================

suppressMessages({library(haven); library(dplyr)})

DATA <- Sys.getenv("HRS_DATA", unset = "data/hrs")
Y_A <- 2010; PRE_A <- "M"; MOD_A <- "H10I_R"
Y_B <- 2014; PRE_B <- "O"; MOD_BI <- "H14I_R"; MOD_BG <- "H14G_R"

norm_hhid <- function(x) { x <- trimws(as.character(x))
  ifelse(grepl("^[0-9]+$", x), sprintf("%06d", as.integer(x)), x) }
norm_pn <- function(x) { x <- trimws(as.character(x))
  ifelse(grepl("^[0-9]+$", x), sprintf("%03d", as.integer(x)), x) }

read_fwf_vars <- function(stem, vars) {
  da <- file.path(DATA, paste0(stem, ".da")); dct <- file.path(DATA, paste0(stem, ".dct"))
  ln <- readLines(dct, warn = FALSE)
  m <- regmatches(ln, regexec("_column\\(([0-9]+)\\)\\s+(\\w+)\\s+(\\w+)\\s+%([0-9]+)", ln))
  m <- m[vapply(m, length, 0L) == 5L]
  start <- as.integer(vapply(m, `[`, "", 2)); type <- vapply(m, `[`, "", 3)
  name <- vapply(m, `[`, "", 4); width <- as.integer(vapply(m, `[`, "", 5))
  k <- match(vars, name)
  if (anyNA(k)) stop("not in dictionary: ", paste(vars[is.na(k)], collapse = ", "))
  dat <- readLines(da, warn = FALSE)
  out <- lapply(seq_along(vars), function(i) {
    j <- k[i]; v <- trimws(substr(dat, start[j], start[j] + width[j] - 1))
    if (startsWith(type[j], "str")) v else suppressWarnings(as.numeric(v))
  })
  names(out) <- vars
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  out$HHID <- norm_hhid(out$HHID); out$PN <- norm_pn(out$PN)
  out
}

rd_dta <- function(stem, vars = NULL) {
  p <- file.path(DATA, paste0(stem, ".dta"))
  d <- as.data.frame(haven::read_dta(p)); names(d) <- toupper(names(d))
  if (!is.null(vars)) { vars <- toupper(vars); d <- d[, intersect(vars, names(d))] }
  d$HHID <- norm_hhid(d$HHID); d$PN <- norm_pn(d$PN); d
}

clean_grip <- function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x[x %in% c(0, 93, 98, 99, 993, 998, 999) | x > 80 | x < 1] <- NA
  x
}
max4 <- function(d, cols) apply(d[, cols], 1, function(z)
  if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE))

## ---- grip, both waves --------------------------------------------------
ga <- read_fwf_vars(MOD_A, c("HHID","PN", paste0(PRE_A,"I816"), paste0(PRE_A,"I851"),
                             paste0(PRE_A,"I852"), paste0(PRE_A,"I853")))
gb <- read_fwf_vars(MOD_BI, c("HHID","PN", paste0(PRE_B,"I816"), paste0(PRE_B,"I851"),
                              paste0(PRE_B,"I852"), paste0(PRE_B,"I853")))
ca <- paste0(PRE_A, c("I816","I851","I852","I853")); cb <- paste0(PRE_B, c("I816","I851","I852","I853"))
for (v in ca) ga[[v]] <- clean_grip(ga[[v]])
for (v in cb) gb[[v]] <- clean_grip(gb[[v]])
ga$gripA <- max4(ga, ca); gb$gripB <- max4(gb, cb)
ga <- ga[, c("HHID","PN","gripA")]; gb <- gb[, c("HHID","PN","gripB")]

## ---- ADL at 2014 (to form the same landmark as the manuscript) ---------
adl <- read_fwf_vars(MOD_BG, c("HHID","PN", paste0(PRE_B,"G014"), paste0(PRE_B,"G021"),
                               paste0(PRE_B,"G023"), paste0(PRE_B,"G025"), paste0(PRE_B,"G030")))
items <- paste0(PRE_B, c("G014","G021","G023","G025","G030"))
for (v in items) { x <- adl[[v]]; x[x %in% c(7,8,9)] <- NA; adl[[v]] <- x }
adl$n_obs <- rowSums(!is.na(adl[, items]))
adl$n_dis <- rowSums(adl[, items] == 1 | adl[, items] == 6, na.rm = TRUE)
adl$disab <- ifelse(adl$n_obs < 5, NA, as.integer(adl$n_dis > 0))
adl <- adl[, c("HHID","PN","disab","n_obs")]

## ---- tracker (sex, age) ------------------------------------------------
tr <- rd_dta("trk2022tr_r", c("HHID","PN","SEX","BIRTHYR","MAGE","OAGE"))
for (v in setdiff(names(tr), c("HHID","PN"))) tr[[v]] <- suppressWarnings(as.numeric(as.character(tr[[v]])))
tr$ageA <- ifelse(!is.na(tr$MAGE), tr$MAGE, Y_A - tr$BIRTHYR)
tr$ageB <- ifelse(!is.na(tr$OAGE), tr$OAGE, Y_B - tr$BIRTHYR)

## ---- weights -----------------------------------------------------------
w <- rd_dta("wgts2022tr_r", c("HHID","PN","MPMWGTR","OPMWGTR"))
for (v in c("MPMWGTR","OPMWGTR")) w[[v]] <- suppressWarnings(as.numeric(as.character(w[[v]])))

d <- Reduce(function(a, b) merge(a, b, by = c("HHID","PN"), all = FALSE),
            list(tr, ga, gb, adl, w))
d <- d[!is.na(d$SEX) & !is.na(d$ageA) & !is.na(d$ageB), ]

cutA <- ifelse(d$SEX == 1, 28, 18)
d$lowA <- as.integer(d$gripA < cutA)
d$lowB <- as.integer(d$gripB < cutA)
A <- d[!is.na(d$gripA) & !is.na(d$gripB), ]
cat(sprintf("== agreement sample (two valid readings) n = %d\n", nrow(A)))

## ---- 2x2 and agreement indices ----------------------------------------
a <- sum(A$lowA == 1 & A$lowB == 1); b <- sum(A$lowA == 1 & A$lowB == 0)
cc <- sum(A$lowA == 0 & A$lowB == 1); dd <- sum(A$lowA == 0 & A$lowB == 0)
n <- a + b + cc + dd
po <- (a + dd) / n
pe <- ((a + b) * (a + cc) + (cc + dd) * (b + dd)) / n^2
kappa <- (po - pe) / (1 - pe)
pabak <- 2 * po - 1
pa <- 2 * a / (2 * a + b + cc)
na <- 2 * dd / (2 * dd + b + cc)
pi_idx <- abs(a - dd) / n
bi_idx <- abs(b - cc) / n
cat(sprintf("2x2: both low %d | 2010 only %d | 2014 only %d | neither %d\n", a, b, cc, dd))
cat(sprintf("reproduction %.1f%% (%d/%d) | incidence %.1f%%\n", 100 * a / (a + b), a, a + b, 100 * cc / (cc + dd)))
cat(sprintf("observed agreement %.1f%% | kappa %.3f | PABAK %.3f\n", 100 * po, kappa, pabak))
cat(sprintf("positive agreement %.1f%% | negative agreement %.1f%% | difference %.1f pp\n",
            100 * pa, 100 * na, 100 * (na - pa)))
cat(sprintf("prevalence index %.3f | bias index %.3f\n", pi_idx, bi_idx))

## ---- prevalence: reconcile 473/6,482 with the landmark figure ----------
L <- A[!is.na(A$disab) & A$disab == 0, ]
cat(sprintf("\n== landmark (ADL-free, all five items) n = %d | deaths-free subset not applied here\n", nrow(L)))
cat(sprintf("low at 2010 among ALL pairs : %d / %d = %.1f%%\n", sum(A$lowA), nrow(A), 100 * mean(A$lowA)))
cat(sprintf("low at 2014 among ALL pairs : %d / %d = %.1f%%\n", sum(A$lowB), nrow(A), 100 * mean(A$lowB)))
cat(sprintf("low at 2010 among LANDMARK  : %d / %d = %.1f%%\n", sum(L$lowA), nrow(L), 100 * mean(L$lowA)))
cat(sprintf("low at 2014 among LANDMARK  : %d / %d = %.1f%%\n", sum(L$lowB), nrow(L), 100 * mean(L$lowB)))
cat(sprintf("mean age 2014: all pairs %.1f | landmark %.1f | difference %.1f y\n",
            mean(A$ageB, na.rm = TRUE), mean(L$ageB, na.rm = TRUE),
            mean(L$ageB, na.rm = TRUE) - mean(A$ageB, na.rm = TRUE)))
cat(sprintf("mean age 2010: all pairs %.1f | landmark %.1f\n",
            mean(A$ageA, na.rm = TRUE), mean(L$ageA, na.rm = TRUE)))

## ---- what the 2025 age-specific thresholds do in HRS -------------------
A$cut25 <- ifelse(A$ageA >= 50 & A$ageA < 65,
                  ifelse(A$SEX == 1, 34, 20),
                  ifelse(A$SEX == 1, 28, 18))
A$lowA25 <- as.integer(A$gripA < A$cut25)
A$cut25b <- ifelse(A$ageB >= 50 & A$ageB < 65,
                   ifelse(A$SEX == 1, 34, 20),
                   ifelse(A$SEX == 1, 28, 18))
A$lowB25 <- as.integer(A$gripB < A$cut25b)
cat("\n== 2025 age-specific cut-offs (50-64: <34/<20; >=65: <28/<18), same pairs\n")
cat(sprintf("single occasion %.1f%% | confirmed %.1f%% | inflation %.2f | confirmation rate %.1f%%\n",
            100 * mean(A$lowB25), 100 * mean(A$lowA25 == 1 & A$lowB25 == 1),
            mean(A$lowB25) / mean(A$lowA25 == 1 & A$lowB25 == 1),
            100 * mean(A$lowA25[A$lowB25 == 1] == 1)))
cat(sprintf("2019 cut-offs for comparison: single %.1f%% | confirmed %.1f%% | inflation %.2f | rate %.1f%%\n",
            100 * mean(A$lowB), 100 * mean(A$lowA == 1 & A$lowB == 1),
            mean(A$lowB) / mean(A$lowA == 1 & A$lowB == 1),
            100 * mean(A$lowA[A$lowB == 1] == 1)))

## ---- weighted versions of the prevalence statements -------------------
wm <- function(x, w) sum(w * x, na.rm = TRUE) / sum(w[!is.na(x)])
A$w14 <- ifelse(is.na(A$OPMWGTR) | A$OPMWGTR <= 0, median(A$OPMWGTR[A$OPMWGTR > 0], na.rm = TRUE), A$OPMWGTR)
A$w14n <- A$w14 / mean(A$w14, na.rm = TRUE)
cat(sprintf("weighted: 2010 all pairs %.1f%% | 2014 all pairs %.1f%%\n",
            100 * wm(A$lowA, A$w14n), 100 * wm(A$lowB, A$w14n)))
LM <- A[!is.na(A$disab) & A$disab == 0, ]
cat(sprintf("weighted: 2010 landmark %.1f%% | 2014 landmark %.1f%% (n=%d)\n",
            100 * wm(LM$lowA, LM$w14n), 100 * wm(LM$lowB, LM$w14n), nrow(LM)))

## ---- same 2025 comparison inside the landmark -------------------------
L2 <- A[!is.na(A$disab) & A$disab == 0 & A$ageB >= 50, ]
cat(sprintf("\nlandmark >=50, 2025 cut-offs, weighted: n=%d | single %.1f%% | confirmed %.1f%% | inflation %.2f | rate %.1f%%\n",
            nrow(L2), 100 * wm(L2$lowB25, L2$w14n), 100 * wm(as.integer(L2$lowA25 == 1 & L2$lowB25 == 1), L2$w14n),
            wm(L2$lowB25, L2$w14n) / wm(as.integer(L2$lowA25 == 1 & L2$lowB25 == 1), L2$w14n),
            100 * wm(as.integer(L2$lowA25[L2$lowB25 == 1] == 1), L2$w14n[L2$lowB25 == 1])))
cat(sprintf("landmark >=50, 2019 cut-offs, weighted: n=%d | single %.1f%% | confirmed %.1f%% | inflation %.2f | rate %.1f%%\n",
            nrow(L2), 100 * wm(L2$lowB, L2$w14n), 100 * wm(as.integer(L2$lowA == 1 & L2$lowB == 1), L2$w14n),
            wm(L2$lowB, L2$w14n) / wm(as.integer(L2$lowA == 1 & L2$lowB == 1), L2$w14n),
            100 * wm(as.integer(L2$lowA[L2$lowB == 1] == 1), L2$w14n[L2$lowB == 1])))
cat(sprintf("\nlandmark >=50, unweighted: 2025 single %.1f%% confirmed %.1f%% infl %.2f rate %.1f%%\n",
            100 * mean(L2$lowB25), 100 * mean(L2$lowA25 == 1 & L2$lowB25 == 1),
            mean(L2$lowB25) / mean(L2$lowA25 == 1 & L2$lowB25 == 1),
            100 * mean(L2$lowA25[L2$lowB25 == 1] == 1)))
cat("\nDONE\n")
