## =====================================================================
## HRS replication of the CHARLS case-definition analysis (v2)
## Design change: HRS assigns the enhanced face-to-face (physical measures)
## subsample in alternating waves, so an individual is measured every FOUR
## years, not every two. 2010 and 2012 grip subsamples do not overlap at all
## (verified: 8,501 vs 7,995, intersection 0). The replication therefore uses
## 2010 -> 2014 and tests STRUCTURE (low reproduction, distance gradient,
## confirmation -> higher risk), not the two-year LEVEL.
##
## Run locally. Prints ONLY aggregate results. No microdata leaves the machine.
## HRS AI policy: code may be written with an LLM; microdata must not be
## uploaded to any LLM.
##
## File format: core *.da files are fixed-width ASCII + *.dct dictionaries.
##
## Deposit note: copied from the local analysis project on 2026-12-11.
## The ONLY change is the output path (now relative). No logic was altered.
## =====================================================================

suppressMessages({library(haven); library(survival); library(dplyr)})

DATA <- Sys.getenv("HRS_DATA", unset = "data/hrs")
OUT  <- "hrs_replication_results.csv"   # Relative placeholder; the original pointed at a local project directory. Set HRS_DATA locally.

## wave pair and variable prefixes (HRS: M = 2010, N = 2012, O = 2014)
Y_A <- 2010; PRE_A <- "M"; MOD_A  <- "H10I_R"
Y_B <- 2014; PRE_B <- "O"; MOD_BI <- "H14I_R"; MOD_BG <- "H14G_R"
FOLLOW_END <- 2022

norm_hhid <- function(x) { x <- trimws(as.character(x))
  ifelse(grepl("^[0-9]+$", x), sprintf("%06d", as.integer(x)), x) }
norm_pn <- function(x) { x <- trimws(as.character(x))
  ifelse(grepl("^[0-9]+$", x), sprintf("%03d", as.integer(x)), x) }

read_fwf_vars <- function(stem, vars) {
  da <- file.path(DATA, paste0(stem, ".da")); dct <- file.path(DATA, paste0(stem, ".dct"))
  if (!file.exists(da)) stop("missing data file: ", da)
  if (!file.exists(dct)) stop("missing dictionary: ", dct)
  ln <- readLines(dct, warn = FALSE)
  m <- regmatches(ln, regexec("_column\\(([0-9]+)\\)\\s+(\\w+)\\s+(\\w+)\\s+%([0-9]+)", ln))
  m <- m[vapply(m, length, 0L) == 5L]
  start <- as.integer(vapply(m, `[`, "", 2)); type <- vapply(m, `[`, "", 3)
  name <- vapply(m, `[`, "", 4); width <- as.integer(vapply(m, `[`, "", 5))
  k <- match(vars, name)
  if (anyNA(k)) {
    hint <- name[grepl("I8", name)]
    stop("not in dictionary: ", paste(vars[is.na(k)], collapse = ", "),
         "\n  candidates containing 'I8': ", paste(hint, collapse = ", "))
  }
  dat <- readLines(da, warn = FALSE)
  cat(sprintf("  [%s] %d records\n", basename(da), length(dat)))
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
  cand <- file.path(DATA, paste0(stem, c(".dta", ".da")))
  p <- cand[file.exists(cand)][1]
  if (is.na(p)) stop("file not found: ", paste(cand, collapse = " | "))
  d <- as.data.frame(haven::read_dta(p)); names(d) <- toupper(names(d))
  if (!is.null(vars)) {
    vars <- toupper(vars); miss <- setdiff(vars, names(d))
    if (length(miss)) stop("not in ", basename(p), ": ", paste(miss, collapse = ", "))
    d <- d[, vars]
  }
  d$HHID <- norm_hhid(d$HHID); d$PN <- norm_pn(d$PN); d
}

clean_grip <- function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x[x %in% c(0, 93, 98, 99, 993, 998, 999) | x > 80 | x < 1] <- NA
  x
}
max4 <- function(d, cols) apply(d[, cols], 1, function(z)
  if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE))

## ---- grip --------------------------------------------------------------
ga <- read_fwf_vars(MOD_A, c("HHID","PN", paste0(PRE_A,"I816"), paste0(PRE_A,"I851"),
                             paste0(PRE_A,"I852"), paste0(PRE_A,"I853")))
gb <- read_fwf_vars(MOD_BI, c("HHID","PN", paste0(PRE_B,"I816"), paste0(PRE_B,"I851"),
                              paste0(PRE_B,"I852"), paste0(PRE_B,"I853")))
ca <- paste0(PRE_A, c("I816","I851","I852","I853")); cb <- paste0(PRE_B, c("I816","I851","I852","I853"))
for (v in ca) ga[[v]] <- clean_grip(ga[[v]])
for (v in cb) gb[[v]] <- clean_grip(gb[[v]])
ga$gripA <- max4(ga, ca); gb$gripB <- max4(gb, cb)
ga <- ga[, c("HHID","PN","gripA")]; gb <- gb[, c("HHID","PN","gripB")]
cat(sprintf("  grip non-missing: %d (%d) / %d (%d)\n",
            sum(!is.na(ga$gripA)), Y_A, sum(!is.na(gb$gripB)), Y_B))

## ---- ADL at the later wave --------------------------------------------
adl <- read_fwf_vars(MOD_BG, c("HHID","PN", paste0(PRE_B,"G014"), paste0(PRE_B,"G021"),
                               paste0(PRE_B,"G023"), paste0(PRE_B,"G025"), paste0(PRE_B,"G030")))
items <- paste0(PRE_B, c("G014","G021","G023","G025","G030"))
for (v in items) { x <- adl[[v]]; x[x %in% c(7,8,9)] <- NA; adl[[v]] <- x }
adl$n_obs <- rowSums(!is.na(adl[, items]))
adl$n_dis <- rowSums(adl[, items] == 1 | adl[, items] == 6, na.rm = TRUE)
adl$disab <- ifelse(adl$n_obs < 5, NA, as.integer(adl$n_dis > 0))
adl <- adl[, c("HHID","PN","disab")]

## ---- tracker and weights ----------------------------------------------
tr <- rd_dta("trk2022tr_r", c("HHID","PN","SEX","BIRTHYR","MAGE","OAGE",
                              "EXDEATHYR","NYEAR","LASTALIVEYR"))
for (v in setdiff(names(tr), c("HHID","PN"))) tr[[v]] <- suppressWarnings(as.numeric(as.character(tr[[v]])))
tr$death_yr <- pmin(tr$EXDEATHYR, tr$NYEAR, na.rm = TRUE)
tr$death_yr[is.infinite(tr$death_yr)] <- NA
tr$ageA <- ifelse(!is.na(tr$MAGE), tr$MAGE, Y_A - tr$BIRTHYR)
tr$ageB <- ifelse(!is.na(tr$OAGE), tr$OAGE, Y_B - tr$BIRTHYR)

w <- rd_dta("wgts2022tr_r", c("HHID","PN","MPMWGTR","OPMWGTR","SECU"))
w$MPMWGTR <- suppressWarnings(as.numeric(as.character(w$MPMWGTR)))

d <- Reduce(function(a, b) merge(a, b, by = c("HHID","PN"), all = FALSE),
            list(tr, ga, gb, adl, w))
cat("merged:", nrow(d), " grip both:",
    sum(!is.na(d$gripA) & !is.na(d$gripB)), "\n")
d <- d[!is.na(d$SEX) & !is.na(d$ageA) & !is.na(d$ageB), ]
d$lowA <- as.integer(ifelse(d$SEX == 1, d$gripA < 28, d$gripA < 18))
d$lowB <- as.integer(ifelse(d$SEX == 1, d$gripB < 28, d$gripB < 18))
A <- d[!is.na(d$gripA) & !is.na(d$gripB), ]
cat("analytic sample (two readings):", nrow(A), "\n")

## ---- reproduction -------------------------------------------------------
wm <- function(x, w) sum(w * x, na.rm = TRUE) / sum(w[!is.na(x)])
A$w <- A$MPMWGTR
A$w[is.na(A$w) | A$w <= 0] <- median(A$w[A$w > 0], na.rm = TRUE)
cat("  2010 weights: non-positive or missing replaced =",
    sum(is.na(A$MPMWGTR) | A$MPMWGTR <= 0), "\n")
A$wn <- A$w / mean(A$w, na.rm = TRUE)
cat(sprintf("low %d: %d (%.1f%%); low %d: %d (%.1f%%)\n", Y_A, sum(A$lowA), 100*mean(A$lowA),
            Y_B, sum(A$lowB), 100*mean(A$lowB)))
cat(sprintf("reproduction over %d years: %.1f%% unweighted, %.1f%% weighted\n",
            Y_B - Y_A, 100*mean(A$lowB[A$lowA == 1]), 100*wm(A$lowB[A$lowA == 1], A$wn[A$lowA == 1])))
tb <- table(factor(A$lowA, 0:1), factor(A$lowB, 0:1))
cat("2x2: a=", tb[2,2], " b=", tb[2,1], " c=", tb[1,2], " d=", tb[1,1], "\n")
pos <- 2*tb[2,2]/(2*tb[2,2] + tb[2,1] + tb[1,2])
neg <- 2*tb[1,1]/(2*tb[1,1] + tb[2,1] + tb[1,2])
cat(sprintf("positive agreement %.1f%%; negative agreement %.1f%%\n", 100*pos, 100*neg))
cat(sprintf("grip mean (SD): %.1f (%.1f) -> %.1f (%.1f)\n",
            mean(A$gripA), sd(A$gripA), mean(A$gripB), sd(A$gripB)))

## ---- distance gradient --------------------------------------------------
A$dist <- A$gripA - ifelse(A$SEX == 1, 28, 18)
A$band <- cut(A$dist, c(-Inf,-12,-6,-3,0), right = FALSE,
              labels = c(">12 below","12-6 below","6-3 below","<3 below"))
cat("\nreproduction by distance band:\n")
print(as.data.frame(A[A$lowA == 1 & !is.na(A$band), ] %>% group_by(band) %>%
  summarise(n = n(), repro = round(100*mean(lowB), 1), .groups = "drop")))

## ---- case definition and mortality -------------------------------------
L <- A[!is.na(A$disab) & A$disab == 0, ]
L$def <- factor(ifelse(L$lowB == 1 & L$lowA == 1, "confirmed",
                ifelse(L$lowB == 1, "unconfirmed",
                ifelse(L$lowA == 1, "remitted", "never"))),
                levels = c("never","remitted","unconfirmed","confirmed"))
L$single <- as.integer(L$lowB == 1)
L$dead <- as.integer(!is.na(L$death_yr))
L$t <- ifelse(L$dead == 1, L$death_yr - Y_B, FOLLOW_END - Y_B)
L$t <- pmin(pmax(L$t, 0.5), FOLLOW_END - Y_B)
cat("\nlandmark (ADL-free at", Y_B, "):", nrow(L), " deaths:", sum(L$dead), "\n")
print(table(L$def))
cat(sprintf("single-occasion %.1f%%; confirmed %.1f%%; confirmation rate %.1f%%\n",
            100*mean(L$single), 100*mean(L$def == "confirmed"),
            100*mean(L$def[L$single == 1] == "confirmed")))
L$w <- L$OPMWGTR
L$w[is.na(L$w) | L$w <= 0] <- median(L$w[L$w > 0], na.rm = TRUE)
cat("  2014 weights: non-positive or missing replaced =",
    sum(is.na(L$OPMWGTR) | L$OPMWGTR <= 0), "\n")
L$wn <- L$w / mean(L$w, na.rm = TRUE); L$SECU <- as.factor(L$SECU)
cat("\nmortality by group (weighted / unweighted):\n")
for (g in levels(L$def)) { s <- L[L$def == g, ]
  cat(sprintf("  %-12s n=%4d  %.1f%% / %.1f%%\n", g, nrow(s),
              100*wm(s$dead, s$wn), 100*mean(s$dead))) }

cat("\nCox models (weighted, clustered by SECU); SECU levels =",
    length(unique(L$SECU)), "\n")
rr <- wm(L$dead[L$def == "confirmed"], L$wn[L$def == "confirmed"]) /
      wm(L$dead[L$def == "never"], L$wn[L$def == "never"])
cat(sprintf("  crude weighted risk ratio (confirmed vs never): %.2f\n", rr))
for (lab in c("age-sex","age-sex+grip")) {
  rhs <- switch(lab, "age-sex" = "def + ageB + factor(SEX)",
                "age-sex+grip" = "def + ageB + factor(SEX) + I(gripB/5)")
  m <- coxph(as.formula(paste0("Surv(t, dead) ~ ", rhs)), data = L, weights = wn, cluster = SECU)
  s <- summary(m)$conf.int
  cat(sprintf("  %-14s confirmed %.2f (%.2f-%.2f)  unconfirmed %.2f  remitted %.2f  n=%d ev=%d\n",
              lab, s["defconfirmed",1], s["defconfirmed",3], s["defconfirmed",4],
              s["defunconfirmed",1], s["defremitted",1], m$n, m$nevent))
}

out <- data.frame(
  item = c("wave_pair","n_two_readings","low_A","low_B","reproduction_unweighted","reproduction_weighted",
           "landmark_n","landmark_deaths","prevalence_single","prevalence_confirmed","confirmation_rate",
           "mortality_never","mortality_remitted","mortality_unconfirmed","mortality_confirmed"),
  value = c(paste0(Y_A,"-",Y_B), nrow(A), sum(A$lowA), sum(A$lowB),
            round(100*mean(A$lowB[A$lowA == 1]), 2),
            round(100*wm(A$lowB[A$lowA == 1], A$wn[A$lowA == 1]), 2),
            nrow(L), sum(L$dead), round(100*mean(L$single), 2),
            round(100*mean(L$def == "confirmed"), 2),
            round(100*mean(L$def[L$single == 1] == "confirmed"), 2),
            round(100*wm(L$dead[L$def == "never"], L$wn[L$def == "never"]), 2),
            round(100*wm(L$dead[L$def == "remitted"], L$wn[L$def == "remitted"]), 2),
            round(100*wm(L$dead[L$def == "unconfirmed"], L$wn[L$def == "unconfirmed"]), 2),
            round(100*wm(L$dead[L$def == "confirmed"], L$wn[L$def == "confirmed"]), 2)))
cat("\n"); print(out); write.csv(out, OUT, row.names = FALSE)
cat("\nwritten:", OUT, "\n")
