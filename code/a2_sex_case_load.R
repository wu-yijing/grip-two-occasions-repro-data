## A2 / A3: sex-specific case load at the landmark (Table 8).
##
## CHARLS side reads the analysis frame; HRS side rebuilds the landmark from the
## raw fixed-width modules (H10I_R, H14I_R, H14G_R) plus the 2022 tracker and
## weights files, because HRS carries sex only in the tracker and not in the
## physical-measures module.
##
## Reproduces, CHARLS backward landmark (n = 4,573): 2,643 women (57.8%),
## 229 of 1,929 men low at the landmark (11.9%), 225 of 2,643 women (8.5%),
## 94 and 57 confirmed. HRS backward landmark (n = 2,223): 1,457 women (65.5%),
## 111 of 766 men (14.5%), 265 of 1,457 women (18.2%), 41 and 100 confirmed.
##
## No individual-level record is exported; only the printed counts.

suppressMessages(library(haven))

## ---------------- CHARLS ----------------
CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")

x <- readRDS(file.path(CHARLS_DATA, "final_frames.rds"))
L <- x$L   # backward landmark, 2013, free of ADL difficulty

cat("== CHARLS backward landmark ==\n")
cat(sprintf("n = %d, women %d (%.1f%%), men %d\n",
            nrow(L), sum(L$sex == 2, na.rm = TRUE),
            100 * mean(L$sex == 2, na.rm = TRUE), sum(L$sex == 1, na.rm = TRUE)))
for (s in c(1, 2)) {
  d <- L[which(L$sex == s), ]
  cat(sprintf("  sex %d: n = %4d, low at landmark %3d (%.1f%%), confirmed %3d (%.1f%%)\n",
              s, nrow(d), sum(d$single, na.rm = TRUE), 100 * mean(d$single, na.rm = TRUE),
              sum(d$def == "confirmed", na.rm = TRUE),
              100 * mean(d$def == "confirmed", na.rm = TRUE)))
}

## ---------------- HRS ----------------
DATA <- Sys.getenv("HRS_DATA", unset = "data/hrs")

norm_hhid <- function(v) {
  v <- trimws(as.character(v))
  ifelse(grepl("^[0-9]+$", v), sprintf("%06d", as.integer(v)), v)
}
norm_pn <- function(v) {
  v <- trimws(as.character(v))
  ifelse(grepl("^[0-9]+$", v), sprintf("%03d", as.integer(v)), v)
}

## read selected variables out of a fixed-width .da using its .dct dictionary
read_fwf_vars <- function(stem, vars) {
  da  <- file.path(DATA, paste0(stem, ".da"))
  dct <- file.path(DATA, paste0(stem, ".dct"))
  ln <- readLines(dct, warn = FALSE)
  m <- regmatches(ln, regexec("_column\\(([0-9]+)\\)\\s+(\\w+)\\s+(\\w+)\\s+%([0-9]+)", ln))
  m <- m[vapply(m, length, 0L) == 5L]
  st <- as.integer(vapply(m, `[`, "", 2)); ty <- vapply(m, `[`, "", 3)
  nm <- vapply(m, `[`, "", 4); wd <- as.integer(vapply(m, `[`, "", 5))
  k <- match(vars, nm)
  dat <- readLines(da, warn = FALSE)
  out <- lapply(seq_along(vars), function(i) {
    j <- k[i]
    v <- trimws(substr(dat, st[j], st[j] + wd[j] - 1))
    if (startsWith(ty[j], "str")) v else suppressWarnings(as.numeric(v))
  })
  names(out) <- vars
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  out$HHID <- norm_hhid(out$HHID); out$PN <- norm_pn(out$PN)
  out
}

clean_grip <- function(v) {
  v <- suppressWarnings(as.numeric(as.character(v)))
  v[v %in% c(0, 93, 98, 99, 993, 998, 999) | v > 80 | v < 1] <- NA
  v
}
max4 <- function(d, cc) apply(d[, cc], 1, function(z) if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE))

tr <- as.data.frame(haven::read_dta(file.path(DATA, "trk2022tr_r.dta")))
names(tr) <- toupper(names(tr))
tr <- tr[, c("HHID", "PN", "SEX")]
tr$HHID <- norm_hhid(tr$HHID); tr$PN <- norm_pn(tr$PN)
tr$SEX <- suppressWarnings(as.numeric(as.character(tr$SEX)))

ga <- read_fwf_vars("H10I_R", c("HHID", "PN", "MI816", "MI851", "MI852", "MI853"))
gb <- read_fwf_vars("H14I_R", c("HHID", "PN", "OI816", "OI851", "OI852", "OI853"))
for (v in c("MI816", "MI851", "MI852", "MI853")) ga[[v]] <- clean_grip(ga[[v]])
for (v in c("OI816", "OI851", "OI852", "OI853")) gb[[v]] <- clean_grip(gb[[v]])
ga$gripA <- max4(ga, c("MI816", "MI851", "MI852", "MI853"))
gb$gripB <- max4(gb, c("OI816", "OI851", "OI852", "OI853"))

ad <- read_fwf_vars("H14G_R", c("HHID", "PN", "OG014", "OG021", "OG023", "OG025", "OG030"))
items <- c("OG014", "OG021", "OG023", "OG025", "OG030")
for (v in items) { z <- ad[[v]]; z[z %in% c(7, 8, 9)] <- NA; ad[[v]] <- z }
ad$n_obs <- rowSums(!is.na(ad[, items]))
ad$n_dis <- rowSums(ad[, items] == 1 | ad[, items] == 6, na.rm = TRUE)
ad$disab <- ifelse(ad$n_obs < 5, NA, as.integer(ad$n_dis > 0))

h <- Reduce(function(a, b) merge(a, b, by = c("HHID", "PN")),
            list(tr, ga[, c("HHID", "PN", "gripA")], gb[, c("HHID", "PN", "gripB")],
                 ad[, c("HHID", "PN", "disab")]))
K <- h[!is.na(h$gripA) & !is.na(h$gripB) & !is.na(h$disab) & h$disab == 0, ]
K$lowA   <- as.integer(ifelse(K$SEX == 1, K$gripA < 28, K$gripA < 18))
K$single <- as.integer(ifelse(K$SEX == 1, K$gripB < 28, K$gripB < 18))
K$conf   <- as.integer(K$lowA == 1 & K$single == 1)

cat("\n== HRS backward landmark ==\n")
for (s in c(1, 2)) {
  d <- K[which(K$SEX == s), ]
  cat(sprintf("  sex %d: n = %4d, low at landmark %3d (%.1f%%), confirmed %3d (%.1f%%)\n",
              s, nrow(d), sum(d$single), 100 * mean(d$single),
              sum(d$conf), 100 * mean(d$conf)))
}
cat(sprintf("n = %d, women %d (%.1f%%), low %d, confirmed %d\n",
            nrow(K), sum(K$SEX == 2), 100 * mean(K$SEX == 2), sum(K$single), sum(K$conf)))
