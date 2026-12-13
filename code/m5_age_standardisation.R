## M5: age standardisation of reproduction across the four interval cells.
##
## The text compares four cells that differ in interval (2 vs 4 years) and in
## calendar time: CHARLS 2011->2013, CHARLS 2013->2015, CHARLS 2011->2015 and
## HRS 2010->2014. They also differ in age at the index occasion, so each cell is
## direct-standardised, in five-year bands from 40-44 to 85 and over, to the age
## distribution of the 858 CHARLS participants low in 2011 with a 2013 reading.
## Intervals come from the same cluster bootstrap (county units in CHARLS,
## strata or households in HRS).
##
## Prints only aggregate rates; no individual record is exported.

suppressMessages(library(haven))

band <- function(a) cut(a, breaks = c(40, 50, 55, 60, 65, 70, 75, 80, 85, 120), right = FALSE)

## ---------------- CHARLS ----------------
CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")

A <- readRDS(file.path(CHARLS_DATA, "final_frames.rds"))$A
A$low15 <- as.integer(ifelse(A$sex == 1,
                             ifelse(!is.na(A$grip_15), A$grip_15 < 28, NA),
                             ifelse(!is.na(A$grip_15), A$grip_15 < 18, NA)))

cell <- function(low_index, low_landmark, age, cluster) {
  k <- !is.na(low_index) & low_index == 1 & !is.na(low_landmark) & !is.na(age)
  data.frame(rep = low_landmark[k], band = band(age[k]), com = cluster[k])
}

c1 <- cell(A$low11, A$low13, A$age11, A$com)   # 2 years, 2011 to 2013
c2 <- cell(A$low13, A$low15, A$age13, A$com)   # 2 years, 2013 to 2015
c3 <- cell(A$low11, A$low15, A$age11, A$com)   # 4 years, 2011 to 2015

## crude rates; these reproduce 40.1% (344/858), 53.3% (375/704) and 48.4% (318/657)
for (nm in c("c1", "c2", "c3")) {
  d <- get(nm)
  cat(sprintf("%s crude: n = %4d, reproduced %3d (%.1f%%)\n", nm, nrow(d), sum(d$rep), 100 * mean(d$rep)))
}

std_w <- as.data.frame(table(c1$band))
w <- setNames(as.numeric(std_w$Freq), as.character(std_w$Var1))

std_rate <- function(d) {
  tb <- table(d$band, d$rep); nm <- rownames(tb)
  p <- tb[, "1"] / (tb[, "0"] + tb[, "1"])
  ww <- w[nm]; ok <- !is.na(ww) & is.finite(p)
  100 * sum(ww[ok] * p[ok]) / sum(ww[ok])
}

## cluster bootstrap
set.seed(20261211)
boot_std <- function(d, B = 500) {
  units <- unique(d$com); idx <- split(seq_len(nrow(d)), d$com)
  out <- numeric(B)
  for (i in seq_len(B)) {
    pick <- sample(units, length(units), TRUE)
    s <- d[unlist(idx[pick], use.names = FALSE), ]
    tb <- table(s$band, s$rep); nm <- rownames(tb)
    p <- tb[, "1"] / (tb[, "0"] + tb[, "1"])
    ww <- w[nm]; ok <- !is.na(ww) & is.finite(p)
    out[i] <- 100 * sum(ww[ok] * p[ok]) / sum(ww[ok])
  }
  out
}

q <- function(v) round(quantile(v, c(.025, .975), na.rm = TRUE), 1)
b1 <- boot_std(c1); b2 <- boot_std(c2); b3 <- boot_std(c3)

cat("\n== CHARLS, standardised to the 2011 low group ==\n")
for (v in list(list(c1, b1, "2011->2013"), list(c2, b2, "2013->2015"), list(c3, b3, "2011->2015"))) {
  cat(sprintf("  %s: %.1f (%.1f-%.1f)\n", v[[3]], std_rate(v[[1]]), q(v[[2]])[1], q(v[[2]])[2]))
}
cat(sprintf("  later 2-year cell minus early 2-year cell: %.1f (%.1f-%.1f)\n",
            std_rate(c2) - std_rate(c1), q(b2 - b1)[1], q(b2 - b1)[2]))
cat(sprintf("  4-year cell minus 2-year cell:            %.1f (%.1f-%.1f)\n",
            std_rate(c3) - std_rate(c1), q(b3 - b1)[1], q(b3 - b1)[2]))

## ---------------- HRS ----------------
DATA <- Sys.getenv("HRS_DATA", unset = "data/hrs")
norm_hhid <- function(v) { v <- trimws(as.character(v)); ifelse(grepl("^[0-9]+$", v), sprintf("%06d", as.integer(v)), v) }
norm_pn   <- function(v) { v <- trimws(as.character(v)); ifelse(grepl("^[0-9]+$", v), sprintf("%03d", as.integer(v)), v) }

read_fwf_vars <- function(stem, vars) {
  da  <- file.path(DATA, paste0(stem, ".da"))
  dct <- file.path(DATA, paste0(stem, ".dct"))
  ln <- readLines(dct, warn = FALSE)
  m <- regmatches(ln, regexec("_column\\(([0-9]+)\\)\\s+(\\w+)\\s+(\\w+)\\s+%([0-9]+)", ln))
  m <- m[vapply(m, length, 0L) == 5L]
  st <- as.integer(vapply(m, `[`, "", 2)); ty <- vapply(m, `[`, "", 3)
  nm <- vapply(m, `[`, "", 4); wd <- as.integer(vapply(m, `[`, "", 5))
  k <- match(vars, nm); dat <- readLines(da, warn = FALSE)
  out <- lapply(seq_along(vars), function(i) {
    j <- k[i]; v <- trimws(substr(dat, st[j], st[j] + wd[j] - 1))
    if (startsWith(ty[j], "str")) v else suppressWarnings(as.numeric(v))
  })
  names(out) <- vars
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  out$HHID <- norm_hhid(out$HHID); out$PN <- norm_pn(out$PN); out
}
clean_grip <- function(v) {
  v <- suppressWarnings(as.numeric(as.character(v)))
  v[v %in% c(0, 93, 98, 99, 993, 998, 999) | v > 80 | v < 1] <- NA
  v
}
max4 <- function(d, cc) apply(d[, cc], 1, function(z) if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE))

tr <- as.data.frame(haven::read_dta(file.path(DATA, "trk2022tr_r.dta")))
names(tr) <- toupper(names(tr))
tr <- tr[, c("HHID", "PN", "SEX", "BIRTHYR")]
tr$HHID <- norm_hhid(tr$HHID); tr$PN <- norm_pn(tr$PN)
for (v in c("SEX", "BIRTHYR")) tr[[v]] <- suppressWarnings(as.numeric(as.character(tr[[v]])))
wgt <- as.data.frame(haven::read_dta(file.path(DATA, "wgts2022tr_r.dta")))
names(wgt) <- toupper(names(wgt))
wgt <- wgt[, c("HHID", "PN", "STRATUM")]
wgt$HHID <- norm_hhid(wgt$HHID); wgt$PN <- norm_pn(wgt$PN)
wgt$STRATUM <- suppressWarnings(as.numeric(as.character(wgt$STRATUM)))

ga <- read_fwf_vars("H10I_R", c("HHID", "PN", "MI816", "MI851", "MI852", "MI853"))
gb <- read_fwf_vars("H14I_R", c("HHID", "PN", "OI816", "OI851", "OI852", "OI853"))
for (v in c("MI816", "MI851", "MI852", "MI853")) ga[[v]] <- clean_grip(ga[[v]])
for (v in c("OI816", "OI851", "OI852", "OI853")) gb[[v]] <- clean_grip(gb[[v]])
ga$gripA <- max4(ga, c("MI816", "MI851", "MI852", "MI853"))
gb$gripB <- max4(gb, c("OI816", "OI851", "OI852", "OI853"))

h <- Reduce(function(a, b) merge(a, b, by = c("HHID", "PN")),
            list(tr, wgt, ga[, c("HHID", "PN", "gripA")], gb[, c("HHID", "PN", "gripB")]))
h$lowA  <- as.integer(ifelse(h$SEX == 1, h$gripA < 28, h$gripA < 18))
h$lowB  <- as.integer(ifelse(h$SEX == 1, h$gripB < 28, h$gripB < 18))
h$age10 <- 2010 - h$BIRTHYR

k <- which(h$lowA == 1 & !is.na(h$lowA) & !is.na(h$lowB) & !is.na(h$age10))
H <- data.frame(rep = h$lowB[k], band = band(h$age10[k]), cl = h$STRATUM[k], hh = h$HHID[k])
cat(sprintf("\n== HRS 2010->2014 (4 years) ==\n  n = %d, crude %.1f%%\n", nrow(H), 100 * mean(H$rep)))

boot_std2 <- function(d, unit, B = 500) {
  units <- unique(d[[unit]]); idx <- split(seq_len(nrow(d)), d[[unit]])
  out <- numeric(B)
  for (i in seq_len(B)) {
    pick <- sample(units, length(units), TRUE)
    s <- d[unlist(idx[pick], use.names = FALSE), ]
    tb <- table(s$band, s$rep); nm <- rownames(tb)
    p <- tb[, "1"] / (tb[, "0"] + tb[, "1"])
    ww <- w[nm]; ok <- !is.na(ww) & is.finite(p)
    out[i] <- 100 * sum(ww[ok] * p[ok]) / sum(ww[ok])
  }
  out
}
for (u in c("cl", "hh")) {
  set.seed(20261211)          # each call seeded, so the printed interval does not
  b <- boot_std2(H, u, B = 2000)   # depend on how many draws the CHARLS cells used
  cat(sprintf("  standardised %s: %.1f (%.1f-%.1f)\n",
              ifelse(u == "cl", "by stratum  ", "by household"), std_rate(H), q(b)[1], q(b)[2]))
}
cat(sprintf("  excess over the CHARLS 4-year cell: %.1f points (crude %.1f)\n",
            std_rate(H) - std_rate(c3), 100 * mean(H$rep) - 100 * mean(c3$rep)))
