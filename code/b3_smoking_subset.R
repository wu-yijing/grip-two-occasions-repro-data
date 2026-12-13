## B3: is the 141 in Table 5 the confirmed count or the number low at the first occasion?
## among HRS landmark participants with smoking recorded. Prints aggregates only.
suppressMessages({library(haven); library(survival)})

DATA <- Sys.getenv("HRS_DATA", unset = "data/hrs")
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
  if (anyNA(k)) stop("not in ", stem, ": ", paste(vars[is.na(k)], collapse = ", "))
  dat <- readLines(da, warn = FALSE)
  out <- lapply(seq_along(vars), function(i) {
    j <- k[i]; v <- trimws(substr(dat, start[j], start[j] + width[j] - 1))
    if (startsWith(type[j], "str")) v else suppressWarnings(as.numeric(v))
  })
  names(out) <- vars
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  out$HHID <- norm_hhid(out$HHID); out$PN <- norm_pn(out$PN); out
}
rd_dta <- function(stem, vars) {
  d <- as.data.frame(haven::read_dta(file.path(DATA, paste0(stem, ".dta"))))
  names(d) <- toupper(names(d)); d <- d[, intersect(toupper(vars), names(d))]
  d$HHID <- norm_hhid(d$HHID); d$PN <- norm_pn(d$PN); d
}
clean_grip <- function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x[x %in% c(0, 93, 98, 99, 993, 998, 999) | x > 80 | x < 1] <- NA; x
}
max4 <- function(d, cols) apply(d[, cols], 1, function(z)
  if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE))

ga <- read_fwf_vars("H10I_R", c("HHID","PN","MI816","MI851","MI852","MI853"))
gb <- read_fwf_vars("H14I_R", c("HHID","PN","OI816","OI851","OI852","OI853","OI834","OI841"))
for (v in c("MI816","MI851","MI852","MI853")) ga[[v]] <- clean_grip(ga[[v]])
for (v in c("OI816","OI851","OI852","OI853")) gb[[v]] <- clean_grip(gb[[v]])
ga$gripA <- max4(ga, c("MI816","MI851","MI852","MI853"))
gb$gripB <- max4(gb, c("OI816","OI851","OI852","OI853"))
gb$ht <- suppressWarnings(as.numeric(gb$OI834)); gb$wt <- suppressWarnings(as.numeric(gb$OI841))
ga <- ga[, c("HHID","PN","gripA")]; gb <- gb[, c("HHID","PN","gripB","ht","wt")]

adl <- read_fwf_vars("H14G_R", c("HHID","PN","OG014","OG021","OG023","OG025","OG030"))
items <- c("OG014","OG021","OG023","OG025","OG030")
for (v in items) { x <- adl[[v]]; x[x %in% c(7,8,9)] <- NA; adl[[v]] <- x }
adl$n_obs <- rowSums(!is.na(adl[, items]))
adl$n_dis <- rowSums(adl[, items] == 1 | adl[, items] == 6, na.rm = TRUE)
adl$disab <- ifelse(adl$n_obs < 5, NA, as.integer(adl$n_dis > 0))
adl <- adl[, c("HHID","PN","disab")]

sm <- read_fwf_vars("H14C_R", c("HHID","PN","OC117","OC116"))
sm$smoke <- suppressWarnings(as.numeric(sm$OC117)); sm$smoke[!sm$smoke %in% c(1, 2, 3, 4, 5)] <- NA
sm <- sm[, c("HHID","PN","smoke")]

tr <- rd_dta("trk2022tr_r", c("HHID","PN","SEX","BIRTHYR","MAGE","OAGE","EXDEATHYR","NYEAR"))
for (v in setdiff(names(tr), c("HHID","PN"))) tr[[v]] <- suppressWarnings(as.numeric(as.character(tr[[v]])))
tr$death_yr <- pmin(tr$EXDEATHYR, tr$NYEAR, na.rm = TRUE)
tr$death_yr[is.infinite(tr$death_yr)] <- NA
tr$ageB <- ifelse(!is.na(tr$OAGE), tr$OAGE, 2014 - tr$BIRTHYR)

d <- Reduce(function(a, b) merge(a, b, by = c("HHID","PN"), all = FALSE),
            list(tr, ga, gb, adl, sm))
d$bmi <- 703 * d$wt / (d$ht / 2.54)^2
d$lowA <- as.integer(ifelse(d$SEX == 1, d$gripA < 28, d$gripA < 18))
d$lowB <- as.integer(ifelse(d$SEX == 1, d$gripB < 28, d$gripB < 18))

L <- d[!is.na(d$gripA) & !is.na(d$gripB) & !is.na(d$disab) & d$disab == 0, ]
cat("landmark n =", nrow(L), " (manuscript: 2,223)\n")
cat("smoking recorded (OC117 in 1..5):", sum(!is.na(L$smoke)), "\n")
cat("smoking recorded & BMI:", sum(!is.na(L$smoke) & !is.na(L$bmi)), "\n")
cat("BMI available:", sum(!is.na(L$bmi)), "\n")

S <- L[!is.na(L$smoke), ]
cat("\n-- among landmark with smoking --\n")
cat("n =", nrow(S), "\n")
cat("low at the first occasion (2010):", sum(S$lowA), "\n")
cat("confirmed (low at both):", sum(S$lowA == 1 & S$lowB == 1), "\n")
cat("single occasion (low 2014):", sum(S$lowB), "\n")

S2 <- L[!is.na(L$smoke) & !is.na(L$bmi), ]
cat("\n-- among landmark with smoking AND BMI --\n")
cat("n =", nrow(S2), "\n")
cat("low at first occasion:", sum(S2$lowA), " | confirmed:", sum(S2$lowA == 1 & S2$lowB == 1), "\n")

## does 1,171 appear as a sample definition?
cat("\n-- candidate n = 1,171 --\n")
cat("smoking observed:", sum(!is.na(L$smoke)), "| +BMI:", sum(!is.na(L$smoke) & !is.na(L$bmi)), "\n")
cat("smoking & age & sex:", sum(!is.na(L$smoke) & !is.na(L$ageB)), "\n")
