## B5: rebuild the glycaemic strata and put intervals on Table 6.
## HbA1c comes from Blood_20140429.dta (newhba1c), self-reported diabetes from
## health_status_and_functioning.dta (da007_3_). The frame key is ID[1:9] + "." + ID[10:11] as 3 digits.
## Reproduces 6,915 / 3,558 / 2,979 / 215 / 364 and the weighted 42.6 / 18.6 / 39.5 exactly.
##
## NOTE on inputs. CHARLS_TMP must hold blood2011.dta, a two-column extract (ID + newhba1c)
## of the CHARLS blood release (Blood_20140429.dta). That extract is local, is not part of
## the public release, and is not shipped with this repository: set CHARLS_TMP to the
## directory holding it, or rebuild it from the blood release before running.
suppressMessages(library(haven))
CHARLS_DATA <- Sys.getenv("CHARLS_DATA", unset = "data/charls")
CHARLS_TMP  <- Sys.getenv("CHARLS_TMP",  unset = "data/charls_tmp")

b <- read_dta(file.path(CHARLS_TMP, "blood2011.dta"))
h <- read_dta(file.path(CHARLS_DATA, "raw/2011/health_status_and_functioning.dta"))
x <- readRDS(file.path(CHARLS_DATA, "final_frames.rds")); L <- x$L
mk <- function(id) paste0(substr(as.character(id),1,9), ".", sprintf("%03d", as.integer(substr(as.character(id),10,11))))
b$key <- mk(b$ID); h$key <- mk(h$ID)
M <- merge(L[, c("key","def","dead23","wn","com")], b[, c("key","newhba1c")], by="key", all.x=TRUE)
M <- merge(M, h[, c("key","da007_3_")], by="key", all.x=TRUE)
dx <- as.integer(M$da007_3_ == 1); hbv <- as.numeric(M$newhba1c)
M$stratum <- ifelse(!is.na(dx) & dx == 1, "diabetes",
             ifelse(is.na(hbv), NA, ifelse(hbv >= 6.5, "diabetes",
             ifelse(hbv >= 5.7, "prediabetes", "normo"))))
M$wn[is.na(M$wn)] <- median(M$wn, na.rm=TRUE)
wmean <- function(y, w) sum(w*y, na.rm=TRUE)/sum(w[!is.na(y)], na.rm=TRUE)
set.seed(20261211)
ratio_ci <- function(s, B=500) {
  cnt <- unique(s$com); idx_by <- split(seq_len(nrow(s)), s$com)
  v <- numeric(B)
  for (i in seq_len(B)) {
    pick <- sample(names(idx_by), length(idx_by), TRUE)
    rows <- unlist(idx_by[pick], use.names = FALSE)
    v[i] <- wmean(s$dead23[rows], s$wn[rows])
  }
  100*quantile(v, c(.025,.975), na.rm=TRUE)
}
cat(sprintf("%-12s %-34s %-34s\n","stratum","confirmed (95% CI)","never low (95% CI)"))
for (st in c("normo","prediabetes","diabetes")) {
  d <- M[which(M$stratum == st & !is.na(M$stratum)), ]
  cf <- d[which(d$def == "confirmed"), ]; nv <- d[which(d$def == "never"), ]
  a <- ratio_ci(cf); bb <- ratio_ci(nv)
  cat(sprintf("%-12s %.1f (%.1f-%.1f) n=%3d ev=%2d     %.1f (%.1f-%.1f) n=%4d ev=%3d\n",
      st, 100*wmean(cf$dead23, cf$wn), a[1], a[2], nrow(cf), sum(cf$dead23, na.rm=TRUE),
      100*wmean(nv$dead23, nv$wn), bb[1], bb[2], nrow(nv), sum(nv$dead23, na.rm=TRUE)))
}
