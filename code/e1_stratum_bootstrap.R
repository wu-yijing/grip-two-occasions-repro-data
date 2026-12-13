suppressMessages({library(haven); library(survival)})
DATA <- Sys.getenv("HRS_DATA", unset = "data/hrs")
nh <- function(x){x<-trimws(as.character(x)); ifelse(grepl("^[0-9]+$",x),sprintf("%06d",as.integer(x)),x)}
np <- function(x){x<-trimws(as.character(x)); ifelse(grepl("^[0-9]+$",x),sprintf("%03d",as.integer(x)),x)}
rfw <- function(stem, vars) {
  da <- file.path(DATA, paste0(stem,".da")); dct <- file.path(DATA, paste0(stem,".dct"))
  ln <- readLines(dct, warn=FALSE)
  m <- regmatches(ln, regexec("_column\\(([0-9]+)\\)\\s+(\\w+)\\s+(\\w+)\\s+%([0-9]+)", ln))
  m <- m[vapply(m,length,0L)==5L]
  st<-as.integer(vapply(m,`[`,"",2)); ty<-vapply(m,`[`,"",3); nm<-vapply(m,`[`,"",4); wd<-as.integer(vapply(m,`[`,"",5))
  k<-match(vars,nm); dat<-readLines(da,warn=FALSE)
  out<-lapply(seq_along(vars),function(i){j<-k[i]; v<-trimws(substr(dat,st[j],st[j]+wd[j]-1))
    if(startsWith(ty[j],"str")) v else suppressWarnings(as.numeric(v))})
  names(out)<-vars; out<-as.data.frame(out,stringsAsFactors=FALSE)
  out$HHID<-nh(out$HHID); out$PN<-np(out$PN); out
}
cg <- function(x){x<-suppressWarnings(as.numeric(as.character(x))); x[x %in% c(0,93,98,99,993,998,999)|x>80|x<1]<-NA; x}
m4 <- function(d,c) apply(d[,c],1,function(z) if(all(is.na(z))) NA_real_ else max(z,na.rm=TRUE))
w <- as.data.frame(haven::read_dta(file.path(DATA,"wgts2022tr_r.dta"))); names(w)<-toupper(names(w))
w <- w[,c("HHID","PN","STRATUM","OPMWGTR")]; w$HHID<-nh(w$HHID); w$PN<-np(w$PN)
tr <- as.data.frame(haven::read_dta(file.path(DATA,"trk2022tr_r.dta"))); names(tr)<-toupper(names(tr))
tr <- tr[,c("HHID","PN","SEX","BIRTHYR","MAGE","OAGE","EXDEATHYR","NYEAR")]; tr$HHID<-nh(tr$HHID); tr$PN<-np(tr$PN)
for (v in setdiff(names(tr),c("HHID","PN"))) tr[[v]]<-suppressWarnings(as.numeric(as.character(tr[[v]])))
tr$dy <- pmin(tr$EXDEATHYR, tr$NYEAR, na.rm=TRUE); tr$dy[is.infinite(tr$dy)] <- NA
tr$ageB <- ifelse(!is.na(tr$OAGE), tr$OAGE, 2014 - tr$BIRTHYR)
ga <- rfw("H10I_R", c("HHID","PN","MI816","MI851","MI852","MI853")); gb <- rfw("H14I_R", c("HHID","PN","OI816","OI851","OI852","OI853","OI834","OI841"))
for (v in c("MI816","MI851","MI852","MI853")) ga[[v]]<-cg(ga[[v]])
for (v in c("OI816","OI851","OI852","OI853")) gb[[v]]<-cg(gb[[v]])
ga$gripA<-m4(ga,c("MI816","MI851","MI852","MI853")); gb$gripB<-m4(gb,c("OI816","OI851","OI852","OI853"))
gb$ht<-as.numeric(gb$OI834); gb$wt<-as.numeric(gb$OI841)
ga<-ga[,c("HHID","PN","gripA")]; gb<-gb[,c("HHID","PN","gripB","ht","wt")]
ad <- rfw("H14G_R", c("HHID","PN","OG014","OG021","OG023","OG025","OG030"))
it <- c("OG014","OG021","OG023","OG025","OG030")
for (v in it){x<-ad[[v]]; x[x %in% c(7,8,9)]<-NA; ad[[v]]<-x}
ad$nobs<-rowSums(!is.na(ad[,it])); ad$ndis<-rowSums(ad[,it]==1|ad[,it]==6,na.rm=TRUE)
ad$disab<-ifelse(ad$nobs<5,NA,as.integer(ad$ndis>0)); ad<-ad[,c("HHID","PN","disab")]
d <- Reduce(function(a,b) merge(a,b,by=c("HHID","PN")), list(tr,ga,gb,ad,w))
d$bmi <- 703*d$wt/d$ht^2
d$lowA <- as.integer(ifelse(d$SEX==1, d$gripA<28, d$gripA<18)); d$lowB <- as.integer(ifelse(d$SEX==1, d$gripB<28, d$gripB<18))
L <- d[!is.na(d$gripA)&!is.na(d$gripB)&!is.na(d$disab)&d$disab==0, ]
cat("landmark n =", nrow(L), "\n")
L$grp <- ifelse(L$lowA==1 & L$lowB==1,"confirmed", ifelse(L$lowA==0 & L$lowB==0,"never","other"))
K <- L[L$grp %in% c("confirmed","never"), ]
K$conf <- as.integer(K$grp=="confirmed")
K$dead <- as.integer(!is.na(K$dy)); K$t <- ifelse(K$dead==1, K$dy-2014, 2022-2014); K$t <- pmin(pmax(K$t,0.5),10)
K$w <- K$OPMWGTR; K$w[is.na(K$w)|K$w<=0] <- median(K$w[K$w>0],na.rm=TRUE); K$wn <- K$w/mean(K$w)
K <- K[!is.na(K$bmi) & !is.na(K$ageB), ]
cat("model n =", nrow(K), " confirmed =", sum(K$conf), " deaths =", sum(K$dead), "\n")
m <- coxph(Surv(t,dead) ~ conf + ageB + SEX + bmi + strata(STRATUM), data=K, weights=wn)
s <- summary(m)$conf.int; cat(sprintf("HR %.2f (%.2f-%.2f)\n", s[1,1], s[1,3], s[1,4]))
set.seed(20261211)
bs <- function(unit, B=400) {
  u <- unique(K[[unit]]); idx <- split(seq_len(nrow(K)), K[[unit]]); v <- numeric(B)
  for (i in 1:B) { pick <- sample(names(idx), length(idx), TRUE); rows <- unlist(idx[pick], use.names=FALSE)
    s <- K[rows, ]; if (length(unique(s$conf))<2) { v[i] <- NA; next }
    mm <- try(suppressWarnings(coxph(Surv(t,dead) ~ conf + ageB + SEX + bmi + strata(STRATUM), data=s, weights=wn)), silent=TRUE)
    v[i] <- if (inherits(mm,"try-error")) NA else exp(coef(mm)[1]) }
  round(exp(quantile(log(v[is.finite(v) & v>0]), c(.025,.975), na.rm=TRUE)), 2)
}
cat("bootstrap by STRATUM (81):", bs("STRATUM"), "\n")
cat("bootstrap by HOUSEHOLD :", bs("HHID"), "\n")
