## S18, HRS forward row: 2014 index, 2018 landmark, mortality to 2022.
suppressMessages({library(haven); library(pROC)})
D <- Sys.getenv("HRS_DATA", unset = "data/hrs")

norm_hhid <- function(x){x<-trimws(as.character(x)); ifelse(grepl("^[0-9]+$",x),sprintf("%06d",as.integer(x)),x)}
norm_pn   <- function(x){x<-trimws(as.character(x)); ifelse(grepl("^[0-9]+$",x),sprintf("%03d",as.integer(x)),x)}

read_fwf_vars <- function(stem, vars){
  da<-file.path(D,paste0(stem,".da")); dct<-file.path(D,paste0(stem,".dct"))
  ln<-readLines(dct,warn=FALSE)
  m<-regmatches(ln,regexec("_column\\(([0-9]+)\\)\\s+(\\w+)\\s+(\\w+)\\s+%([0-9.]+)",ln))
  m<-m[vapply(m,length,0L)==5L]
  start<-as.integer(vapply(m,`[`,"",2)); type<-vapply(m,`[`,"",3)
  name<-vapply(m,`[`,"",4); width<-as.integer(vapply(m,`[`,"",5))
  k<-match(vars,name); if(anyNA(k)) stop("not in dict: ",paste(vars[is.na(k)],collapse=","))
  dat<-readLines(da,warn=FALSE)
  out<-lapply(seq_along(vars),function(i){j<-k[i];v<-trimws(substr(dat,start[j],start[j]+width[j]-1))
    if(startsWith(type[j],"str")) v else suppressWarnings(as.numeric(v))})
  names(out)<-vars; out<-as.data.frame(out,stringsAsFactors=FALSE)
  out$HHID<-norm_hhid(out$HHID); out$PN<-norm_pn(out$PN); out
}
rd_sav <- function(f, vars){
  d<-as.data.frame(read_sav(file.path(D,f))); names(d)<-toupper(names(d))
  miss<-setdiff(toupper(vars),names(d)); if(length(miss)) stop("missing in ",f,": ",paste(miss,collapse=","))
  d<-d[,toupper(vars)]; d$HHID<-norm_hhid(d$HHID); d$PN<-norm_pn(d$PN); d
}
clean_grip <- function(x){x<-suppressWarnings(as.numeric(as.character(x)))
  x[x %in% c(0,93,98,99,993,998,999)|x>80|x<1]<-NA; x}
max4 <- function(d,cols) apply(d[,cols],1,function(z) if(all(is.na(z))) NA_real_ else max(z,na.rm=TRUE))

## 2014 grip (index) and 2018 grip (landmark) with anthropometry
g14 <- read_fwf_vars("H14I_R", c("HHID","PN",paste0("O",c("I816","I851","I852","I853"))))
for(v in paste0("O",c("I816","I851","I852","I853"))) g14[[v]]<-clean_grip(g14[[v]])
g14$grip14 <- max4(g14, paste0("O",c("I816","I851","I852","I853")))
g14 <- g14[,c("HHID","PN","grip14")]

g18 <- rd_sav("h18i_r.sav", c("HHID","PN",paste0("Q",c("I816","I851","I852","I853")),"QI834","QI841"))
for(v in paste0("Q",c("I816","I851","I852","I853"))) g18[[v]]<-clean_grip(g18[[v]])
g18$grip18 <- max4(g18, paste0("Q",c("I816","I851","I852","I853")))

adl <- rd_sav("h18g_r.sav", c("HHID","PN",paste0("Q",c("G014","G021","G023","G025","G030"))))
items <- paste0("Q",c("G014","G021","G023","G025","G030"))
for(v in items){x<-adl[[v]]; x[x %in% c(7,8,9)]<-NA; adl[[v]]<-x}
adl$n_obs<-rowSums(!is.na(adl[,items])); adl$n_dis<-rowSums(adl[,items]==1|adl[,items]==6,na.rm=TRUE)
adl$disab<-ifelse(adl$n_obs<5,NA,as.integer(adl$n_dis>0)); adl<-adl[,c("HHID","PN","disab")]

tr <- rd_sav("trk2022tr_r.sav", c("HHID","PN","SEX","BIRTHYR","QAGE","EXDEATHYR","NYEAR"))
for(v in setdiff(names(tr),c("HHID","PN"))) tr[[v]]<-suppressWarnings(as.numeric(as.character(tr[[v]])))
tr$death_yr<-pmin(tr$EXDEATHYR,tr$NYEAR,na.rm=TRUE); tr$death_yr[is.infinite(tr$death_yr)]<-NA
tr$age18<-ifelse(!is.na(tr$QAGE),tr$QAGE,2018-tr$BIRTHYR)

d <- Reduce(function(a,b) merge(a,b,by=c("HHID","PN"),all=FALSE), list(tr,g14,g18,adl))
d <- d[!is.na(d$SEX)&!is.na(d$age18),]
d$low14<-as.integer(ifelse(d$SEX==1,d$grip14<28,d$grip14<18))
d$low18<-as.integer(ifelse(d$SEX==1,d$grip18<28,d$grip18<18))
A <- d[!is.na(d$grip14)&!is.na(d$grip18),]
cat("two-reading 2014/2018 pairs:",nrow(A),"\n")

h<-A$QI834; wt<-A$QI841; h[h<50|h>90]<-NA; wt[wt<80|wt>500]<-NA
A$bmi<-703*wt/h^2; A$bmi[A$bmi<12|A$bmi>60]<-NA
cat("bmi recorded:",sum(!is.na(A$bmi)),"\n")

L <- A[!is.na(A$disab)&A$disab==0,]
L$def<-factor(ifelse(L$low18==1&L$low14==1,"confirmed",ifelse(L$low18==1,"unconfirmed",
              ifelse(L$low14==1,"incident","never"))),levels=c("never","unconfirmed","incident","confirmed"))
L$single<-as.integer(L$low18==1); L$conf<-as.integer(L$def=="confirmed")
L$dead<-as.integer(!is.na(L$death_yr))
cat("landmark 2018:",nrow(L)," deaths:",sum(L$dead)," | bmi complete:",sum(!is.na(L$bmi)),"\n")
print(table(L$def))

AUC<-function(y,p) as.numeric(auc(roc(y,p,levels=c(0,1),direction="<",quiet=TRUE)))
dP<-function(y,p1,p2) roc.test(roc(y,p1,levels=c(0,1),direction="<",quiet=TRUE),
                               roc(y,p2,levels=c(0,1),direction="<",quiet=TRUE),method="delong")$p.value
run<-function(d,lab,bmi=FALSE){
  keep<-!is.na(d$dead)&!is.na(d$grip18)&!is.na(d$age18)&!is.na(d$SEX)
  if(bmi) keep<-keep&!is.na(d$bmi)
  s<-d[keep,]; s$y<-s$dead
  rhs<-if(bmi) "+ age18 + SEX + bmi" else "+ age18 + SEX"
  p<-function(v) fitted(glm(as.formula(paste("y ~",v,rhs)),data=s,family=binomial))
  pC<-p("grip18");p1<-p("single");p2<-p("conf");p4<-p("def")
  cat(sprintf("%-26s n=%4d ev=%3d | cont %.3f single %.3f conf %.3f four %.3f | dKS %+.3f p=%.3f | d4S %+.3f p=%.3f | dCK %+.3f p=%.3f\n",
    lab,nrow(s),sum(s$y),AUC(s$y,pC),AUC(s$y,p1),AUC(s$y,p2),AUC(s$y,p4),
    AUC(s$y,p2)-AUC(s$y,p1),dP(s$y,p1,p2),AUC(s$y,p4)-AUC(s$y,p1),dP(s$y,p1,p4),
    AUC(s$y,pC)-AUC(s$y,p2),dP(s$y,p2,pC)))
}
run(L,"HRS forward, no bmi",FALSE)
run(L,"HRS forward, +bmi",TRUE)
