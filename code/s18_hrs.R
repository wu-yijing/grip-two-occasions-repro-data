## S18, HRS rows: discrimination of single vs confirmed on the HRS risk sets.
## Reuses the reading rules of HRS_replication_v2.R; aggregates only.
suppressMessages({library(haven); library(pROC)})
DATA <- Sys.getenv("HRS_DATA", unset = "data/hrs")
Y_A <- 2010; PRE_A <- "M"; MOD_A <- "H10I_R"
Y_B <- 2014; PRE_B <- "O"; MOD_BI <- "H14I_R"; MOD_BG <- "H14G_R"
FOLLOW_END <- 2022

norm_hhid <- function(x){x<-trimws(as.character(x)); ifelse(grepl("^[0-9]+$",x),sprintf("%06d",as.integer(x)),x)}
norm_pn   <- function(x){x<-trimws(as.character(x)); ifelse(grepl("^[0-9]+$",x),sprintf("%03d",as.integer(x)),x)}

read_fwf_vars <- function(stem, vars){
  da<-file.path(DATA,paste0(stem,".da")); dct<-file.path(DATA,paste0(stem,".dct"))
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
rd_dta <- function(stem, vars=NULL){
  cand<-file.path(DATA,paste0(stem,c(".dta",".da"))); p<-cand[file.exists(cand)][1]
  d<-as.data.frame(haven::read_dta(p)); names(d)<-toupper(names(d))
  if(!is.null(vars)){ d<-d[,toupper(vars)] }
  d$HHID<-norm_hhid(d$HHID); d$PN<-norm_pn(d$PN); d
}
clean_grip <- function(x){x<-suppressWarnings(as.numeric(as.character(x)))
  x[x %in% c(0,93,98,99,993,998,999)|x>80|x<1]<-NA; x}
max4 <- function(d,cols) apply(d[,cols],1,function(z) if(all(is.na(z))) NA_real_ else max(z,na.rm=TRUE))

## grip both waves + height/weight at 2014 in one pass per file
ga <- read_fwf_vars(MOD_A, c("HHID","PN",paste0(PRE_A,c("I816","I851","I852","I853"))))
gb <- read_fwf_vars(MOD_BI, c("HHID","PN",paste0(PRE_B,c("I816","I851","I852","I853")),"OI834","OI841"))
ca <- paste0(PRE_A,c("I816","I851","I852","I853")); cb <- paste0(PRE_B,c("I816","I851","I852","I853"))
for(v in ca) ga[[v]]<-clean_grip(ga[[v]]); for(v in cb) gb[[v]]<-clean_grip(gb[[v]])
ga$gripA<-max4(ga,ca); gb$gripB<-max4(gb,cb)
ga<-ga[,c("HHID","PN","gripA")]; gb<-gb[,c("HHID","PN","gripB","OI834","OI841")]

adl <- read_fwf_vars(MOD_BG, c("HHID","PN",paste0(PRE_B,c("G014","G021","G023","G025","G030"))))
items<-paste0(PRE_B,c("G014","G021","G023","G025","G030"))
for(v in items){x<-adl[[v]]; x[x %in% c(7,8,9)]<-NA; adl[[v]]<-x}
adl$n_obs<-rowSums(!is.na(adl[,items])); adl$n_dis<-rowSums(adl[,items]==1|adl[,items]==6,na.rm=TRUE)
adl$disab<-ifelse(adl$n_obs<5,NA,as.integer(adl$n_dis>0)); adl<-adl[,c("HHID","PN","disab")]

tr <- rd_dta("trk2022tr_r", c("HHID","PN","SEX","BIRTHYR","MAGE","OAGE","EXDEATHYR","NYEAR"))
for(v in setdiff(names(tr),c("HHID","PN"))) tr[[v]]<-suppressWarnings(as.numeric(as.character(tr[[v]])))
tr$death_yr<-pmin(tr$EXDEATHYR,tr$NYEAR,na.rm=TRUE); tr$death_yr[is.infinite(tr$death_yr)]<-NA
tr$ageB<-ifelse(!is.na(tr$OAGE),tr$OAGE,Y_B-tr$BIRTHYR)
w <- rd_dta("wgts2022tr_r", c("HHID","PN","MPMWGTR","OPMWGTR","SECU"))

d <- Reduce(function(a,b) merge(a,b,by=c("HHID","PN"),all=FALSE), list(tr,ga,gb,adl,w))
d <- d[!is.na(d$SEX)&!is.na(d$ageB),]
d$lowA<-as.integer(ifelse(d$SEX==1,d$gripA<28,d$gripA<18))
d$lowB<-as.integer(ifelse(d$SEX==1,d$gripB<28,d$gripB<18))
A <- d[!is.na(d$gripA)&!is.na(d$gripB),]
cat("two-reading sample:",nrow(A),"\n")

## BMI from measured anthropometry, cleaned
h<-A$OI834; wt<-A$OI841
h[h<50|h>90]<-NA; wt[wt<80|wt>500]<-NA
A$bmi <- 703*wt/h^2
cat("bmi recorded:",sum(!is.na(A$bmi))," mean(sd):",round(mean(A$bmi,na.rm=TRUE),1),
    "(",round(sd(A$bmi,na.rm=TRUE),1),")\n")
A$bmi[A$bmi<12|A$bmi>60]<-NA

L <- A[!is.na(A$disab)&A$disab==0,]
L$def<-factor(ifelse(L$lowB==1&L$lowA==1,"confirmed",ifelse(L$lowB==1,"unconfirmed",ifelse(L$lowA==1,"remitted","never"))),
              levels=c("never","remitted","unconfirmed","confirmed"))
L$single<-as.integer(L$lowB==1); L$conf<-as.integer(L$def=="confirmed")
L$dead<-as.integer(!is.na(L$death_yr))
cat("landmark:",nrow(L)," deaths:",sum(L$dead)," | bmi complete:",sum(!is.na(L$bmi)),"\n")

AUC<-function(y,p) as.numeric(auc(roc(y,p,levels=c(0,1),direction="<",quiet=TRUE)))
dP<-function(y,p1,p2) roc.test(roc(y,p1,levels=c(0,1),direction="<",quiet=TRUE),
                               roc(y,p2,levels=c(0,1),direction="<",quiet=TRUE),method="delong")$p.value
run<-function(d,lab,bmi=FALSE){
  keep<-!is.na(d$dead)&!is.na(d$gripB)&!is.na(d$ageB)&!is.na(d$SEX)
  if(bmi) keep<-keep&!is.na(d$bmi)
  s<-d[keep,]; s$y<-s$dead
  rhs<-if(bmi) "+ ageB + SEX + bmi" else "+ ageB + SEX"
  p<-function(v) fitted(glm(as.formula(paste("y ~",v,rhs)),data=s,family=binomial))
  pC<-p("gripB");p1<-p("single");p2<-p("conf");p4<-p("def")
  cat(sprintf("%-22s n=%4d ev=%3d | cont %.3f single %.3f conf %.3f four %.3f | dKS %+.3f p=%.3f | d4S %+.3f p=%.3f | dCK %+.3f p=%.3f\n",
    lab,nrow(s),sum(s$y),AUC(s$y,pC),AUC(s$y,p1),AUC(s$y,p2),AUC(s$y,p4),
    AUC(s$y,p2)-AUC(s$y,p1),dP(s$y,p1,p2),AUC(s$y,p4)-AUC(s$y,p1),dP(s$y,p1,p4),
    AUC(s$y,pC)-AUC(s$y,p2),dP(s$y,p2,pC)))
}
run(L,"HRS backward, no bmi",FALSE)
run(L,"HRS backward, +bmi",TRUE)
