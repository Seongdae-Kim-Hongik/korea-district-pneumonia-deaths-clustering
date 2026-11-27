# 88x_posthoc_extra.R - Post hoc robustness fits (restricted spatial regression; boundary-change districts excluded, DROPREG lists the four districts by their Korean identifiers). Usage: TAG=PNEU ST_VER=<version> WHICH=rsr|bnd Rscript 88x_posthoc_extra.R
# Part of the code for: Analysis code for a district-level Bayesian spatiotemporal study of pneumonia deaths in Korea, 2011-2024. License: MIT.
suppressPackageStartupMessages({library(INLA);library(sf);library(spdep);library(jsonlite)})
TAG<-Sys.getenv("TAG");stopifnot(nzchar(TAG));VER<-Sys.getenv("ST_VER",unset="main");SUF<-if(nzchar(VER))paste0("_",VER) else ""
ROOT<-normalizePath(file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE))),".."))
SHP<-Sys.getenv("ST_SHP",unset=file.path(ROOT,"00_shp","final.shp"))
OUTD<-file.path(ROOT,"04_분석",TAG);RES<-file.path(OUTD,paste0("results",SUF))
inla.setOption(num.threads="1:1")
LOG<-function(...)cat(sprintf("[88g %s %s] ",TAG,format(Sys.time(),"%H:%M:%S")),sprintf(...),"\n",sep="")
S<-fromJSON(file.path(OUTD,sprintf("config_%s%s.json",TAG,SUF)),simplifyVector=TRUE)
INFO<-fromJSON(file.path(OUTD,sprintf("panel_INFO_%s%s.json",TAG,SUF)))
DD<-read.csv(file.path(OUTD,sprintf("panel_%s%s.csv",TAG,SUF)),fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE);DD$fbd_region<-enc2utf8(DD$fbd_region)
HB<-readLines(file.path(OUTD,sprintf("HM_best_%s%s.txt",TAG,SUF)));kv<-function(k)sub(paste0("^",k,"="),"",grep(paste0("^",k,"="),HB,value=TRUE)[1])
MAINFAM<-kv("main_family");BEST<-kv("best_set");FORCED<-S$forced;SETS<-lapply(S$sets_after_vif,as.character);HYPV<-SETS[[BEST]];MAINV<-unique(c(HYPV,FORCED))
ROB<-read.csv(file.path(RES,"S7_multiverse_summary.csv"),stringsAsFactors=FALSE);ROBV<-ROB$cov[ROB$robust];NR<-length(ROBV)
M3<-read.csv(file.path(RES,"S3_main_IRR.csv"),stringsAsFactors=FALSE);msign<-setNames(sign(log(M3$IRR)),M3$cov)
FOCAL<-Sys.getenv("FOCAL",unset=if(NR)ROBV[1] else HYPV[1])
LOG("family %s, set %s (%d hyp + %d forced), robust %d (%s), focal %s",MAINFAM,BEST,length(HYPV),length(FORCED),NR,paste(ROBV,collapse=";"),FOCAL)

G<-st_read(SHP,quiet=TRUE);G$region<-enc2utf8(G$region);n<-nrow(G)
g<-inla.read.graph(file.path(RES,sprintf("nb_%s.graph",TAG)));stopifnot(g$n==n)
DD<-DD[order(DD$year,match(DD$fbd_region,G$region)),];DD$area<-match(DD$fbd_region,G$region);Y0<-min(DD$year);DD$time<-DD$year-Y0+1;DD$yiid<-DD$time;DD$id<-seq_len(nrow(DD))
pc<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)),phi=list(prior="pc",param=c(0.5,2/3)));pcp<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)))
CF<-list(mean=0,prec=4,mean.intercept=0,prec.intercept=0.001)
SPf<-function(gr="g")sprintf("f(area,model='bym2',graph=%s,scale.model=TRUE,constr=TRUE,hyper=pc)",gr)
TI<-"f(time,model='rw1',scale.model=TRUE,hyper=pcp)";IT<-"f(yiid,model='iid',hyper=pcp)"
bt<-function(v)sprintf("`%s`",v)
irr<-function(m,v){r<-m$summary.fixed[v,,drop=FALSE];pg<-1-inla.pmarginal(0,m$marginals.fixed[[v]])
  data.frame(cov=v,IRR=round(exp(r$mean),3),lo=round(exp(r$`0.025quant`),3),hi=round(exp(r$`0.975quant`),3),P_gt1=round(pg,3),cred=(r$`0.025quant`>0|r$`0.975quant`<0),stringsAsFactors=FALSE)}
M6<-read.csv(file.path(RES,"S6_spatial_RR.csv"),stringsAsFactors=FALSE);hot0<-M6$fbd_region[M6$class=="hotspot"]
rdp<-function(f){x<-read.csv(file.path(RES,f),fileEncoding="UTF-8",stringsAsFactors=FALSE);x$fbd_region<-enc2utf8(x$fbd_region);x}
mrg<-function(d,X,cols){d<-d[,setdiff(names(d),cols)];d<-merge(d,X[,c("year","fbd_region",cols)],by=c("year","fbd_region"),all.x=TRUE,sort=FALSE);d[order(d$id),]}
fitX<-function(vars,data,fam=MAINFAM,ti=TI,extra=character(0),sp=SPf(),cfg=FALSE){
  rhs<-c("1",bt(vars),extra,sp,ti,IT);rhs<-rhs[nzchar(rhs)];form<-as.formula(paste("cases ~",paste(rhs,collapse="+")))
  m<-tryCatch(inla(form,family=fam,data=data,E=E,control.fixed=CF,control.compute=list(waic=TRUE,config=cfg),control.predictor=list(compute=TRUE,link=1),
    control.inla=list(control.vb=list(emergency=50)),verbose=FALSE),error=function(e){message("fail: ",conditionMessage(e));NULL})
  if(is.null(m))m<-tryCatch(inla(form,family=fam,data=data,E=E,control.fixed=CF,control.compute=list(waic=TRUE,config=cfg),control.predictor=list(compute=TRUE,link=1),
    control.inla=list(control.vb=list(emergency=50),int.strategy="eb",strategy="gaussian"),verbose=FALSE),error=function(e){message("robust fail: ",conditionMessage(e));NULL})
  m}

summ<-function(an,item,m,data,note="",vars=MAINV){
  if(is.null(m)){LOG("%s FAILED",an);return(invisible())}
  r<-do.call(rbind,lapply(intersect(vars,rownames(m$summary.fixed)),function(v)irr(m,v)))
  out<-data.frame(analysis=an,item=item,r,WAIC=round(m$waic$waic,1),note=note,stringsAsFactors=FALSE)
  write.csv(out,file.path(RES,sprintf("S44_reverse_%s.csv",an)),row.names=FALSE,fileEncoding="UTF-8")
  for(v in intersect(c(REV,MBP),out$cov)){w<-out[out$cov==v,];LOG("%-26s %-40s %.3f (%.3f-%.3f)%s WAIC %.1f",an,v,w$IRR,w$lo,w$hi,if(w$cred)"*" else "",out$WAIC[1])}
  for(v in grep("__(between|within)$",out$cov,value=TRUE)){w<-out[out$cov==v,];LOG("%-26s %-40s %.3f (%.3f-%.3f)%s",an,v,w$IRR,w$lo,w$hi,if(w$cred)"*" else "")}}
REV<-character(0);MBP<-""
summ2<-function(an,item,m,data,note="",vars=MAINV){
  if(is.null(m)){LOG("%s FAILED",an);return(invisible())}
  r<-do.call(rbind,lapply(intersect(vars,rownames(m$summary.fixed)),function(v)irr(m,v)))
  out<-data.frame(analysis=an,item=item,r,WAIC=round(m$waic$waic,1),note=note,stringsAsFactors=FALSE)
  write.csv(out,file.path(RES,sprintf("S45_extra_%s.csv",an)),row.names=FALSE,fileEncoding="UTF-8")
  for(i in seq_len(nrow(out)))LOG("%-14s %-34s %.3f (%.3f-%.3f)%s",an,out$cov[i],out$IRR[i],out$lo[i],out$hi[i],if(out$cred[i])"*" else "")}
WHICH<-Sys.getenv("WHICH",unset="rsr,y1120")
if(grepl("rsr",WHICH)){
  Xb<-apply(as.matrix(DD[,MAINV]),2,function(x)tapply(x,DD$area,mean))[as.character(1:n),];Xb<-scale(Xb,scale=FALSE)
  RSRC<<-list(A=cbind(t(Xb),matrix(0,ncol(Xb),n)),e=rep(0,ncol(Xb)))
  sp<-"f(area,model='bym2',graph=g,scale.model=TRUE,constr=TRUE,hyper=pc,extraconstr=RSRC)"
  summ2("RSR","restricted_spatial_regression",fitX(MAINV,DD,sp=sp),DD,"BYM2 total effect constrained orthogonal to district-mean covariates")}
if(grepl("y1120",WHICH)){
  dy<-DD[DD$year<=2020,];dy$time<-dy$year-min(dy$year)+1;dy$yiid<-dy$time
  summ2("Y2011_2020","no_carried_forward_years",fitX(MAINV,dy),dy,"2011-2020 only; tertiary education carried forward after 2020 excluded")}
if(grepl("bnd",WHICH)){
  DR<-strsplit(Sys.getenv("DROPREG"),"\\|")[[1]];DR<-enc2utf8(DR);stopifnot(length(DR)>0,all(DR%in%DD$fbd_region))
  db<-DD[!DD$fbd_region%in%DR,];gid<-sort(unique(db$area));sub<-G[gid,];nb<-spdep::poly2nb(sub,queen=TRUE)
  iso<-which(spdep::card(nb)==0);if(length(iso)){cc<-sf::st_coordinates(sf::st_centroid(sf::st_geometry(sub)));for(i in iso){d2<-colSums((t(cc)-cc[i,])^2);d2[i]<-Inf;j<-which.min(d2);nb[[i]]<-sort(unique(c(setdiff(nb[[i]],0L),j)));nb[[j]]<-sort(unique(c(setdiff(nb[[j]],0L),i)))}}
  gf<-file.path(RES,"S45_nb_bnd.graph");spdep::nb2INLA(gf,nb);gb<<-inla.read.graph(gf);db$area<-match(db$area,gid)
  summ2("drop_boundary","boundary_change_districts_excluded",fitX(MAINV,db,sp=SPf("gb")),db,paste("districts with boundary changes excluded:",paste(DR,collapse="; ")))}
LOG("done")
