ROOT <- normalizePath(getwd(),winslash='/',mustWork=TRUE)
RUN <- file.path(ROOT,'first_round')
LIB <- file.path(RUN,'library')
.libPaths(c(LIB,.libPaths()))
THREADS_PER_TASK <- max(1L,min(4L,as.integer(Sys.getenv('SURV_THREADS_EACH','2'))))
Sys.setenv(OMP_NUM_THREADS=as.character(THREADS_PER_TASK),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
options(stringsAsFactors=FALSE, warn=1, mc.cores=1)
TIMES <- seq(0,36,by=1)
SEED <- 20261116L
DIRS <- list(tables=file.path(RUN,'results','tables'),figs=file.path(RUN,'results','figures'),models=file.path(RUN,'results','models'),logs=file.path(RUN,'logs'))
invisible(lapply(DIRS,dir.create,recursive=TRUE,showWarnings=FALSE))
write_utf8 <- function(x,path) {con<-file(path,'wb');on.exit(close(con));writeBin(charToRaw(enc2utf8(paste(x,collapse='\n'))),con)}
write_table <- function(x,path) {
 con<-file(path,'wb');writeBin(as.raw(c(0xef,0xbb,0xbf)),con);close(con)
 suppressWarnings(write.table(x,path,append=TRUE,sep=',',row.names=FALSE,col.names=TRUE,quote=TRUE,fileEncoding='UTF-8',na=''))
}
atomic_json <- function(obj,path) {
 tmp<-paste0(path,'.tmp.',Sys.getpid());jsonlite::write_json(obj,tmp,auto_unbox=TRUE,pretty=TRUE,na='null')
 file.copy(tmp,path,overwrite=TRUE);unlink(tmp)
}
status <- function(stage,detail='',job='main',done=0,total=0,state='Running') {
 obj<-list(stage=stage,detail=detail,job=job,done=done,total=total,state=state,pid=Sys.getpid(),updated=format(Sys.time(),'%Y-%m-%d %H:%M:%S'))
 atomic_json(obj,file.path(DIRS$logs,paste0('progress_',job,'.json')))
 cat(obj$updated,'[',job,']',stage,detail,'\n');flush.console()
}
read_source <- function(path) read.csv(path,check.names=FALSE,fileEncoding='UTF-8-BOM',stringsAsFactors=FALSE)
load_data <- function() {
 cf<-file.path(ROOT,'development_clinical.csv')
 tr<-read_source(cf); im<-read_source(file.path(ROOT,'development_radiomics.csv'))
 ex<-read_source(file.path(ROOT,'external_clinical.csv')); ei<-read_source(file.path(ROOT,'external_radiomics.csv'))
 keys<-c('ID','event','time','lost_followup','death_status')
 stopifnot(nrow(tr)==400,nrow(ex)==126,all(keys %in% names(im)),all(keys %in% names(ei)))
 for(k in keys) {stopifnot(isTRUE(all.equal(tr[[k]],im[[k]],check.attributes=FALSE)));stopifnot(isTRUE(all.equal(ex[[k]],ei[[k]],check.attributes=FALSE)))}
 excluded<-c(keys,'drug','surgery way','Thrombosis_Site','child_pugh_Score','child_pugh_Grade','MELD_score','Clichy_PI_score','Rotterdam_score','Rotterdam_grade')
 clinical<-setdiff(names(tr),excluded); imaging<-setdiff(names(im),keys)
 stopifnot(setequal(imaging,setdiff(names(ei),keys)),all(clinical %in% names(ex)),all(tr$event %in% 0:1),all(ex$event %in% 0:1),all(tr$time>0),all(ex$time>0))
 catvars<-c('Sex','HTN','Ascites','HE','PathType_Label','Liver cirrhosis','Thrombosis')
 encode<-function(d) {
  xs<-list();groups<-character();desc<-list();j<-0L
  for(v in clinical) {
   if(v=='PathType_Label') {lev<-c('Obstructed HV','Obstructed IVC','Obstructed HV + AHV');stopifnot(all(d[[v]] %in% lev)); values<-lapply(lev[-1],function(l) as.numeric(d[[v]]==l)); labels<-paste0(v,'=',lev[-1])}
   else {values<-list(as.numeric(d[[v]]));labels<-v;if(v %in% catvars)stopifnot(all(d[[v]] %in% 0:1))}
   for(q in seq_along(values)){j<-j+1L;nm<-sprintf('C%03d',j);xs[[nm]]<-values[[q]];groups[nm]<-v;desc[[j]]<-data.frame(feature=nm,original=labels[q],variable=v,kind=if(v %in% catvars)'categorical' else 'continuous')}
  }
  list(x=as.matrix(as.data.frame(xs)),groups=groups,dict=do.call(rbind,desc))
 }
 a<-encode(tr);b<-encode(ex);rx<-as.matrix(im[,imaging]);re<-as.matrix(ei[,imaging]);storage.mode(rx)<-'double';storage.mode(re)<-'double'
 rnames<-sprintf('R%04d',seq_along(imaging));colnames(rx)<-colnames(re)<-rnames
 rd<-data.frame(feature=rnames,original=imaging,variable=imaging,kind=ifelse(grepl('_liver$',imaging),'liver','spleen'))
 stopifnot(all(is.finite(a$x)),all(is.finite(b$x)),all(is.finite(rx)),all(is.finite(re)))
 list(train=list(clinical=a$x,radiomics=rx,time=tr$time,event=tr$event,id=sprintf('DEV_%03d',seq_len(nrow(tr)))),external=list(clinical=b$x,radiomics=re,time=ex$time,event=ex$event,id=sprintf('EXT_%03d',seq_len(nrow(ex)))),groups=list(clinical=a$groups,radiomics=setNames(rnames,rnames)),dict=rbind(a$dict,rd),excluded=excluded,rawclin=tr,rawext=ex,source=c(cf,file.path(ROOT,c('development_radiomics.csv','external_clinical.csv','external_radiomics.csv'))))
}
prep_fit <- function(x,modality,groups=NULL,cutoff=.90) {
 sdv<-apply(x,2,sd);keep<-names(sdv)[is.finite(sdv)&sdv>0];removed<-setdiff(colnames(x),keep);reason<-rep('constant_or_no_variation',length(removed))
 if(modality=='radiomics') {
  prop<-vapply(seq_len(ncol(x)),function(j) max(tabulate(match(x[,j],unique(x[,j]))))/nrow(x),numeric(1));names(prop)<-colnames(x)
  near<-intersect(keep,names(prop)[prop>=.99]);keep<-setdiff(keep,near);removed<-c(removed,near);reason<-c(reason,rep('at_least_99_percent_identical',length(near)))
  if(length(keep)>1) {
   cc<-abs(cor(x[,keep,drop=FALSE]));diag(cc)<-0
   ord<-order(rowMeans(cc),rownames(cc));active<-rep(TRUE,length(keep));chosen<-integer()
   for(j in ord)if(active[j]){chosen<-c(chosen,j);active[which(cc[j,]>=cutoff)]<-FALSE;active[j]<-FALSE}
   retained<-keep[sort(chosen)];drop<-setdiff(keep,retained);removed<-c(removed,drop);reason<-c(reason,rep(paste0('|Pearson r|>=',cutoff,'redundant'),length(drop)));keep<-retained
  }
 }
 mu<-colMeans(x[,keep,drop=FALSE]);s<-apply(x[,keep,drop=FALSE],2,sd)
 # Binary indicator columns retain their original 0/1 coding in clinical models.
 if(modality=='clinical') {binary<-vapply(seq_along(keep),function(j) all(x[,keep[j]] %in% 0:1),logical(1));mu[binary]<-0;s[binary]<-1}
 list(keep=keep,center=mu,scale=s,removed=data.frame(feature=removed,reason=reason),modality=modality,cutoff=cutoff)
}
prep_apply <- function(prep,x) {stopifnot(all(prep$keep %in% colnames(x)));sweep(sweep(x[,prep$keep,drop=FALSE],2,prep$center,'-'),2,prep$scale,'/')}
stratified_split <- function(event,prop=.75,seed=SEED) {set.seed(seed);sort(unlist(lapply(split(seq_along(event),event),function(ii)sample(ii,max(2,floor(length(ii)*prop))))))}
make_folds <- function(event,k=5,seed=SEED) {set.seed(seed);f<-integer(length(event));for(ii in split(seq_along(event),event))f[sample(ii)]<-rep(seq_len(k),length.out=length(ii));f}
censor_fit <- function(time,event) {
 # Reverse KM follows the prodlim/riskRegression/timeROC tie convention:
 # observed events leave the risk set before censorings at the same time.
 fit<-prodlim::prodlim(prodlim::Hist(time,event)~1,reverse=TRUE)
 list(time=as.numeric(fit$time),surv=as.numeric(fit$surv),convention='prodlim reverse-KM')
}
censor_at <- function(g,t,left=FALSE) {
 idx<-findInterval(t,g$time)
 if(left){eq<-idx>0;eq[eq]<-g$time[idx[eq]]==t[eq];idx[eq]<-idx[eq]-1L}
 c(1,as.numeric(g$surv))[idx+1L]
}
censor_diagnostics <- function(time,event,times=TIMES,g=NULL,floor=.05) {
 if(is.null(g))g<-censor_fit(time,event)
 ge<-censor_at(g,time,TRUE)
 do.call(rbind,lapply(times,function(t){
  cases<-event==1 & time<=t;control<-time>t;gt<-censor_at(g,t)
  weights<-c(1/pmax(ge[cases],floor),rep(1/pmax(gt,floor),sum(control)))
  data.frame(time_month=t,G_t=gt,min_G_event_left=if(any(cases))min(ge[cases]) else NA_real_,
   event_n=sum(cases),risk_set_n=sum(control),event_weights_truncated=sum(ge[cases]<floor),
   control_weights_truncated=sum(control)*as.integer(gt<floor),
   total_weights_truncated=sum(ge[cases]<floor)+sum(control)*as.integer(gt<floor),
   max_IPCW_applied=if(length(weights))max(weights) else NA_real_,weight_floor=floor)
 }))
}
ipcw_parts <- function(time,event,times,g=NULL) {
 if(is.null(g))g<-censor_fit(time,event)
 Y<-outer(time,times,'>')*1;W<-matrix(0,length(time),length(times));ge<-pmax(censor_at(g,time,TRUE),.05)
 for(j in seq_along(times)){cases<-time<=times[j]&event==1;control<-time>times[j];W[cases,j]<-1/ge[cases];W[control,j]<-1/pmax(censor_at(g,times[j]),.05)}
 list(y=Y,w=W)
}
integrate_grid <- function(y,times=TIMES) sum(diff(times)*(head(y,-1)+tail(y,-1))/2)/(max(times)-min(times))
evaluate_pred <- function(s,time,event,times=TIMES,g=NULL) {
 if(!is.matrix(s))s<-matrix(s,nrow=length(time));stopifnot(all(dim(s)==c(length(time),length(times))))
 if(any(!is.finite(s))||any(s< -1e-8|s>1+1e-8)||any(apply(s,1,function(v)any(diff(v)>1e-6))))stop('Invalid survival probabilities')
 ip<-ipcw_parts(time,event,times,g);bs<-colMeans(ip$w*(ip$y-s)^2);risk<-1-s[,length(times)]
 ci<-tryCatch(survival::concordance(survival::Surv(time,event)~risk,reverse=TRUE)$concordance,error=function(e)NA_real_)
 auc<-function(t){j<-which.min(abs(times-t));ca<-which(event==1&time<=t);co<-which(time>t);if(!length(ca)||!length(co))return(NA_real_);r<-1-s[,j];wc<-ip$w[ca,j];wn<-ip$w[co,j];m<-outer(r[ca],r[co],'>')+.5*outer(r[ca],r[co],'==');sum(m*outer(wc,wn))/sum(outer(wc,wn))}
 list(IBS=integrate_grid(bs,times),C_index=ci,AUC_12=auc(12),AUC_36=auc(36),Brier_12=bs[which(times==12)],Brier_36=bs[which(times==36)],brier=bs)
}
open_png <- function(path,width=1800,height=1300) png(path,width=width,height=height,res=180,type='cairo',family='sans')
save_workbook <- function(tabs,path) {
 wb<-openxlsx::createWorkbook();for(nm in names(tabs)){openxlsx::addWorksheet(wb,nm);openxlsx::writeData(wb,nm,tabs[[nm]],headerStyle=openxlsx::createStyle(textDecoration='bold',fgFill='#DCE8F2'));openxlsx::freezePane(wb,nm,firstRow=TRUE);openxlsx::setColWidths(wb,nm,cols=seq_len(ncol(tabs[[nm]])),widths='auto')};openxlsx::saveWorkbook(wb,path,overwrite=TRUE)
}
