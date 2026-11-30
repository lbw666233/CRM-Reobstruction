ROOT <- normalizePath(getwd(),winslash='/',mustWork=TRUE)
V1 <- file.path(ROOT,'first_round')
V2 <- file.path(ROOT,'second_round')
SNAP <- file.path(V2,'R','first_round_snapshot')
source(file.path(SNAP,'common.R'),encoding='UTF-8')
source(file.path(SNAP,'screening.R'),encoding='UTF-8')
source(file.path(SNAP,'model_adapters.R'),encoding='UTF-8')
RUN <- V2
DIRS <- list(tables=file.path(RUN,'results','tables'),figs=file.path(RUN,'results','figures'),models=file.path(RUN,'results','models'),logs=file.path(RUN,'logs'))
invisible(lapply(DIRS,dir.create,recursive=TRUE,showWarnings=FALSE))
SEED <- 20261117L
THREADS_PER_TASK <- max(1L,min(4L,as.integer(Sys.getenv('SURV_THREADS_EACH','3'))))
Sys.setenv(OMP_NUM_THREADS=as.character(THREADS_PER_TASK),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
V2_SMOKE <- identical(Sys.getenv('V2_MODE'),'smoke')
V2_CFG <- list(repeats=3L,outer_k=5L,inner_k=3L,seed=SEED,
  primary='IPCW integrated Brier score, months 0-36',
  coarse_routes=3L,coarse_budget=24L,fine_routes=2L,fine_budget=32L,
  correlation_cutoffs=c(.85,.90,.95),
  screening_profile=if(V2_SMOKE)'smoke' else 'expanded',
  meta_lambdas=c(0,.0001,.001,.01),meta_calibration=c('identity','power_hazard'),
  max_workers=8L,threads_each=THREADS_PER_TASK,reserve_memory_gb=6,
  bootstrap=FALSE)
if(V2_SMOKE){V2_CFG$coarse_routes<-1L;V2_CFG$coarse_budget<-2L;V2_CFG$fine_routes<-1L;V2_CFG$fine_budget<-2L;V2_CFG$correlation_cutoffs<-.90}
v2_hash <- function(x) digest::digest(x,algo='xxhash64',serialize=TRUE)
v2_seed <- function(x) as.integer(strtoi(substr(v2_hash(x),1,7),base=16L)+1L)
v2_save <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(path,'.tmp.',Sys.getpid());saveRDS(x,tmp,compress=TRUE)
  if(!file.rename(tmp,path)){if(!file.copy(tmp,path,overwrite=TRUE))stop('Checkpoint write failed: ',path);unlink(tmp)}
  invisible(path)
}
v2_pause <- function(job) {
  flag<-file.path(RUN,'PAUSE.txt')
  while(file.exists(flag)){status('Paused','Remove PAUSE.txt to resume',job,state='Paused');Sys.sleep(5)}
}
v2_code_signature <- function() {
  fs<-file.path(RUN,'R',c('common_v2.R','nested_pipeline_v2.R','search_space_v2.R','model_adapters_v2.R'))
  fs<-c(fs,file.path(SNAP,c('common.R','screening.R','model_adapters.R')))
  stopifnot(all(file.exists(fs)))
  pk<-c('survival','glmnet','CoxBoost','ranger','gbm','xgboost','mboost','survivalsvm','prodlim','digest')
  list(files=setNames(unname(tools::md5sum(fs)),basename(fs)),
       packages=setNames(vapply(pk,function(x)as.character(utils::packageVersion(x)),character(1)),pk),R=R.version.string,threads=THREADS_PER_TASK)
}
v2_load_modules <- function() {
  source(file.path(RUN,'R','model_adapters_v2.R'),encoding='UTF-8',local=.GlobalEnv)
  source(file.path(RUN,'R','search_space_v2.R'),encoding='UTF-8',local=.GlobalEnv)
  invisible(model_catalog())
}
v2_metric_row <- function(m) as.data.frame(m[c('IBS','C_index','AUC_12','AUC_36','Brier_12','Brier_36')])
v2_capture <- function(expr) {
  warnings<-character();start<-Sys.time()
  value<-tryCatch(withCallingHandlers(expr,warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
  list(ok=!inherits(value,'error'),value=if(!inherits(value,'error'))value else NULL,
       error=if(inherits(value,'error'))conditionMessage(value)else'',warnings=unique(warnings),
       seconds=as.numeric(difftime(Sys.time(),start,units='secs')))
}
v2_atomic_status <- status
v2_resource <- function() {
  z<-tryCatch(jsonlite::read_json(file.path(DIRS$logs,'resource_status.json'),simplifyVector=TRUE),error=function(e)list())
  f<-suppressWarnings(as.numeric(z$free_gb));stamp<-tryCatch(as.POSIXct(z$updated),error=function(e)as.POSIXct(NA))
  fresh<-length(stamp)==1L&&!is.na(stamp)&&as.numeric(difftime(Sys.time(),stamp,units='secs'))<=60
  if(length(f)!=1L||!is.finite(f)||!fresh)f<-NA_real_
  list(free_gb=f,total_gb=z$total_gb,fresh=fresh)
}
v2_predict_wrapper <- function(w,data,rows=seq_along(data$time),times=TIMES) {
  if(w$modality=='joint'){
    x<-do.call(cbind,lapply(c('clinical','radiomics'),function(m)prep_apply(w$preps[[m]],data[[m]][rows,,drop=FALSE])[,w$features[[m]],drop=FALSE]))
  }else x<-prep_apply(w$prep,data[[w$modality]][rows,,drop=FALSE])[,w$features,drop=FALSE]
  predict_surv_model(w$fit,x,times)
}
v2_simplex <- function(v) {u<-sort(v,decreasing=TRUE);cs<-cumsum(u)-1;rho<-max(which(u-cs/seq_along(u)>0));pmax(v-cs[rho]/rho,0)}
v2_stack <- function(preds,time,event,lambda=0) {
  stopifnot(length(preds)>0)
  if(length(preds)==1L)return(setNames(1,names(preds)))
  ip<-ipcw_parts(time,event,TIMES);dt<-diff(TIMES);tw<-c(dt[1]/2,(head(dt,-1)+tail(dt,-1))/2,tail(dt,1)/2)/diff(range(TIMES))
  ww<-as.vector(sweep(ip$w,2,tw,'*'));y<-as.vector(ip$y)
  X<-vapply(preds,as.vector,numeric(length(y)));X<-matrix(X,nrow=length(y),dimnames=list(NULL,names(preds)))
  A<-crossprod(X,ww*X)/length(time)+diag(lambda,ncol(X));b<-as.numeric(crossprod(X,ww*y))/length(time)+lambda/ncol(X)
  L<-max(eigen(A,symmetric=TRUE,only.values=TRUE)$values)*2+1e-12
  w<-rep(1/ncol(X),ncol(X));for(i in seq_len(8000L)){nw<-v2_simplex(w-as.numeric(2*A%*%w-2*b)/L);if(max(abs(nw-w))<1e-9){w<-nw;break};w<-nw}
  w[w<1e-7]<-0;setNames(as.numeric(w/sum(w)),names(preds))
}
v2_combine <- function(preds,w) {
  stopifnot(all(names(w)%in%names(preds)),all(is.finite(w)),abs(sum(w)-1)<1e-6)
  Reduce('+',Map(function(p,a)p*a,preds[names(w)],as.list(w)))
}
v2_cal_apply <- function(s,cal) {
  if(is.null(cal)||identical(cal$type,'identity'))return(s)
  h<--log(pmax(s,1e-12));z<-exp(-exp(cal$log_a)*h^exp(cal$log_b));z[,TIMES==0]<-1;z
}
v2_cal_fit <- function(s,time,event,type='identity') {
  if(type=='identity')return(list(type='identity'))
  ip<-ipcw_parts(time,event,TIMES)
  obj<-function(theta){ss<-v2_cal_apply(s,list(type='power_hazard',log_a=theta[1],log_b=theta[2]));integrate_grid(colMeans(ip$w*(ip$y-ss)^2),TIMES)+.0001*sum(theta^2)}
  z<-stats::optim(c(0,0),obj,method='L-BFGS-B',lower=log(c(.25,.5)),upper=log(c(4,2)),control=list(maxit=200))
  if(z$convergence!=0L||any(!is.finite(z$par)))stop('Development-only hazard recalibration failed')
  list(type='power_hazard',log_a=z$par[1],log_b=z$par[2],objective=z$value)
}
