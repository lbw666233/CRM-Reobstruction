# Complete learning procedure; outer test outcomes are never consulted here.
v2_init_worker <- function() {
  v2_load_modules()
  z<-readRDS(file.path(DIRS$models,'development_input_checked.rds'))
  V2_STATE<<-new.env(parent=emptyenv());V2_STATE$data<-z;V2_STATE$tr<-z$train
  V2_STATE$data_hash<-v2_hash(z[c('train','groups','dict')])
  V2_STATE$code<-v2_code_signature();V2_STATE$code_hash<-v2_hash(V2_STATE$code)
  V2_STATE$cache_root<-file.path(RUN,'checkpoints',paste0(if(V2_SMOKE)'smoke_'else'full_',V2_STATE$code_hash))
  V2_STATE$contexts<-new.env(parent=emptyenv());V2_STATE$hits<-0L;V2_STATE$new<-0L
  invisible(TRUE)
}
v2_cache_read <- function(path,key) {
  if(!file.exists(path))return(NULL)
  z<-tryCatch(readRDS(path),error=function(e)NULL)
  if(!is.list(z)||!identical(z$key,key))return(NULL)
  V2_STATE$hits<-V2_STATE$hits+1L;z$value
}
v2_cache_save <- function(value,path,key) {
  V2_STATE$new<-V2_STATE$new+1L
  v2_save(list(key=key,value=value,code=V2_STATE$code_hash,saved_at=Sys.time()),path)
  value
}
v2_export_context <- function(z,job) {
  target<-file.path(DIRS$tables,'training_selection_details',z$key);dir.create(target,recursive=TRUE,showWarnings=FALSE)
  if(file.exists(file.path(target,'export_complete.txt')))return(invisible(NULL))
  write_table(data.frame(job=job,modality=z$modality,training_n=length(z$rows),cutoff=z$cutoff,seed=z$seed,context_key=z$key,training_signature=z$training_signature),file.path(target,'training_context_signature.csv'))
  write_table(data.frame(id=V2_STATE$tr$id[z$rows],row=z$rows),file.path(target,'private_selection_patient_rows.csv'))
  write_table(data.frame(feature=z$prep$keep,mean=z$prep$center,sd=z$prep$scale),file.path(target,'standardization_parameters.csv'))
  write_table(z$prep$removed,file.path(target,'preprocessing_exclusions.csv'))
  write_table(z$screen$registry,file.path(target,'selection_method_log.csv'))
  write_table(z$screen$rankings,file.path(target,'feature_rankings.csv'))
  signatures<-vapply(z$routes,function(x)paste(x,collapse='|'),character(1))
  write_table(data.frame(route=names(z$routes),features=lengths(z$routes),same_features_as=names(z$routes)[match(signatures,signatures)],status=ifelse(lengths(z$routes)>0,'available','empty')),file.path(target,'selection_routes.csv'))
  long<-do.call(rbind,lapply(names(z$routes),function(nm){fs<-z$routes[[nm]];if(!length(fs))return(NULL);data.frame(route=nm,feature=fs)}))
  if(!is.null(long))write_table(long,file.path(target,'candidate_feature_lists.csv'))
  write_utf8('Complete EN paths, Boruta diagnostics and route combinations are retained in the preprocessing-selection RDS checkpoint with the same key.',file.path(target,'export_complete.txt'))
}
v2_context <- function(rows,modality,cutoff=.90,job='main') {
  rows<-sort(as.integer(rows));seed<-v2_seed(list('screen',rows,modality,cutoff,V2_CFG$screening_profile,SEED))
  tr<-V2_STATE$tr
  training_signature<-v2_hash(list(rows,tr[[modality]][rows,,drop=FALSE],tr$time[rows],tr$event[rows],V2_STATE$data$groups[[modality]]))
  key<-v2_hash(list('context',training_signature,V2_STATE$code_hash,rows,modality,cutoff,V2_CFG$screening_profile,seed))
  if(exists(key,envir=V2_STATE$contexts,inherits=FALSE))return(get(key,envir=V2_STATE$contexts))
  path<-file.path(V2_STATE$cache_root,'preprocessing_selection',paste0(key,'.rds'));z<-v2_cache_read(path,key)
  if(is.null(z)){
    v2_pause(job);status('Training-subset preprocessing and expanded selection',paste(modality,'n=',length(rows),'correlation_cutoff=',cutoff),job)
    tr<-V2_STATE$tr;groups<-V2_STATE$data$groups[[modality]]
    pp<-prep_fit(tr[[modality]][rows,,drop=FALSE],modality,groups,cutoff=cutoff)
    xx<-prep_apply(pp,tr[[modality]][rows,,drop=FALSE])
    sc<-v2_screen(xx,tr$time[rows],tr$event[rows],groups[colnames(xx)],modality,seed,THREADS_PER_TASK,profile=V2_CFG$screening_profile)
    stopifnot(is.list(sc$routes),!is.null(names(sc$routes)),!anyDuplicated(names(sc$routes)))
    sc$routes<-lapply(sc$routes,function(fs)sort(intersect(fs,colnames(xx))))
    z<-list(key=key,training_signature=training_signature,rows=rows,modality=modality,cutoff=cutoff,seed=seed,prep=pp,screen=sc,routes=sc$routes)
    v2_cache_save(z,path,key)
  }
  v2_export_context(z,job)
  # Keep prepared matrices in RAM only, shared by all configurations for this training subset.
  z$x<-prep_apply(z$prep,V2_STATE$tr[[modality]])
  assign(key,z,envir=V2_STATE$contexts);z
}
v2_candidate <- function(modality,route,id,params,cutoff=.90) list(modality=modality,route=route,id=id,params=params,cutoff=cutoff)
v2_fold_eval <- function(cand,learn,valid,job) {
  stopifnot(!length(intersect(learn,valid)),!anyDuplicated(learn),!anyDuplicated(valid))
  tr<-V2_STATE$tr;ctx<-v2_context(learn,cand$modality,cand$cutoff,job)
  fs<-ctx$routes[[cand$route]]
  if(!length(fs))return(list(ok=FALSE,error='No variables selected in this training subset',seconds=0,p=0L,cache_path=NA_character_))
  seed<-v2_seed(list('fit',ctx$key,fs,cand$id,cand$params,SEED))
  key<-v2_hash(list('prediction',ctx$key,fs,cand$id,cand$params,seed,sort(valid),V2_STATE$code_hash))
  path<-file.path(V2_STATE$cache_root,'candidate_fold_predictions',paste0(key,'.rds'));z<-v2_cache_read(path,key)
  if(is.null(z)){
    v2_pause(job)
    z<-v2_capture({
      if(cand$id%in%c('Cox','AFT')&&length(fs)>floor(sum(tr$event[learn])/3))stop('Unpenalized parameter count exceeds training events/3: ineligible')
      fit<-fit_surv_model(cand$id,ctx$x[learn,fs,drop=FALSE],tr$time[learn],tr$event[learn],cand$params,seed,THREADS_PER_TASK)
      s<-predict_surv_model(fit,ctx$x[valid,fs,drop=FALSE],TIMES)
      met<-evaluate_pred(s,tr$time[valid],tr$event[valid],TIMES,censor_fit(tr$time[learn],tr$event[learn]))
      if(!is.finite(met$IBS))stop('IBS unavailable')
      list(pred=s,metrics=met,train_rows=learn,valid_rows=valid,features=fs,seed=seed)
    })
    if(z$ok&&any(grepl('did not converge|ran out of iterations|may be infinite|failed to converge',z$warnings,ignore.case=TRUE))){z$ok<-FALSE;z$error<-'Convergence or infinite-coefficient warning: candidate excluded'}
    z$p<-length(fs);z$key<-key;v2_cache_save(z,path,key)
  }
  z$cache_path<-path;z
}
v2_cv_eval <- function(cand,rows,folds,job) {
  stopifnot(length(rows)==length(folds),!anyDuplicated(rows),setequal(unique(folds),seq_len(V2_CFG$inner_k)))
  ans<-lapply(sort(unique(folds)),function(k)v2_fold_eval(cand,rows[folds!=k],rows[folds==k],job))
  good<-vapply(ans,function(z)isTRUE(z$ok),logical(1))
  met<-if(all(good))do.call(rbind,lapply(ans,function(z)v2_metric_row(z$value$metrics)))else NULL
  n<-as.numeric(table(folds));avg<-if(all(good))as.list(colSums(met*n)/sum(n))else as.list(setNames(rep(NA_real_,6),c('IBS','C_index','AUC_12','AUC_36','Brier_12','Brier_36')))
  list(ok=all(good),metrics=avg,fold_metrics=met,p=mean(vapply(ans,`[[`,numeric(1),'p')),
       seconds=sum(vapply(ans,`[[`,numeric(1),'seconds')),paths=vapply(ans,`[[`,character(1),'cache_path'),
       errors=paste(unique(vapply(ans[!good],function(z)z$error,character(1))),collapse=' | '))
}
v2_cv_predictions <- function(record,rows) {
  pp<-matrix(NA_real_,length(rows),length(TIMES))
  for(path in record$result$paths){z<-readRDS(path)$value;stopifnot(z$ok);ix<-match(z$value$valid_rows,rows);stopifnot(!anyNA(ix));pp[ix,]<-z$value$pred}
  stopifnot(all(is.finite(pp)));pp
}
v2_search_modality <- function(rows,folds,modality,job) {
  ids<-model_catalog()$id[model_catalog()$available]
  if(V2_SMOKE)ids<-c('EN','RSF','XGB_AFT')
  contexts<-lapply(sort(unique(folds)),function(k)v2_context(rows[folds!=k],modality,.90,job))
  routes<-Reduce(union,lapply(contexts,function(z)names(z$routes)))
  routes<-routes[vapply(routes,function(r)all(vapply(contexts,function(z)length(z$routes[[r]])>0L,logical(1))),logical(1))]
  if(V2_SMOKE)routes<-head(routes,3)
  if(!length(routes))stop('No selection route is eligible in every inner training subset: ',modality)
  skey<-v2_hash(list('search',V2_STATE$data_hash,V2_STATE$code_hash,rows,folds,modality,V2_CFG))
  spath<-file.path(V2_STATE$cache_root,'search_summaries',paste0(skey,'.rds'))
  search<-v2_cache_read(spath,skey);if(is.null(search))search<-list(records=list())
  outdir<-file.path(DIRS$tables,job);dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  n_events<-min(vapply(contexts,function(z)sum(V2_STATE$tr$event[z$rows]),numeric(1)))
  getp<-function(route)max(1L,as.integer(median(vapply(contexts,function(z)length(z$routes[[route]]),integer(1)))))
  table_records<-function(){
    if(!length(search$records))return(data.frame())
    do.call(rbind,lapply(names(search$records),function(key){z<-search$records[[key]];cbind(data.frame(key=key,modality=modality,route=z$candidate$route,model=z$candidate$id,cutoff=z$candidate$cutoff,stage=z$stage,p=z$result$p,status=if(z$result$ok)'completed'else'failed',seconds=z$result$seconds,parameters=jsonlite::toJSON(z$candidate$params,auto_unbox=TRUE),note=z$result$errors),as.data.frame(z$result$metrics))}))
  }
  evaluate<-function(cand,stage,total=0L){
    key<-v2_hash(cand);if(!is.null(search$records[[key]]))return(invisible(NULL))
    rr<-v2_cv_eval(cand,rows,folds,job);search$records[[key]]<<-list(candidate=cand,result=rr,stage=stage)
    n<-length(search$records)
    if(n%%15L==0L){v2_cache_save(search,spath,skey);write_table(table_records(),file.path(outdir,paste0(modality,'_current_search_results.csv')));status(stage,paste(modality,cand$id,cand$route,'Evaluated',n,'configurations x',length(unique(folds)),'inner_folds'),job,n,total);gc(verbose=FALSE)}
    invisible(NULL)
  }
  status('Initial candidate-library check',paste(modality,length(routes),'nonempty routes x',length(ids),'model families; at most two representative settings per route'),job)
  for(route in routes)for(id in ids){
    gr<-v2_model_grid(id,getp(route),n_events,'representative',seed=v2_seed(list(modality,route,id)),budget=2L)
    for(par in head(gr,if(V2_SMOKE)1L else 2L))evaluate(v2_candidate(modality,route,id,par),'Initial candidate-library check',length(routes)*length(ids)*2L)
  }
  ranking<-function(id){tab<-table_records();tab<-tab[tab$model==id&tab$status=='completed'&is.finite(tab$IBS),,drop=FALSE];tab[order(tab$IBS,tab$p,tab$key),,drop=FALSE]}
  status('Coarse inner-CV search',paste(modality,'per family, at most',V2_CFG$coarse_routes,'routes; expanding correlation cutoffs and parameters'),job)
  for(id in ids){
    rr<-ranking(id);selected<-head(unique(rr$route),V2_CFG$coarse_routes)
    for(route in selected){
      gr<-v2_model_grid(id,getp(route),n_events,'coarse',seed=v2_seed(list('coarse',modality,route,id,SEED)),budget=V2_CFG$coarse_budget)
      for(i in seq_along(gr)){
        cutoff<-if(modality=='clinical').90 else V2_CFG$correlation_cutoffs[(i-1L)%%length(V2_CFG$correlation_cutoffs)+1L]
        evaluate(v2_candidate(modality,route,id,gr[[i]],cutoff),'Coarse inner-CV search')
      }
    }
  }
  status('Fine inner-CV search',paste(modality,'per family, at most',V2_CFG$fine_routes,'routes, each with',V2_CFG$fine_budget,'joint parameter configurations'),job)
  for(id in ids){
    rr<-ranking(id);selected<-head(unique(rr$route),V2_CFG$fine_routes)
    for(route in selected){
      br<-rr[rr$route==route,,drop=FALSE][1,];best<-search$records[[br$key]]$candidate
      gr<-v2_model_grid(id,getp(route),n_events,'fine',best=best$params,seed=v2_seed(list('fine',modality,route,id,SEED)),budget=V2_CFG$fine_budget)
      for(i in seq_along(gr)){
        cutoff<-if(modality=='clinical'||i%%4L!=0L)best$cutoff else V2_CFG$correlation_cutoffs[(i%/%4L-1L)%%length(V2_CFG$correlation_cutoffs)+1L]
        evaluate(v2_candidate(modality,route,id,gr[[i]],cutoff),'Fine inner-CV search')
      }
    }
  }
  tab<-table_records();v2_cache_save(search,spath,skey);write_table(tab,file.path(outdir,paste0(modality,'_full_search_results.csv')))
  list(search=search,table=tab,rows=rows,folds=folds,modality=modality)
}
v2_refit <- function(cand,rows,job) {
  ctx<-v2_context(rows,cand$modality,cand$cutoff,job);fs<-ctx$routes[[cand$route]]
  if(!length(fs))stop('Selection on the complete training subset is empty: ',cand$route)
  tr<-V2_STATE$tr
  if(cand$id%in%c('Cox','AFT')&&length(fs)>floor(sum(tr$event[rows])/3))stop('Unpenalized dimension exceeds full-training events/3')
  seed<-v2_seed(list('fit',ctx$key,fs,cand$id,cand$params,SEED))
  key<-v2_hash(list('refit',ctx$key,fs,cand$id,cand$params,seed,V2_STATE$code_hash))
  path<-file.path(V2_STATE$cache_root,'fitted_models',paste0(key,'.rds'));w<-v2_cache_read(path,key)
  if(is.null(w)){
    ans<-v2_capture(fit_surv_model(cand$id,ctx$x[rows,fs,drop=FALSE],tr$time[rows],tr$event[rows],cand$params,seed,THREADS_PER_TASK))
    if(!ans$ok)stop(ans$error)
    if(any(grepl('did not converge|ran out of iterations|may be infinite|failed to converge',ans$warnings,ignore.case=TRUE)))stop('Final fit did not converge')
    w<-list(modality=cand$modality,prep=ctx$prep,features=fs,fit=ans$value,params=cand$params,route=cand$route,training_rows=rows,seed=seed,context_key=ctx$key)
    v2_cache_save(w,path,key)
  }
  # Verify the saved model can produce valid probabilities before accepting it.
  ma_valid_survival(v2_predict_wrapper(w,tr,head(rows,5)),min(5L,length(rows)),TIMES)
  list(path=path,wrapper=w)
}
v2_select_bases <- function(sr,job) {
  tab<-sr$table;selected<-list();selection<-list()
  for(id in unique(tab$model)){
    rr<-tab[tab$model==id&tab$status=='completed'&is.finite(tab$IBS),,drop=FALSE];rr<-rr[order(rr$IBS,rr$p,rr$key),,drop=FALSE]
    if(!nrow(rr))next
    for(i in seq_len(min(nrow(rr),20L))){
      rec<-sr$search$records[[rr$key[i]]];fit<-v2_capture(v2_refit(rec$candidate,sr$rows,job))
      if(!fit$ok)next
      name<-paste(sr$modality,id,sep='__')
      selected[[name]]<-list(model_path=fit$value$path,oof=v2_cv_predictions(rec,sr$rows),candidate=rec$candidate,record=rec)
      selection[[name]]<-cbind(data.frame(component=name,refit_rank=i,final_p=length(fit$value$wrapper$features)),rr[i,,drop=FALSE]);break
    }
  }
  if(!length(selected))stop('All base-model fits failed: ',sr$modality)
  list(bases=selected,selection=do.call(rbind,selection))
}
v2_joint_matrices <- function(rows,valid,clinical_cand,radiomics_cand,job) {
  cc<-v2_context(rows,'clinical',clinical_cand$cutoff,job);rc<-v2_context(rows,'radiomics',radiomics_cand$cutoff,job)
  cf<-cc$routes[[clinical_cand$route]];rf<-rc$routes[[radiomics_cand$route]]
  if(!length(cf)||!length(rf))stop('One modality has an empty joint-EN selection route')
  list(x=cbind(cc$x[rows,cf,drop=FALSE],rc$x[rows,rf,drop=FALSE]),newx=cbind(cc$x[valid,cf,drop=FALSE],rc$x[valid,rf,drop=FALSE]),
       preps=list(clinical=cc$prep,radiomics=rc$prep),features=list(clinical=cf,radiomics=rf),context_keys=c(cc$key,rc$key))
}
v2_joint_search <- function(bases,rows,folds,job) {
  # The same two selected feature-selection RULES are refitted independently in each inner training subset.
  get_candidate<-function(modality){nms<-names(bases);pref<-paste(modality,'EN',sep='__');if(pref%in%nms)return(bases[[pref]]$candidate);nms<-nms[grepl(paste0('^',modality,'__'),nms)];scores<-vapply(bases[nms],function(z)z$record$result$metrics$IBS,numeric(1));bases[[nms[which.min(scores)]]]$candidate}
  cc<-get_candidate('clinical');rc<-get_candidate('radiomics');tr<-V2_STATE$tr
  contexts<-lapply(sort(unique(folds)),function(k)v2_joint_matrices(rows[folds!=k],rows[folds==k],cc,rc,job))
  grid<-ma_grid(alpha=c(0,.05,.2,.5,.8,1),lambda=c(.001,.003,.01,.03,.1,.3))
  if(V2_SMOKE)grid<-head(grid,3)
  results<-list()
  for(i in seq_along(grid)){
    par<-grid[[i]];pred<-matrix(NA_real_,length(rows),length(TIMES));metrics<-list();ok<-TRUE
    for(k in seq_along(contexts)){
      m<-contexts[[k]];learn<-rows[folds!=k];valid<-rows[folds==k]
      seed<-v2_seed(list('joint',m$context_keys,m$features,par,SEED))
      key<-v2_hash(list('joint_prediction',V2_STATE$code_hash,m$context_keys,m$features,par,seed,valid))
      path<-file.path(V2_STATE$cache_root,'joint_fold_predictions',paste0(key,'.rds'));ans<-v2_cache_read(path,key)
      if(is.null(ans)){
        ans<-v2_capture({fit<-fit_surv_model('EN',m$x,tr$time[learn],tr$event[learn],par,seed,THREADS_PER_TASK);s<-predict_surv_model(fit,m$newx,TIMES);list(pred=s,metrics=evaluate_pred(s,tr$time[valid],tr$event[valid],TIMES,censor_fit(tr$time[learn],tr$event[learn])))});v2_cache_save(ans,path,key)
      }
      if(!ans$ok){ok<-FALSE;break};pred[folds==k,]<-ans$value$pred;metrics[[k]]<-ans$value$metrics$IBS
    }
    if(ok)results[[length(results)+1L]]<-list(params=par,pred=pred,IBS=weighted.mean(unlist(metrics),as.numeric(table(folds))))
  }
  if(!length(results))stop('All joint-EN candidates failed')
  results<-results[order(vapply(results,`[[`,numeric(1),'IBS'))]
  m<-v2_joint_matrices(rows,head(rows,2),cc,rc,job)
  for(best in results){
    seed<-v2_seed(list('joint',m$context_keys,m$features,best$params,SEED));key<-v2_hash(list('joint_refit',V2_STATE$code_hash,m$context_keys,m$features,best$params,seed))
    path<-file.path(V2_STATE$cache_root,'fitted_models',paste0(key,'.rds'));w<-v2_cache_read(path,key)
    if(is.null(w)){
      fit<-v2_capture(fit_surv_model('EN',m$x,tr$time[rows],tr$event[rows],best$params,seed,THREADS_PER_TASK));if(!fit$ok)next
      w<-list(modality='joint',preps=m$preps,features=m$features,fit=fit$value,training_rows=rows,params=best$params,seed=seed,rules=list(clinical=cc,radiomics=rc));v2_cache_save(w,path,key)
    }
    return(list(model_path=path,oof=best$pred,params=best$params,IBS=best$IBS))
  }
  stop('Joint-EN fitting on the full training subset failed')
}
v2_meta_select <- function(preds,time,event,folds,scope='CRM') {
  if(scope=='CM')preds<-preds[grepl('^clinical__',names(preds))]
  if(scope=='RM')preds<-preds[grepl('^radiomics__',names(preds))]
  scores<-vapply(preds,function(p)evaluate_pred(p,time,event,TIMES)$IBS,numeric(1));ranked<-names(sort(scores))
  sets<-list(all=names(preds),top3=head(ranked,3),top6=head(ranked,6),top10=head(ranked,10))
  if(scope=='CRM')sets$both_modalities<-c(head(ranked[grepl('^clinical__',ranked)],3),head(ranked[grepl('^radiomics__',ranked)],3),'joint__EN')
  signatures<-vapply(sets,function(x)paste(sort(x),collapse='|'),character(1));sets<-sets[!duplicated(signatures)]
  candidates<-list()
  # Meta-level splits tune regularization/combination/calibration inside the outer training sample.
  # These are NOT used as independent performance claims; only the untouched outer fold evaluates the complete procedure.
  for(nm in names(sets))for(lambda in V2_CFG$meta_lambdas)for(caltype in V2_CFG$meta_calibration){
    nms<-sets[[nm]];p<-matrix(NA_real_,length(time),length(TIMES));valid<-TRUE
    for(k in sort(unique(folds))){
      a<-which(folds!=k);b<-which(folds==k)
      ans<-v2_capture({w<-v2_stack(lapply(preds[nms],function(z)z[a,,drop=FALSE]),time[a],event[a],lambda);trainp<-v2_combine(lapply(preds[nms],function(z)z[a,,drop=FALSE]),w);cal<-v2_cal_fit(trainp,time[a],event[a],caltype);v2_cal_apply(v2_combine(lapply(preds[nms],function(z)z[b,,drop=FALSE]),w),cal)})
      if(!ans$ok){valid<-FALSE;break};p[b,]<-ans$value
    }
    if(valid)candidates[[length(candidates)+1L]]<-list(set=nm,names=nms,lambda=lambda,caltype=caltype,IBS=evaluate_pred(p,time,event,TIMES)$IBS)
  }
  if(!length(candidates))stop('All ensemble candidates failed')
  ord<-order(vapply(candidates,`[[`,numeric(1),'IBS'),vapply(candidates,function(z)length(z$names),integer(1)))
  best<-candidates[[ord[1]]];w<-v2_stack(preds[best$names],time,event,best$lambda)
  cal<-v2_cal_fit(v2_combine(preds,w),time,event,best$caltype)
  list(weights=w,calibration=cal,choice=best,comparison=do.call(rbind,lapply(candidates,function(z)data.frame(set=z$set,lambda=z$lambda,calibration=z$caltype,IBS=z$IBS,components=length(z$names)))))
}
v2_apply_ensembles <- function(preds,ensembles,best_single) {
  out<-lapply(ensembles,function(z)v2_cal_apply(v2_combine(preds,z$weights),z$calibration))
  out$JointEN<-preds[['joint__EN']];out$BestSingle<-preds[[best_single]];out
}
v2_run_task <- function(spec) {
  job<-spec$job;v2_pause(job);rows<-sort(as.integer(spec$train_rows));test<-sort(as.integer(spec$test_rows))
  stopifnot(!length(intersect(rows,test)),length(rows)>100,identical(sort(c(rows,test)),seq_along(V2_STATE$tr$time)))
  key<-v2_hash(list('complete_task',V2_STATE$data_hash,V2_STATE$code_hash,rows,test,spec$rep,spec$fold,V2_CFG))
  resultpath<-file.path(DIRS$models,paste0(job,if(V2_SMOKE)'_smoke'else'', '_full_pipeline.rds'))
  old<-v2_cache_read(resultpath,key);if(!is.null(old)){status('Reusing a verified completed checkpoint','Data, folds, parameter rules and code signatures match',job,1,1,'complete');return(resultpath)}
  V2_STATE$contexts<-new.env(parent=emptyenv());start<-Sys.time()
  status('Inner-fold assignment',paste('Outer training',length(rows),'patients; outer holdout',length(test),'patients; three inner folds'),job)
  tr<-V2_STATE$tr;folds<-make_folds(tr$event[rows],V2_CFG$inner_k,v2_seed(list('inner',rows,spec$rep,spec$fold,SEED)))
  taskdir<-file.path(DIRS$tables,job);dir.create(taskdir,recursive=TRUE,showWarnings=FALSE)
  write_table(data.frame(id=tr$id[rows],row=rows,inner_fold=folds),file.path(taskdir,'inner_fold_assignments.csv'))
  cs<-v2_search_modality(rows,folds,'clinical',job);cb<-v2_select_bases(cs,job);rm(cs);gc(verbose=FALSE)
  rs<-v2_search_modality(rows,folds,'radiomics',job);rb<-v2_select_bases(rs,job);rm(rs);gc(verbose=FALSE)
  bases<-c(cb$bases,rb$bases);selection<-rbind(cb$selection,rb$selection)
  status('Joint EN and ensemble learning','Weights, ensemble structure and calibration use only inner OOF predictions from this outer training subset',job)
  joint<-v2_joint_search(bases,rows,folds,job)
  preds<-lapply(bases,`[[`,'oof');preds[['joint__EN']]<-joint$oof
  ensembles<-setNames(lapply(c('CM','RM','CRM'),function(scope)v2_meta_select(preds,tr$time[rows],tr$event[rows],folds,scope)),c('CM','RM','CRM'))
  single_scores<-vapply(preds,function(p)evaluate_pred(p,tr$time[rows],tr$event[rows],TIMES)$IBS,numeric(1));best_single<-names(which.min(single_scores))
  paths<-lapply(bases,`[[`,'model_path');paths[['joint__EN']]<-joint$model_path
  frozen<-list(models=paths,ensembles=ensembles,best_single=best_single,training_rows=rows,inner_folds=folds,selection=selection,joint_params=joint$params,code=V2_STATE$code,data_hash=V2_STATE$data_hash,frozen_at=Sys.time())
  v2_save(frozen,file.path(DIRS$models,paste0(job,if(V2_SMOKE)'_smoke'else'', '_frozen_before_outer_evaluation.rds')))
  outpred<-if(length(test))lapply(paths,function(path)v2_predict_wrapper(readRDS(path)$value,tr,test))else NULL
  out<-if(length(test))v2_apply_ensembles(outpred,ensembles,best_single)else NULL
  if(length(test))for(s in out)evaluate_pred(s,tr$time[test],tr$event[test],TIMES)
  for(nm in names(ensembles))write_table(ensembles[[nm]]$comparison,file.path(taskdir,paste0(nm,'_inner_ensemble_comparison.csv')))
  write_table(selection,file.path(taskdir,'selected_base_models.csv'))
  wtab<-do.call(rbind,lapply(names(ensembles),function(nm)data.frame(ensemble=nm,component=names(ensembles[[nm]]$weights),weight=as.numeric(ensembles[[nm]]$weights),calibration=ensembles[[nm]]$calibration$type)))
  write_table(wtab,file.path(taskdir,'ensemble_weights_calibration.csv'))
  innerpred<-v2_apply_ensembles(preds,ensembles,best_single)
  result<-list(rep=spec$rep,fold=spec$fold,job=job,train_rows=rows,test_rows=test,predictions=out,inner_predictions=innerpred,weights=wtab,selection=selection,frozen=frozen,elapsed_seconds=as.numeric(difftime(Sys.time(),start,units='secs')),cache_hits=V2_STATE$hits,cache_new=V2_STATE$new)
  v2_cache_save(result,resultpath,key)
  status('complete',paste('Pipeline saved; outer predictions: ',length(test),'patients; elapsed',round(result$elapsed_seconds/60,1),'minutes'),job,1,1,'complete')
  V2_STATE$contexts<-new.env(parent=emptyenv());gc(verbose=FALSE);resultpath
}
