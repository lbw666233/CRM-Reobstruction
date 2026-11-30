source('second_round/R/common_v2.R',encoding='UTF-8')
source(file.path(RUN,'R','nested_pipeline_v2.R'),encoding='UTF-8')
tryCatch({
  v2_init_worker();plan<-readRDS(file.path(DIRS$logs,'fixed_plan_v2.rds'))
  stopifnot(identical(v2_hash(plan$code),V2_STATE$code_hash))
  stopifnot(identical(unname(tools::md5sum(names(plan$source_md5))),unname(plan$source_md5)))
  results<-setNames(lapply(names(plan$specs),function(job){z<-readRDS(file.path(DIRS$models,paste0(job,'_full_pipeline.rds')));stopifnot(identical(z$code,V2_STATE$code_hash));z$value}),names(plan$specs))
  outer<-results[names(results)!='FINAL'];fin<-results$FINAL;tr<-V2_STATE$tr
  stopifnot(identical(fin$train_rows,seq_along(tr$time)),!length(fin$test_rows))
  oof<-setNames(lapply(seq_len(V2_CFG$repeats),function(r){
    these<-Filter(function(z)z$rep==r,outer);alltest<-unlist(lapply(these,`[[`,'test_rows'),use.names=FALSE);stopifnot(identical(sort(alltest),seq_along(tr$time)),!anyDuplicated(alltest))
    nms<-Reduce(intersect,lapply(these,function(z)names(z$predictions)))
    setNames(lapply(nms,function(nm){p<-matrix(NA_real_,length(tr$time),length(TIMES));for(z in these)p[z$test_rows,]<-z$predictions[[nm]];stopifnot(all(is.finite(p)));p}),nms)
  }),paste0('R',seq_len(V2_CFG$repeats)))
  # Final freeze precedes any loading or evaluation of the external cohort.
  frozen<-fin$frozen;frozen$locked_before_external_at<-Sys.time();frozen$protocol<-plan$config
  v2_save(frozen,file.path(DIRS$models,'final_model_before_external.rds'))
  wrappers<-lapply(frozen$models,function(path){w<-readRDS(path)$value;stopifnot(identical(w$training_rows,seq_along(tr$time)));w})
  package<-list(version=2L,models=wrappers,ensembles=frozen$ensembles,best_single=frozen$best_single,times=TIMES,dict=V2_STATE$data$dict,excluded=V2_STATE$data$excluded,training_n=length(tr$time),code=V2_STATE$code,freeze=frozen$locked_before_external_at)
  v2_save(package,file.path(DIRS$models,'ensemble_prediction_bundle_v2.rds'))
  status('Final external evaluation','All 16 training jobs completed; final configurations and weights frozen')
  external<-readRDS(file.path(DIRS$models,'external_input_after_freezing.rds'))
  ep<-lapply(wrappers,function(w)v2_predict_wrapper(w,external))
  ap<-lapply(wrappers,function(w)v2_predict_wrapper(w,tr))
  final<-list(weights=lapply(frozen$ensembles,function(z)z$weights),models=frozen$models,selection=frozen$selection,ensembles=frozen$ensembles,best_single=frozen$best_single,protocol=plan$config)
  bundle<-list(train=tr,external=external,times=TIMES,outer_results=outer,oof=oof,
    external_predictions=v2_apply_ensembles(ep,frozen$ensembles,frozen$best_single),
    apparent_predictions=v2_apply_ensembles(ap,frozen$ensembles,frozen$best_single),
    final=final,dict=V2_STATE$data$dict,frozen=frozen)
  v2_save(bundle,file.path(DIRS$models,'analysis_bundle_v2.rds'))
  source(file.path(RUN,'R','inference_reports_v2.R'),encoding='UTF-8')
  v2_write_reports(bundle)
  source(file.path(RUN,'R','delivery_v2.R'),encoding='UTF-8')
  v2_delivery(bundle)
  stopifnot(identical(unname(tools::md5sum(names(plan$source_md5))),unname(plan$source_md5)))
  write_utf8(capture.output(sessionInfo()),file.path(DIRS$logs,'final_session_info_v2.txt'))
  status('All complete','Repeated nested validation, final 400-patient models, external evaluation, available intervals and reports saved',done=16,total=16,state='All complete')
  cat('FINALIZE_SUCCESS\n')
},error=function(e){status('Result assembly failed',conditionMessage(e),state='failed');write_utf8(c(conditionMessage(e),capture.output(traceback())),file.path(DIRS$logs,'finalization_error.txt'));stop(e)})

