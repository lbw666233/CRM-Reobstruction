# Supplementary version 2 delivery. Read-only evaluation/export of fitted objects.
# Requires common_v2.R; never trains, tunes, or automatically reads external CSVs.

v2d_unwrap <- function(path) {
  z<-readRDS(path)
  if(is.list(z)&&all(c('key','value','code') %in% names(z)))z<-z$value
  if(!is.list(z)||is.null(z$features)||is.null(z$fit))stop('Invalid base-model file: ',path)
  z
}

v2d_features <- function(w,component,dict,task='FINAL',weight=NA_real_) {
  fs<-if(identical(w$modality,'joint'))unlist(w$features,use.names=FALSE) else w$features
  modality<-if(identical(w$modality,'joint'))rep(names(w$features),lengths(w$features)) else rep(w$modality,length(fs))
  if(!length(fs))stop('Base model has no input features: ',component)
  j<-match(fs,dict$feature)
  if(anyNA(j))stop('Feature dictionary is missing model features: ',paste(fs[is.na(j)],collapse=', '))
  data.frame(job=task,base_model=component,model_family=w$fit$id,modality=modality,feature_code=fs,
    original_feature=dict$original[j],original_variable=dict$variable[j],variable_type=dict$kind[j],CRM_weight=weight,
    meaning='Inputs to a frozen base model; not equivalent to nonzero coefficients or causal contributions',check.names=FALSE)
}

v2d_calibration <- function(ensembles) {
  do.call(rbind,lapply(names(ensembles),function(nm) {
    e<-ensembles[[nm]];cal<-e$calibration;choice<-e$choice
    data.frame(ensemble=nm,combination_name=if(is.null(choice$set))NA_character_ else choice$set,
      weight_regularization=if(is.null(choice$lambda))NA_real_ else choice$lambda,
      calibration_type=if(is.null(cal$type))'identity' else cal$type,
      log_a=if(is.null(cal$log_a))NA_real_ else cal$log_a,log_b=if(is.null(cal$log_b))NA_real_ else cal$log_b,
      a=if(is.null(cal$log_a))1 else exp(cal$log_a),b=if(is.null(cal$log_b))1 else exp(cal$log_b),
      positive_components=sum(e$weights>0),component_count=length(e$weights),
      inner_tuning_IBS=if(is.null(choice$IBS))NA_real_ else choice$IBS,
      calibration_formula=if(identical(cal$type,'power_hazard'))'S_cal(t)=exp[-a*(-log(S_weighted(t)))^b]; S=1 at t=0' else 'S_cal(t)=S_weighted(t)',
      notes='Inner scores support development choices only and are not independent validation; parameters are learned within the final development cohort',check.names=FALSE)
  }))
}

v2d_frequency <- function(features,dict,tasks,original=FALSE) {
  key<-if(original)'original_variable' else 'feature_code'
  universe<-if(original)unique(dict$variable) else unique(dict$feature)
  present<-unique(features[,c('job',key),drop=FALSE]);counts<-table(factor(present[[key]],levels=universe))
  d<-data.frame(id=universe,selected_outer_jobs=as.integer(counts),total_outer_jobs=length(tasks),selection_proportion=as.numeric(counts)/length(tasks),check.names=FALSE)
  if(original) {
    names(d)[1]<-'original_variable';j<-match(d$original_variable,dict$variable);d$variable_type<-dict$kind[j]
  } else {
    names(d)[1]<-'feature_code';j<-match(d$feature_code,dict$feature);d$original_feature<-dict$original[j];d$original_variable<-dict$variable[j];d$variable_type<-dict$kind[j]
  }
  d$notes<-'Count once per task if any positive-weight CRM component contains the input; overlapping repeats/folds support descriptive stability only, without confidence intervals'
  d[order(-d$selected_outer_jobs,d[[1]]),,drop=FALSE]
}

# Bounded post-processing only: extract exactly the former serial fields. This
# function has no project/global dependencies, so PSOCK workers use base R only.
v2d_extract_cache_rows <- function(paths) {
  rows<-lapply(paths,function(path) {
    z<-tryCatch(readRDS(path)$value,error=function(e)stop('Failed to read candidate cache: ',path,'；',conditionMessage(e),call.=FALSE))
    reason<-if(is.null(z$error))'' else z$error
    prefit<-grepl('^Unpenalized parameter count exceeds training events/3: ineligible',reason)
    data.frame(cache_file=path,fit_attempt_succeeded=isTRUE(z$ok),recorded_seconds=if(is.null(z$seconds))NA_real_ else z$seconds,
      excluded_before_fitting=prefit,fit_interface_entered=!prefit,reason=reason,
      warnings=if(is.null(z$warnings))'' else paste(z$warnings,collapse=' | '),check.names=FALSE)
  })
  if(length(rows))do.call(rbind,rows) else data.frame(notes='No cache',check.names=FALSE)
}

v2d_read_cache_parallel <- function(allpaths,code_hash,workers=6L,block_size=2000L,
                                   checkpoint_dir=file.path(DIRS$logs,'delivery_checkpoints')) {
  allpaths<-as.character(allpaths)
  if(!length(allpaths))return(v2d_extract_cache_rows(allpaths))
  if(length(code_hash)!=1L||!nzchar(code_hash)||anyNA(allpaths)||any(!nzchar(allpaths)))stop('Invalid delivery-summary cache key or path')
  workers<-min(6L,max(1L,as.integer(workers)));block_size<-max(1L,as.integer(block_size))
  version<-'delivery-cache-extract-v1-20261118'
  dir.create(checkpoint_dir,recursive=TRUE,showWarnings=FALSE)
  index<-split(seq_along(allpaths),ceiling(seq_along(allpaths)/block_size))
  jobs<-lapply(seq_along(index),function(i) {
    paths<-allpaths[index[[i]]]
    key<-digest::digest(list(version=version,code_hash=code_hash,paths=paths),algo='xxhash64',serialize=TRUE)
    list(index=i,paths=paths,key=key,code_hash=code_hash,version=version,
      path=file.path(checkpoint_dir,paste0('summary_chunk_',key,'.rds')),
      log_path=file.path(checkpoint_dir,paste0('summary_chunk_',key,'_complete.txt')))
  })
  valid_block<-function(z,job) {
    is.list(z)&&identical(z$key,job$key)&&identical(z$version,version)&&identical(z$code_hash,code_hash)&&
      is.data.frame(z$data)&&identical(as.character(z$data$cache_file),job$paths)
  }
  results<-vector('list',length(jobs));pending<-list();reused<-0L
  log<-function(message) {
    line<-paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),message)
    con<-file(file.path(checkpoint_dir,'delivery_progress.txt'),open='at',encoding='UTF-8')
    tryCatch(writeLines(line,con),finally=close(con));cat(line,'\n');flush.console()
  }
  for(job in jobs) {
    if(file.exists(job$path)) {
      z<-tryCatch(readRDS(job$path),error=function(e)stop('Failed to read delivery checkpoint: ',job$path,'；',conditionMessage(e),call.=FALSE))
      if(!valid_block(z,job))stop('Delivery checkpoint signature or order mismatch: ',job$path)
      results[[job$index]]<-z$data;reused<-reused+1L
    } else pending[[length(pending)+1L]]<-job
  }
  log(paste0('Total candidate caches: ',length(allpaths),'; divided into ',length(jobs),' blocks; reused ',reused,' blocks; awaiting read ',length(pending),' blocks'))
  if(length(pending)) {
    vars<-c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','RCPP_PARALLEL_NUM_THREADS')
    old<-Sys.getenv(vars,unset=NA_character_)
    do.call(Sys.setenv,as.list(stats::setNames(rep('1',length(vars)),vars)))
    on.exit({for(i in seq_along(vars))if(is.na(old[i]))Sys.unsetenv(vars[i]) else do.call(Sys.setenv,stats::setNames(list(old[i]),vars[i]))},add=TRUE)
    cluster<-parallel::makePSOCKcluster(min(workers,length(pending)),useXDR=FALSE,
      rscript_args='--vanilla',setup_timeout=30,timeout=900,
      outfile=file.path(checkpoint_dir,'parallel_read_log.txt'))
    on.exit(parallel::stopCluster(cluster),add=TRUE)
    parallel::clusterCall(cluster,function() {
            Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',RCPP_PARALLEL_NUM_THREADS='1')
      invisible(TRUE)
    })
    # Batches bound memory and expose progress without waiting for every block.
    batches<-split(pending,ceiling(seq_along(pending)/length(cluster)))
    for(batch in batches) {
      completed<-parallel::parLapplyLB(cluster,batch,function(job,extractor) {
        data<-extractor(job$paths)
        if(!identical(as.character(data$cache_file),job$paths))stop('Parallel reading changed the file order')
        value<-list(key=job$key,version=job$version,code_hash=job$code_hash,data=data,completed_at=Sys.time())
        tmp<-paste0(job$path,'.tmp-',Sys.getpid())
        on.exit(if(file.exists(tmp))unlink(tmp),add=TRUE)
        saveRDS(value,tmp,compress=TRUE)
        if(!file.rename(tmp,job$path))stop('Failed to write delivery block checkpoint: ',job$path)
        writeLines(enc2utf8(paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),' blocks',job$index,' completed; cache count ',nrow(data),'；PID',Sys.getpid())),job$log_path,useBytes=TRUE)
        list(index=job$index,value=value)
      },extractor=v2d_extract_cache_rows)
      for(item in completed) {
        job<-jobs[[item$index]]
        if(!valid_block(item$value,job))stop('Parallel summary verification failed: ',job$path)
        results[[item$index]]<-item$value$data
        log(paste0('Completed block ',item$index,'/',length(jobs),'；',nrow(item$value$data),' caches; cumulative completed ',sum(!vapply(results,is.null,logical(1))),' blocks'))
      }
    }
  }
  if(any(vapply(results,is.null,logical(1))))stop('Some delivery-summary blocks remain incomplete')
  answer<-do.call(rbind,results);rownames(answer)<-NULL
  if(!identical(as.character(answer$cache_file),allpaths))stop('Complete delivery-summary order verification failed')
  log(paste0('All ',length(jobs),' blocks completed; summarized ',nrow(answer),' candidate caches'))
  answer
}

v2d_search_delivery <- function(bundle) {
  code_hash<-digest::digest(bundle$frozen$code,algo='xxhash64',serialize=TRUE)
  cache_root<-file.path(RUN,'checkpoints',paste0('full_',code_hash))
  config<-bundle$final$protocol
  if(is.null(config))stop('Supplementary delivery lacks the frozen protocol needed to verify search caches')
  tasks<-lapply(bundle$outer_results,function(z)list(job=z$job,rows=z$train_rows,folds=z$frozen$inner_folds))
  tasks[[length(tasks)+1L]]<-list(job='FINAL',rows=bundle$frozen$training_rows,folds=bundle$frozen$inner_folds)
  details<-workload<-records<-list();allpaths<-character();idx<-0L
  for(task in tasks)for(modality in c('clinical','radiomics')) {
    idx<-idx+1L;csv<-file.path(DIRS$tables,task$job,paste0(modality,'_full_search_results.csv'))
    if(!file.exists(csv))stop('Missing complete-search CSV: ',csv)
    d<-read.csv(csv,check.names=FALSE,fileEncoding='UTF-8-BOM',stringsAsFactors=FALSE)
    d<-cbind(data.frame(job=task$job,stringsAsFactors=FALSE),d)
    key<-digest::digest(list('search',bundle$frozen$data_hash,code_hash,task$rows,task$folds,modality,config),algo='xxhash64',serialize=TRUE)
    path<-file.path(cache_root,'search_summaries',paste0(key,'.rds'))
    if(!file.exists(path))stop('Missing matching complete-search cache: ',task$job,'/',modality)
    cache<-readRDS(path)
    if(!identical(cache$key,key)||!identical(cache$code,code_hash))stop('Search-cache signature mismatch')
    rr<-cache$value$records
    if(!setequal(names(rr),d$key))stop('Search CSV and cache configuration sets differ')
    d$inner_fold_count<-length(unique(task$folds))
    d$valid_fold_cache_references<-vapply(d$key,function(k)sum(!is.na(rr[[k]]$result$paths)&nzchar(rr[[k]]$result$paths)),integer(1))
    d$folds_without_prediction_cache<-d$inner_fold_count-d$valid_fold_cache_references
    paths<-unique(unlist(lapply(rr,function(z)z$result$paths),use.names=FALSE));paths<-paths[!is.na(paths)&nzchar(paths)]
    if(any(!file.exists(paths)))stop('Referenced candidate fold-prediction cache is missing')
    allpaths<-union(allpaths,paths)
    details[[idx]]<-d;records[[paste(task$job,modality,sep='/')]]<-rr
    stages<-unique(d$stage)
    for(stage in stages) {
      z<-d[d$stage==stage,,drop=FALSE]
      workload[[length(workload)+1L]]<-data.frame(job=task$job,modality=modality,stage=stage,configuration_records=nrow(z),
        completed_configurations=sum(z$status=='completed'),failed_configurations=sum(z$status!='completed'),
        planned_inner_fold_evaluations=sum(z$inner_fold_count),fold_cache_references=sum(z$valid_fold_cache_references),
        uncached_folds=sum(z$folds_without_prediction_cache),total_recorded_seconds=sum(z$seconds,na.rm=TRUE),check.names=FALSE)
    }
  }
  detail<-do.call(rbind,details);work<-do.call(rbind,workload)
  # A saved fold evaluation can fail at the explicit pre-fit dimensionality
  # guard. Keep that distinct from entering fit_surv_model(). References can be
  # reused and must not be counted again as fresh computation.
  cache_table<-v2d_read_cache_parallel(allpaths,code_hash,workers=6L,block_size=2000L)
  overview<-data.frame(item=c('modality_configuration_records','completed_modality_configurations','failed_modality_configurations','planned_inner_fold_evaluations',
    'fold_cache_references','distinct_fold_prediction_caches','successful_distinct_fold_caches','failed_distinct_fold_caches',
    'unique_base_fitting_interface_calls','cached_pre_fit_exclusions'),
    count=c(nrow(detail),sum(detail$status=='completed'),sum(detail$status!='completed'),sum(detail$inner_fold_count),
      sum(detail$valid_fold_cache_references),length(allpaths),sum(cache_table$fit_attempt_succeeded),sum(!cache_table$fit_attempt_succeeded),
      sum(cache_table$fit_interface_entered),sum(cache_table$excluded_before_fitting)),
    notes=c(rep('Accumulated across 16 tasks; identical parameters on different training subsets are separate configuration evaluations',3),
      'Configuration records multiplied by the inner-fold count for each task; empty selection routes can fail before fitting',
      'Total configuration references to fold-prediction caches; references may be reused',
      rep('Candidate fold evaluations deduplicated by cache path, including pre-fit dimensionality-guard failures',3),
      'Deduplicated calls excluding explicit dimensionality-guard failures before fit_surv_model; joint EN, final fits and internal auxiliary fits are excluded',
      'Explicit pre-fit guard failure when the unpenalized parameter count exceeds one third of the training event count'),check.names=FALSE)
  saveRDS(list(records=records,table=detail,workload=work,overview=overview,fold_cache=cache_table,
    note='This summary covers complete clinical and radiomics searches; joint EN search, final refitting and meta-learning are not counted as the same configuration category'),
    file.path(DIRS$tables,'round2_all_search_details.rds'),compress=TRUE)
  list(detail=detail,workload=work,overview=overview,fold_cache=cache_table)
}

v2_delivery <- function(bundle) {
  if(!all(c('frozen','outer_results','dict','final') %in% names(bundle)))stop('Incomplete supplementary delivery bundle')
  dict<-bundle$dict;ens<-bundle$frozen$ensembles
  weights<-do.call(rbind,lapply(names(ens),function(nm)data.frame(ensemble=nm,base_model=names(ens[[nm]]$weights),
    weight=as.numeric(ens[[nm]]$weights),positive_weight=ens[[nm]]$weights>0,check.names=FALSE)))
  calibration<-v2d_calibration(ens)
  final_features<-do.call(rbind,lapply(names(bundle$frozen$models),function(component) {
    w<-v2d_unwrap(bundle$frozen$models[[component]]);cw<-ens$CRM$weights[component];if(!length(cw)||is.na(cw))cw<-0
    v2d_features(w,component,dict,'FINAL',unname(cw))
  }))
  crm_components<-weights[weights$ensemble=='CRM'&weights$positive_weight,,drop=FALSE]
  crm_features<-final_features[final_features$base_model %in% crm_components$base_model,,drop=FALSE]
  outer_features<-do.call(rbind,lapply(bundle$outer_results,function(z) {
    en<-z$frozen$ensembles$CRM;components<-names(en$weights)[en$weights>0]
    do.call(rbind,lapply(components,function(component)v2d_features(v2d_unwrap(z$frozen$models[[component]]),component,dict,z$job,unname(en$weights[component]))))
  }))
  tasks<-vapply(bundle$outer_results,function(z)z$job,character(1))
  frequency<-v2d_frequency(outer_features,dict,tasks,FALSE);original_frequency<-v2d_frequency(outer_features,dict,tasks,TRUE)
  search<-v2d_search_delivery(bundle)
  tables<-list(final_ensemble_weights=weights,final_ensemble_calibration=calibration,final_base_input_features=final_features,
    final_CRM_positive_components=crm_components,final_CRM_input_features=crm_features,outer_CRM_input_features=outer_features,
    outer_CRM_feature_frequency=frequency,outer_CRM_variable_frequency=original_frequency,
    search_workload_summary=search$overview,search_workload_by_job=search$workload,distinct_fold_fit_caches=search$fold_cache)
  files<-character()
  for(nm in names(tables)) {
    path<-file.path(DIRS$tables,paste0('round2_',nm,'.csv'));write_table(tables[[nm]],path);files<-c(files,path)
  }
  detailpath<-file.path(DIRS$tables,'round2_all_modality_search_configs.csv');write_table(search$detail,detailpath);files<-c(files,detailpath)
  workbook<-file.path(DIRS$tables,'round2_model_composition_search_audit.xlsx')
  # Full search records remain losslessly in CSV/RDS; keep Excel responsive.
  excel_tabs<-tables
  if(nrow(search$fold_cache)>50000L)excel_tabs$distinct_fold_fit_caches<-NULL
  excel_tabs$full_record_location<-data.frame(content=c('all_modality_search_configs','distinct_fold_fit_caches','complete_search_objects_and_configs'),
    file=c('round2_all_modality_search_configs.csv','round2_distinct_fold_fit_caches.csv','round2_all_search_details.rds'),
    record_count=c(nrow(search$detail),nrow(search$fold_cache),nrow(search$detail)),
    notes='CSV/RDS retain all records; large details are not duplicated in Excel to reduce opening time and memory use',check.names=FALSE)
  save_workbook(excel_tabs,workbook);files<-c(files,workbook,file.path(DIRS$tables,'round2_all_search_details.rds'))
  copies<-c('predict_v2.R','model_adapters_v2.R')
  for(name in copies) {
    src<-file.path(RUN,'R',name);dst<-file.path(DIRS$models,name)
    if(!file.copy(src,dst,overwrite=TRUE)||!identical(unname(tools::md5sum(src)),unname(tools::md5sum(dst))))stop('Prediction runtime file copy verification failed: ',name)
    files<-c(files,dst)
  }
  packagepath<-file.path(DIRS$models,'ensemble_prediction_bundle_v2.rds')
  if(!file.exists(packagepath))stop('Final standalone model bundle is missing')
  source(file.path(DIRS$models,'predict_v2.R'),encoding='UTF-8',local=TRUE)
  portable<-v2_load_prediction_model(packagepath)
  # Verify explicit provided development data only. This module never loads an
  # external dataset or makes a new external-data-driven choice.
  idx<-seq_len(min(12L,length(bundle$train$time)))
  data<-list(clinical=bundle$train$clinical[idx,,drop=FALSE],radiomics=bundle$train$radiomics[idx,,drop=FALSE],time=bundle$train$time[idx])
  predicted<-v2_predict(portable,data)
  verification<-do.call(rbind,lapply(names(predicted),function(m) {
    expected<-bundle$apparent_predictions[[m]][idx,,drop=FALSE]
    error<-max(abs(predicted[[m]]-expected))
    data.frame(models=m,verified_rows=length(idx),max_prediction_difference=error,passed=is.finite(error)&&error<1e-10,check.names=FALSE)
  }))
  if(!all(verification$passed))stop('Standalone prediction interface differs from original model predictions')
  verifyfile<-file.path(DIRS$tables,'round2_prediction_interface_checks.csv');write_table(verification,verifyfile);files<-c(files,verifyfile)
  readme<-c('Prediction bundle instructions','',
    'Keep ensemble_prediction_bundle_v2.rds, predict_v2.R and model_adapters_v2.R together. The model bundle contains frozen preprocessing, features, all base models, weights and calibration parameters.',
    'This interface predicts only. It does not train, impute, reselect variables, re-estimate means/standard deviations or automatically read external data.',
    'Provide newdata as list(clinical=clinical_numeric_matrix, radiomics=radiomics_numeric_matrix). Rows must correspond between matrices, and column names must use internal feature keys from the model dictionary. Optional time checks row counts only; new records need no outcome or follow-up time.',
    'Inputs use the original numerical scale and first-round encoding before Z-score transformation. Encode categorical indicators using the fixed dictionary; PathType_Label uses Obstructed HV as the reference with separate indicators for the other two categories. Do not standardize continuous or radiomics inputs using a new cohort.',
    'This interface does not automatically identify, encode or pair records from arbitrary raw CSVs. Preserve the first-round encoding rules and check units, definitions and column names against package$dict. Original IDs are not predictors.',
    'R example: replace the paths and prepare newdata first.',
    paste0('.libPaths(c("',gsub('\\','/',LIB,fixed=TRUE),'", .libPaths()))'),
    'source("predict_v2.R", encoding="UTF-8")',
    'model <- v2_load_prediction_model("ensemble_prediction_bundle_v2.rds")',
    'pred <- v2_predict(model, newdata)',
    'risk12 <- 1 - pred$CRM[, "month_12"]',
    'risk36 <- 1 - pred$CRM[, "month_36"]',
    'Outputs are five n-by-37 survival probability matrices named CM, RM, CRM, JointEN and BestSingle, with columns month_0 to month_36. Event risk equals 1 minus survival probability.',
    'The code field in the model bundle records the prediction environment and R package versions. Install compatible packages on another computer; the bundle does not include the R software installation.',
    'Feature frequencies summarize the union of inputs to positive-weight CRM components across 15 outer tasks, counting each feature once per task. They are not nonzero-coefficient stability, causal importance or confidence intervals from independent repeated samples.',
    'Search configurations, fold-prediction cache references and unique fold-fit caches are reported separately; cache reuse is not counted as new fitting. Joint EN search, final refitting and meta-learning remain in task/model objects and are excluded from the main clinical/radiomics search workload.')
  readmepath<-file.path(DIRS$models,'prediction_bundle_readme_v2.txt');write_utf8(readme,readmepath);files<-c(files,readmepath)
  invisible(list(files=files,tables=tables,verification=verification))
}
