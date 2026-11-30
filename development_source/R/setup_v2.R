source('second_round/R/common_v2.R',encoding='UTF-8')
source(file.path(RUN,'R','nested_pipeline_v2.R'),encoding='UTF-8')
v2_load_modules()
old<-readRDS(file.path(V1,'results','models','analysis_input_raw.rds'))
oldhash<-read.csv(file.path(V1,'logs','source_file_hashes.csv'),fileEncoding='UTF-8-BOM',check.names=FALSE)
stopifnot(identical(unname(tools::md5sum(old$source)),oldhash$MD5))
dev<-old[c('train','groups','dict','excluded','source')]
devfile<-file.path(DIRS$models,'development_input_checked.rds')
if(file.exists(devfile))stopifnot(identical(v2_hash(readRDS(devfile)),v2_hash(dev)))else v2_save(dev,devfile)
externalfile<-file.path(DIRS$models,'external_input_after_freezing.rds')
if(!file.exists(externalfile))v2_save(old$external,externalfile)
write_table(data.frame(file=old$source,MD5=unname(tools::md5sum(old$source))),file.path(DIRS$logs,'input_file_hashes.csv'))
oldsearch<-file.path(V1,'results','tables','search_history_and_seeds.csv')
if(file.exists(oldsearch))file.copy(oldsearch,file.path(RUN,'reuse_records','first_round_search_historical_only.csv'),overwrite=FALSE)
specs<-list();fold_table<-list()
for(r in seq_len(V2_CFG$repeats)){
  folds<-make_folds(dev$train$event,V2_CFG$outer_k,v2_seed(list('outer',r,SEED)))
  fold_table[[r]]<-data.frame(id=dev$train$id,rep=r,fold=folds)
  for(k in seq_len(V2_CFG$outer_k))specs[[paste0('R',r,'F',k)]]<-list(job=paste0('R',r,'F',k),rep=r,fold=k,train_rows=which(folds!=k),test_rows=which(folds==k))
}
specs$FINAL<-list(job='FINAL',rep=0L,fold=0L,train_rows=seq_along(dev$train$time),test_rows=integer())
plan<-list(specs=specs,config=V2_CFG,training_data_hash=v2_hash(dev[c('train','groups','dict')]),source_md5=setNames(unname(tools::md5sum(old$source)),old$source),code=v2_code_signature(),created=Sys.time(),external_used_for_search=FALSE)
v2_save(plan,file.path(DIRS$logs,'fixed_plan_v2.rds'))
atomic_json(list(jobs=names(specs),repeats=V2_CFG$repeats,outer_folds=V2_CFG$outer_k,inner_folds=V2_CFG$inner_k,primary=V2_CFG$primary,max_workers=V2_CFG$max_workers,threads_each=THREADS_PER_TASK,reserved_memory_gb=6,code_hash=v2_hash(plan$code)),file.path(DIRS$logs,'job_plan.json'))
write_table(do.call(rbind,fold_table),file.path(DIRS$tables,'repeated_outer_folds.csv'))
write_table(model_catalog(),file.path(DIRS$tables,'candidate_model_library_v2.csv'))
write_table(data.frame(item=c('data_reading_pairing','raw_values','first_round_search','first_round_models_predictions','new_fold_preprocessing_selection_fitting','identical_second_round_computation'),handling=c('Reuse verified research IDs and raw matrices after checking all four CSV hashes','No imputation, truncation or unit conversion; Z-score parameters are fitted within the corresponding training subset','Retained as historical evidence; old scores are not scores for new folds','Retained separately for historical reference, not imported into new outer training','New validation task: recompute using its training patients','Skip only after matching data, rows, models, parameters, seeds, code and package versions')),file.path(RUN,'reuse_records','incremental_reuse_policy.csv'))
write_utf8(c(
 'Prespecified second-round protocol',
 'Use the 400 development patients with first-round data definitions and exclusions; fit final models on all 400.',
 'Three repeats of five outer folds; each outer training subset uses three inner folds. Standardization, correlation filtering, selection and fitting use the corresponding training patients.',
 'Six selection families: clinical single-method/intersection routes; radiomic single-method/intersection/union-then-EN routes. EN includes alpha=1; no separate LASSO algorithm.',
 'Selection EN uses degrees-of-freedom caps events/3 and events/5, a sparse-prefix path with dfmax=events/3+1, and pmax allowing every column. This is a complexity-budgeted path search, not exhaustive exploration of the low-lambda tail.',
 'Initially inspect 14 algorithm families with at most two representative settings per route. Coarse search: top three routes per family, at most 24 settings each. Fine search: top two routes, at most 32 settings each. Radiomic correlation cutoffs: 0.85/0.90/0.95.',
 'Primary selection uses 0-36-month IPCW IBS. C-index, 12/36-month AUC, calibration, complexity and split variation are also retained.',
 'Choose each algorithm-family configuration by inner IBS and refit on the complete outer training subset. Joint EN is compared within the same inner framework.',
 'Inner OOF predictions train ensembles. Compare all/top-3/top-6/top-10/balanced modality sets, nonnegative unit-sum weights with L2 shrinkage, and identity or two-parameter cumulative-hazard calibration.',
 'Meta-learning comparisons are tuning within outer training data, not independent unbiased validation. Full-pipeline performance is evaluated on outer held-out patients.',
 'Report all three outer-prediction repeats without choosing the best. Patients recur across repeats; between-repeat SD/range is not an independent-sample confidence interval.',
 'Evaluate the existing 126 external patients after model and weight freezing. Use verified analytic 95% intervals for external C-index, AUC and paired differences when available; use analytic KM calibration intervals. Report IBS point estimates when no verified analytic variance is available.',
 'No bootstrap. Overlapping folds must not be treated as independent observations to manufacture intervals.',
 'This round was informed by earlier exploration of all 400 patients and prior external results. It is not a new blinded independent confirmation. External results do not train this round of parameters, weights, thresholds or calibration.',
 'Reuse signature-verified checkpoints for identical tasks; new folds require refitting. Preserve first-round results separately.',
 'Historical environment: local R 4.4.2; at most eight parallel R jobs, three threads each; 6 GB memory reserve target, no new jobs below 7.5 GB available. Actual usage varies. No overclocking, voltage changes or cooling-setting changes. The machine-specific scheduler is not included.',
 'This public adaptation uses English figures and filenames. Pause by creating PAUSE.txt in the second_round directory; remove it to resume.',
 'Statistical reference: https://scikit-learn.org/stable/auto_examples/model_selection/plot_nested_cross_validation_iris.html',
 'Confidence-interval references: https://search.r-project.org/CRAN/refmans/survival/help/concordance.html ; https://search.r-project.org/CRAN/refmans/timeROC/html/timeROC.html'
 ),file.path(RUN,'protocol_and_reuse_v2.txt'))
status('Ready','Second-round data and prespecified plan saved; ready for a pipeline smoke run',state='Preparing')
cat('PREPARE_OK\n')
