source('second_round/R/common_v2.R',encoding='UTF-8')
source(file.path(RUN,'R','nested_pipeline_v2.R'),encoding='UTF-8')
args<-commandArgs(TRUE);job<-if(length(args))args[1]else'R1F1'
tryCatch({
  v2_init_worker()
  plan<-readRDS(file.path(DIRS$logs,'fixed_plan_v2.rds'))
  stopifnot(identical(unname(tools::md5sum(names(plan$source_md5))),unname(plan$source_md5)))
  if(!V2_SMOKE)stopifnot(identical(v2_hash(plan$code),V2_STATE$code_hash))
  spec<-plan$specs[[job]];stopifnot(!is.null(spec))
  path<-v2_run_task(spec)
  cat('TASK_SUCCESS ',job,' ',path,'\n',sep='')
},error=function(e){status('Job failed',conditionMessage(e),job,state='failed');write_utf8(c(conditionMessage(e),capture.output(traceback())),file.path(DIRS$logs,paste0(job,'_error.txt')));stop(e)})
