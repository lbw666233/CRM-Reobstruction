# Standalone prediction interface for the frozen version 2 model package.
# Source this file, then explicitly load a package and pass new predictor data.
# This module never reads patient data, fits a model, or updates calibration.

v2_load_prediction_model <- function(path, library_paths=NULL,
                                     adapter_path=file.path(dirname(path),'model_adapters_v2.R')) {
  if(!is.null(library_paths)) .libPaths(c(library_paths,.libPaths()))
  if(!file.exists(path)||!file.exists(adapter_path))stop('Missing model bundle or adjacent model_adapters_v2.R')
  package<-readRDS(path)
  required<-c('version','models','ensembles','best_single','times','dict')
  if(!is.list(package)||!all(required %in% names(package))||package$version!=2L)stop('Not a complete second-round prediction bundle')
  if(!identical(as.numeric(package$times),as.numeric(0:36)))stop('Unexpected model-bundle time grid')
  runtime<-new.env(parent=globalenv())
  sys.source(adapter_path,envir=runtime,keep.source=FALSE)
  # Register S3 predict methods, including methods required by serialized fits.
  catalog<-runtime$model_catalog()
  ids<-unique(vapply(package$models,function(z)z$fit$id,character(1)))
  missing<-catalog$id[!catalog$available & catalog$id %in% ids]
  if(length(missing))stop('Missing R packages required for prediction: ',paste(catalog$package[match(missing,catalog$id)],collapse=', '))
  structure(list(package=package,runtime=runtime,path=normalizePath(path,winslash='/',mustWork=TRUE)),class='v2_prediction_model')
}

v2_prediction_prep <- function(prep,x) {
  if(!all(prep$keep %in% colnames(x)))stop('Input lacks columns required by frozen preprocessing: ',paste(setdiff(prep$keep,colnames(x)),collapse=', '))
  sweep(sweep(x[,prep$keep,drop=FALSE],2,prep$center,'-'),2,prep$scale,'/')
}

v2_predict <- function(model,newdata,models=c('CM','RM','CRM','JointEN','BestSingle')) {
  if(!inherits(model,'v2_prediction_model'))stop('Load the bundle with v2_load_prediction_model first')
  package<-model$package;times<-as.numeric(package$times)
  allowed<-c('CM','RM','CRM','JointEN','BestSingle')
  if(!length(models)||anyDuplicated(models)||!all(models %in% allowed))stop('Invalid prediction model name')
  if(!is.list(newdata)||!all(c('clinical','radiomics') %in% names(newdata)))stop('newdata requires clinical and radiomics matrices')
  data<-lapply(newdata[c('clinical','radiomics')],as.matrix)
  n<-nrow(data$clinical)
  if(!n||nrow(data$radiomics)!=n)stop('Clinical and radiomic matrices have unequal row counts or are empty')
  if(!is.null(newdata$time)&&length(newdata$time)!=n)stop('Optional time length does not match the prediction row count')
  for(m in names(data)) {
    x<-data[[m]]
    if(!is.numeric(x)||any(!is.finite(x))||is.null(colnames(x))||anyDuplicated(colnames(x)))stop(m,'must be a numeric matrix with finite nonmissing values and unique column names')
  }
  required<-character()
  for(m in intersect(models,c('CM','RM','CRM'))) {
    en<-package$ensembles[[m]]
    if(is.null(en)||any(!is.finite(en$weights))||any(en$weights<0)||abs(sum(en$weights)-1)>1e-6)stop(m,'Invalid ensemble weights')
    required<-union(required,names(en$weights)[en$weights>0])
  }
  if('JointEN' %in% models)required<-union(required,'joint__EN')
  if('BestSingle' %in% models)required<-union(required,package$best_single)
  if(!all(required %in% names(package$models)))stop('Model bundle lacks base models required for ensembling')
  preds<-setNames(lapply(required,function(name) {
    w<-package$models[[name]]
    if(identical(w$modality,'joint')) {
      x<-do.call(cbind,lapply(c('clinical','radiomics'),function(m)v2_prediction_prep(w$preps[[m]],data[[m]])[,w$features[[m]],drop=FALSE]))
    } else x<-v2_prediction_prep(w$prep,data[[w$modality]])[,w$features,drop=FALSE]
    model$runtime$predict_surv_model(w$fit,x,times)
  }),required)
  result<-setNames(lapply(models,function(m) {
    if(m=='JointEN')return(preds[['joint__EN']])
    if(m=='BestSingle')return(preds[[package$best_single]])
    en<-package$ensembles[[m]];w<-en$weights[en$weights>0]
    s<-Reduce('+',Map(function(p,a)p*a,preds[names(w)],as.list(w)))
    cal<-en$calibration
    if(!is.null(cal)&&!identical(cal$type,'identity')) {
      if(!identical(cal$type,'power_hazard')||!all(is.finite(c(cal$log_a,cal$log_b))))stop('Unrecognized frozen calibration parameters')
      s<-exp(-exp(cal$log_a)*(-log(pmax(s,1e-12)))^exp(cal$log_b));s[,times==0]<-1
    }
    model$runtime$ma_valid_survival(s,n,times)
  }),models)
  for(m in names(result))colnames(result[[m]])<-paste0('month_',times)
  result
}
