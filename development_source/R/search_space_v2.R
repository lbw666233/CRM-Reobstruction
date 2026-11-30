# Second-round screening and search spaces. No external cohort or old scores enter.
# Every screen uses ONLY the supplied training rows; route names are fold-invariant.

v2_en <- function(x,time,event,groups,profile='expanded') {
  sf_require('glmnet'); sf_require('survival')
  p <- ncol(x); ne <- sum(event); xx <- if(p==1L)cbind(x,.dummy=0) else x
  alphas <- c(.05,.1,.3,.5,.8,1); divisors <- c(3L,5L)
  routes <- ranks <- paths <- selected <- list()
  for(a in alphas) {
    fit <- glmnet::glmnet(xx,survival::Surv(time,event),family='cox',alpha=a,
      standardize=FALSE,nlambda=if(profile=='smoke')24L else 120L,
      lambda.min.ratio=if(p>nrow(x)).001 else .0001,maxit=100000L,
      dfmax=min(ncol(xx),max(1L,floor(ne/3))+1L),pmax=ncol(xx))
    dev <- fit$nulldev*(1-fit$dev.ratio); bic <- dev+log(max(2,ne))*fit$df
    for(div in divisors) {
      key <- paste0('EN_Cox_alpha',gsub('\\.','p',format(a,trim=TRUE)),'_cap',div)
      eligible <- fit$df <= max(1L,floor(ne/div)) & is.finite(bic)
      if(!any(eligible)) stop('No EN path satisfying finite BIC and df cap')
      k <- which(eligible)[which.min(bic[eligible])]
      cf <- as.numeric(stats::coef(fit,s=fit$lambda[k]))[seq_len(p)]
      names(cf) <- colnames(x)
      routes[[key]] <- sf_expand(names(cf)[abs(cf)>1e-10],groups)
      ranks[[key]] <- sf_rank(key,abs(cf))
      paths[[key]] <- data.frame(route=key,alpha=a,cap_divisor=div,
        lambda=fit$lambda,df=fit$df,deviance=dev,BIC=bic,eligible=eligible,
        selected=seq_along(bic)==k)
      selected[[key]] <- list(alpha=a,lambda=fit$lambda[k],df=fit$df[k],
        BIC=bic[k],cap_divisor=div,coefficients=cf)
    }
  }
  for(div in divisors) {
    kk <- names(routes)[grepl(paste0('_cap',div,'$'),names(routes))]
    best <- kk[which.min(vapply(selected[kk],function(z)z$BIC,numeric(1)))]
    routes[[paste0('EN_Cox_BIC_cap',div)]] <- routes[[best]]
  }
  list(lists=routes,rankings=do.call(rbind,ranks),
    details=list(paths=do.call(rbind,paths),selected=selected,
      note='Six alpha paths including alpha=1; target 120 lambda points; sparse-prefix path stops after events/3+1 nonzero coefficients (pmax=all columns); partial-likelihood BIC with two df ceilings. Complete categorical groups. This is not an exhaustive full-path search.'),
    note='Six alpha paths x two event/df ceilings; sparse-prefix path with dfmax=events/3+1; no outcome outside supplied rows')
}

# Unlike the first version, every requested RFE size is actually evaluated.
v2_rfe <- function(x,time,event,groups,sizes,seed,nthreads,trees) {
  count <- length(unique(groups))
  schedule <- sort(unique(pmin(count,c(count,160L,80L,40L,20L,10L,5L,3L,sizes))),decreasing=TRUE)
  current <- colnames(x); history <- subsets <- ranks <- list()
  for(i in seq_along(schedule)) {
    if(i>1L) current <- sf_take_groups(ranking$feature,schedule[i],groups[current])
    fit <- sf_ranger(x[,current,drop=FALSE],time,event,seed+i*101L,nthreads,trees)
    ranking <- sf_rank(paste0('Survival_RFE_step',i),fit$variable.importance)
    if(!nrow(ranking))stop('No RFE ranking at step ',i)
    history[[i]] <- data.frame(step=i,original_variables=length(unique(groups[current])),
      encoded_columns=length(current),oob_error=fit$prediction.error)
    subsets[[i]] <- current; ranks[[i]] <- ranking
  }
  path <- do.call(rbind,history); valid <- which(is.finite(path$oob_error))
  if(!length(valid))stop('RFE has no finite OOB error')
  best <- valid[order(path$oob_error[valid],path$original_variables[valid])[1L]]
  ll <- list(Survival_RFE_OOB_best=subsets[[best]])
  for(k in sizes) ll[[paste0('Survival_RFE_top',k)]] <- subsets[[which(path$original_variables==min(k,count))[1L]]]
  list(lists=ll,rankings=do.call(rbind,ranks),details=list(path=path,best_step=best,subsets=subsets),
    note='Refitted survival-forest recursive elimination; all requested group sizes; OOB-selected route separately labelled')
}

v2_screen <- function(x,time,event,groups=NULL,modality='radiomics',seed=1,nthreads=3,profile='expanded') {
  profile <- match.arg(profile,c('expanded','smoke')); modality <- match.arg(modality,c('clinical','radiomics'))
  x <- as.matrix(x); storage.mode(x)<-'double'; event<-as.integer(event);time<-as.numeric(time)
  if(is.null(colnames(x))||anyDuplicated(colnames(x))||!ncol(x)||any(!is.finite(x)))stop('Invalid screening matrix')
  if(nrow(x)!=length(time)||length(event)!=length(time)||any(!is.finite(time))||any(time<=0)||
     anyNA(event)||any(!event%in%c(0L,1L))||sum(event)<5)stop('Invalid survival outcomes')
  groups <- sf_groups(x,groups); nthreads<-max(1L,as.integer(nthreads));seed<-max(1L,abs(as.integer(seed)))
  sizes <- if(modality=='clinical')c(3L,5L,10L,15L) else c(5L,10L,20L,40L,80L)
  trees <- if(profile=='smoke')30L else 300L
  enkeys<-c(unlist(lapply(c(.05,.1,.3,.5,.8,1),function(a)paste0('EN_Cox_alpha',gsub('\\.','p',format(a,trim=TRUE)),'_cap',c(3L,5L)))),paste0('EN_Cox_BIC_cap',c(3L,5L)))
  keys<-c(enkeys,paste0('Survival_mRMR_top',sizes),paste0('RSF_permutation_top',sizes),'RSF_permutation_positive',
    'Survival_Boruta_confirmed','Survival_Boruta_confirmed_tentative','Survival_Boruta_roughfix',paste0('Survival_Boruta_rank_top',sizes),
    paste0('RSF_minimum_depth_top',sizes),'RSF_minimum_depth_threshold','RSF_minimum_depth_threshold_1se',
    'Survival_RFE_OOB_best',paste0('Survival_RFE_top',sizes),'None')
  routes<-stats::setNames(rep(list(character()),length(keys)),keys); routes$None<-colnames(x)
  calls<-list(
    EN_Cox=function()v2_en(x,time,event,groups,profile),
    Survival_mRMR=function()sf_mrmr(x,time,event,groups,sizes,nthreads),
    RSF_permutation=function()sf_rsf_importance(x,time,event,groups,sizes,seed+31L,nthreads,trees),
    Survival_Boruta=function()sf_boruta(x,time,event,groups,sizes,seed+43L,nthreads,if(profile=='smoke')30L else 240L,if(profile=='smoke')'smoke' else 'fine'),
    RSF_minimum_depth=function()sf_min_depth(x,time,event,groups,sizes,seed+59L,nthreads,trees),
    Survival_RFE=function()v2_rfe(x,time,event,groups,sizes,seed+71L,nthreads,trees))
  registry<-rankings<-details<-list()
  for(method in names(calls)) {
    start<-Sys.time();warnings<-character()
    message('V2 screening ',modality,' / ',method,' (',nrow(x),' rows, ',ncol(x),' columns)')
    ans<-tryCatch(withCallingHandlers(calls[[method]](),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
    elapsed<-as.numeric(difftime(Sys.time(),start,units='secs'))
    if(inherits(ans,'error')) {
      registry[[method]]<-data.frame(method=method,status='failed',note=conditionMessage(ans),seconds=elapsed,warnings=paste(unique(warnings),collapse=' | '))
      details[[method]]<-list(error=conditionMessage(ans),warnings=unique(warnings))
    } else {
      for(nm in intersect(names(ans$lists),names(routes)))routes[[nm]]<-sf_expand(ans$lists[[nm]],groups)
      rankings[[method]]<-ans$rankings;details[[method]]<-ans$details;details[[method]]$warnings<-unique(warnings)
      registry[[method]]<-data.frame(method=method,status='completed',note=ans$note,seconds=elapsed,warnings=paste(unique(warnings),collapse=' | '))
    }
  }
  k<-if(modality=='clinical')10L else 20L
  reps<-c(EN_Cox='EN_Cox_BIC_cap5',Survival_mRMR=paste0('Survival_mRMR_top',k),
    RSF_permutation=paste0('RSF_permutation_top',k),Survival_Boruta='Survival_Boruta_roughfix',
    RSF_minimum_depth=paste0('RSF_minimum_depth_top',k),Survival_RFE='Survival_RFE_OOB_best')
  pairs<-combn(names(reps),2,simplify=FALSE)
  for(pair in pairs) {
    key<-paste0('Intersection__',paste(pair,collapse='__'))
    ga<-unique(groups[routes[[reps[pair[1L]]]]]);gb<-unique(groups[routes[[reps[pair[2L]]]]])
    routes[[key]]<-names(groups)[groups%in%intersect(ga,gb)]
  }
  union_details<-list()
  if(modality=='radiomics') {
    unions<-c(pairs,list(c('Survival_mRMR','Survival_Boruta','RSF_minimum_depth'),
      c('Survival_mRMR','RSF_permutation','Survival_RFE'),
      c('Survival_mRMR','Survival_Boruta','RSF_permutation','RSF_minimum_depth','Survival_RFE')))
    for(uu in unions) {
      key<-paste(uu,collapse='__');divisors<-if(length(uu)==2L&&('Survival_mRMR'%in%uu||identical(uu,c('RSF_permutation','Survival_Boruta'))))c(3L,5L) else 5L
      selected<-sf_expand(unique(unlist(routes[unname(reps[uu])],use.names=FALSE)),groups)
      for(div in divisors)routes[[paste0('Union_EN__',key,'__cap',div)]]<-character()
      if(!length(selected)){union_details[[key]]<-list(status='empty_input');next}
      ans<-tryCatch(v2_en(x[,selected,drop=FALSE],time,event,groups[selected],profile),error=function(e)e)
      if(inherits(ans,'error'))union_details[[key]]<-list(error=conditionMessage(ans)) else {
        for(div in divisors)routes[[paste0('Union_EN__',key,'__cap',div)]]<-ans$lists[[paste0('EN_Cox_BIC_cap',div)]]
        union_details[[key]]<-ans$details
      }
    }
  }
  routes<-lapply(routes,function(v)sort(sf_expand(v,groups)))
  sig<-vapply(routes,paste,collapse='|',character(1));repi<-match(sig,sig)
  aliases<-data.frame(route=names(routes),features=lengths(routes),representative=names(routes)[repi],
    status=ifelse(!lengths(routes),'empty',ifelse(seq_along(routes)==repi,'active','identical_feature_set')),stringsAsFactors=FALSE)
  details$union_reselection<-union_details;details$representative_rules<-reps;details$route_aliases<-aliases
  stopifnot(length(routes)<=if(modality=='clinical')65L else 90L,!anyDuplicated(names(routes)))
  empty<-data.frame(method=character(),feature=character(),importance=numeric(),rank=integer())
  list(routes=routes,lists=routes,registry=do.call(rbind,registry),
    rankings=if(length(rankings))do.call(rbind,rankings)else empty,details=details)
}

v2_parameter_key<-function(z)paste(names(z)[order(names(z))],unlist(z[order(names(z))],use.names=FALSE),sep='=',collapse='|')
v2_unique_parameters<-function(z)z[!duplicated(vapply(z,v2_parameter_key,character(1)))]

v2_model_grid <- function(id,p,n_events,stage='coarse',best=NULL,seed=1,budget=24) {
  stage<-match.arg(stage,c('coarse','fine','representative'));p<-max(1L,as.integer(p));budget<-max(1L,as.integer(budget))
  # Preserve the caller's RNG state, so generating a search list does not change fit seeds.
  had_rng<-exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
  if(had_rng)old_rng<-get('.Random.seed',envir=.GlobalEnv)
  on.exit(if(had_rng)assign('.Random.seed',old_rng,envir=.GlobalEnv)else if(exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))rm('.Random.seed',envir=.GlobalEnv),add=TRUE)
  set.seed(as.integer(seed))
  defaults<-list(
    Cox=list(ties='breslow'),Ridge=list(lambda=.03,alpha=0),EN=list(alpha=.5,lambda=.03),
    CoxBoost=list(steps=300L,penalty_factor=1),
    RSF=list(mtry_mode='sqrt',mtry_fraction=.5,min_node=10L,num_trees=600L,sample_fraction=.8),
    MSR_RF=list(mtry_mode='sqrt',mtry_fraction=.5,min_node=10L,num_trees=600L,sample_fraction=.8,maxstat_alpha=.5,minprop=.1),
    ExtraTrees=list(mtry_mode='sqrt',mtry_fraction=.5,min_node=10L,num_trees=600L,sample_fraction=.8,num_random_splits=5L),
    GBM_Cox=list(trees=600L,depth=2L,learning_rate=.03,min_node=10L,bag_fraction=.8),
    XGB_Cox=list(trees=400L,depth=2L,learning_rate=.03,min_child_weight=5,subsample=.8,colsample_bytree=.8,reg_lambda=1,reg_alpha=0,split_gamma=0),
    XGB_AFT=list(trees=400L,depth=2L,learning_rate=.03,min_child_weight=5,subsample=.8,colsample_bytree=.8,reg_lambda=1,reg_alpha=0,split_gamma=0,distribution='normal',scale=1),
    AFT=list(distribution='weibull'),BGLM_Cox=list(mstop=300L,nu=.05),
    SurvivalSVM=list(gamma=.1,kernel='rbf_kernel',kernel_width=1/p),
    DeepSurv=list(hidden=16L,hidden2=8L,l2=.03,epochs=600L,learning_rate=.003))
  if(!id%in%names(defaults))stop('Unknown model id: ',id)
  default<-defaults[[id]]
  if(stage=='representative') {
    if(id=='Cox')return(list(default))
    alt<-default
    if(id=='Ridge')alt$lambda<-.3
    if(id=='EN'){alt$alpha<-1;alt$lambda<-.1}
    if(id=='CoxBoost'){alt$steps<-100L;alt$penalty_factor<-3}
    if(id%in%c('RSF','MSR_RF','ExtraTrees')){alt$mtry_mode<-'fraction';alt$mtry_fraction<-1;alt$min_node<-20L;alt$sample_fraction<-.65}
    if(id=='GBM_Cox'){alt$depth<-1L;alt$trees<-300L;alt$learning_rate<-.05}
    if(id%in%c('XGB_Cox','XGB_AFT')){alt$depth<-3L;alt$reg_lambda<-5;alt$min_child_weight<-10;alt$subsample<-.65}
    if(id=='XGB_AFT'){alt$distribution<-'logistic';alt$scale<-1.5}
    if(id=='AFT')alt$distribution<-'lognormal'
    if(id=='BGLM_Cox'){alt$mstop<-800L;alt$nu<-.025}
    if(id=='SurvivalSVM')alt$kernel<-'lin_kernel'
    if(id=='DeepSurv'){alt$hidden<-8L;alt$hidden2<-4L;alt$l2<-.1;alt$epochs<-400L}
    return(list(default,alt))
  }
  if(id=='Cox')return(list(default))
  if(id=='AFT')return(lapply(c('weibull','exponential','lognormal','loglogistic'),function(d)list(distribution=d)))
  spaces<-switch(id,
    Ridge=list(lambda=10^seq(-4,.3,length.out=32),alpha=0),
    EN=list(alpha=c(.03,.1,.25,.5,.75,.9,1),lambda=10^seq(-4,-.05,length.out=32)),
    CoxBoost=list(steps=c(50L,100L,200L,400L,700L,1000L),penalty_factor=c(.15,.3,.6,1,2,4,8)),
    RSF=list(mtry_mode=c('sqrt','fraction'),mtry_fraction=c(.05,.1,.25,.5,.75,1),min_node=c(3L,5L,10L,20L,35L),num_trees=c(400L,700L,1000L),sample_fraction=c(.5,.65,.8,1)),
    MSR_RF=list(mtry_mode=c('sqrt','fraction'),mtry_fraction=c(.05,.1,.25,.5,.75,1),min_node=c(3L,5L,10L,20L,35L),num_trees=c(400L,700L,1000L),sample_fraction=c(.5,.65,.8,1),maxstat_alpha=c(.1,.3,.5,.8),minprop=c(.05,.1,.2)),
    ExtraTrees=list(mtry_mode=c('sqrt','fraction'),mtry_fraction=c(.05,.1,.25,.5,.75,1),min_node=c(3L,5L,10L,20L,35L),num_trees=c(400L,700L,1000L),sample_fraction=c(.5,.65,.8,1),num_random_splits=c(1L,3L,5L,10L,20L)),
    GBM_Cox=list(trees=c(150L,300L,600L,1000L,1500L),depth=c(1L,2L,3L,4L),learning_rate=c(.005,.015,.03,.06,.1),min_node=c(5L,10L,20L),bag_fraction=c(.5,.7,.9)),
    XGB_Cox=list(trees=c(100L,250L,500L,800L,1200L),depth=c(1L,2L,3L,4L),learning_rate=c(.005,.015,.03,.06,.1),min_child_weight=c(1,3,7,15),subsample=c(.5,.7,.9,1),colsample_bytree=c(.4,.6,.8,1),reg_lambda=c(.1,1,5,20),reg_alpha=c(0,.1,1,5),split_gamma=c(0,.1,1)),
    XGB_AFT=list(trees=c(100L,250L,500L,800L,1200L),depth=c(1L,2L,3L,4L),learning_rate=c(.005,.015,.03,.06,.1),min_child_weight=c(1,3,7,15),subsample=c(.5,.7,.9,1),colsample_bytree=c(.4,.6,.8,1),reg_lambda=c(.1,1,5,20),reg_alpha=c(0,.1,1,5),split_gamma=c(0,.1,1),distribution=c('normal','logistic','extreme'),scale=c(.3,.5,.8,1,1.5,2,3)),
    BGLM_Cox=list(mstop=c(50L,100L,250L,500L,1000L,1800L),nu=c(.01,.025,.05,.1,.2)),
    SurvivalSVM=list(gamma=10^seq(-4,2,length.out=16),kernel=c('lin_kernel','rbf_kernel'),kernel_width=c(.03,.1,.3,1,3,10)/p),
    DeepSurv=list(hidden=c(4L,8L,16L,32L,48L),hidden2=c(2L,4L,8L,16L,24L),l2=c(.0001,.001,.003,.01,.03,.1,.3,1),epochs=c(250L,500L,800L,1200L),learning_rate=c(.0005,.001,.003,.006,.01)))
  random_one<-function()lapply(spaces,function(v)v[sample.int(length(v),1L)])
  canonical<-function(z) {
    if(id%in%c('RSF','MSR_RF','ExtraTrees')&&identical(z$mtry_mode,'sqrt'))z$mtry_fraction<-default$mtry_fraction
    if(id=='SurvivalSVM'&&identical(z$kernel,'lin_kernel'))z$kernel_width<-default$kernel_width
    z
  }
  local_one<-function(center) {
    # All dimensions are perturbed jointly, rather than a truncated one-at-a-time list.
    out<-center
    for(k in names(spaces)) {
      pool<-spaces[[k]];b<-center[[k]]
      if(is.null(b)){out[[k]]<-pool[sample.int(length(pool),1L)];next}
      if(is.numeric(pool)&&is.numeric(b)&&length(pool)>1L) {
        dist<-if(all(pool>0)&&b>0)abs(log(pool/b))else abs(pool-b)/max(1,diff(range(pool)))
        near<-order(dist)[seq_len(min(4L,length(pool)))];pool<-pool[near]
      }
      out[[k]]<-pool[sample.int(length(pool),1L)]
    }
    out
  }
  out<-list(default)
  if(stage=='fine'&&!is.null(best))out<-c(list(best),out)
  if(id=='EN')out<-c(out,list(list(alpha=1,lambda=.03),list(alpha=.1,lambda=.1)))
  if(id=='SurvivalSVM')out<-c(out,list(list(gamma=.1,kernel='lin_kernel',kernel_width=1/p)))
  if(id=='XGB_AFT')for(d in c('logistic','extreme')){z<-default;z$distribution<-d;out<-c(out,list(z))}
  out<-v2_unique_parameters(lapply(out,canonical));seen<-vapply(out,v2_parameter_key,character(1))
  # Finite low-dimensional spaces can contain fewer unique points than budget.
  # Keep only new configurations while drawing; do not accumulate duplicates.
  attempts<-0L
  while(length(out)<budget&&attempts<budget*40L) {
    attempts<-attempts+1L
    z<-canonical(if(stage=='fine'&&!is.null(best)&&attempts%%4L!=0L)local_one(best)else random_one())
    key<-v2_parameter_key(z)
    if(!key%in%seen){out[[length(out)+1L]]<-z;seen<-c(seen,key)}
  }
  head(out,budget)
}
