args<-commandArgs(TRUE);stopifnot(length(args)==5)
root<-normalizePath(args[1],winslash='/'); dest<-args[2];pair<-args[3];lo<-as.integer(args[4]);hi<-as.integer(args[5])
for(pkg in c("glmnet","jsonlite","digest")) if(!requireNamespace(pkg,quietly=TRUE)) stop(paste("Install R package",pkg,"or set R_LIBS_USER."))
options(stringsAsFactors=FALSE)
e<-new.env(parent=globalenv());sys.source(file.path(root,"computational/scripts/estimator_functions.R"),e)
cfg<-dget(file.path(root,"computational/scripts/estimation_settings.R"));nodes<-cfg$nodes
mat<-e$read_module_signals(file.path(root,"computational/data"))
o<-dest;dir.create(file.path(o,pair),recursive=TRUE,showWarnings=FALSE)
design<-jsonlite::read_json(file.path(root,"research/allocation_and_structure/inference/ALLOCATIONS.json"),simplifyVector=TRUE)[[pair]]
stopifnot(lo>=1L,hi>=lo,hi<=nrow(design$allocations))
M<-mat[[design$module]][,design$ids,drop=FALSE];ep<-do.call(rbind,lapply(1:10,function(i)cbind(i,setdiff(1:10,i))))
fit_graph<-function(group,omit){
 train<-setdiff(group,omit);p<-e$prepare_selector_input(M[,train,drop=FALSE],train,cfg)
 fold<-e$grouped_folds(p$subject_ids,cfg$cv_folds,1015L);attr(fold,'subject_ids')<-p$subject_ids
 B<-matrix(0L,10,10);beta<-B*0;norm<-B*0;lambda<-numeric(10)
 for(v in 1:10){z<-e$select_dependencies(p$original_data,v,fold,cfg);lambda[v]<-z$relative_lambda
  if(length(z$dep.name))for(j in seq_along(z$dep.name)){u<-match(z$dep.name[j],nodes);beta[u,v]<-z$coefficient[j];norm[u,v]<-abs(beta[u,v])*sd(p$original_data[u,])/sd(p$original_data[v,]);B[u,v]<-as.integer(lambda[v]!=1 && norm[u,v]>1e-8)}
 }
 # Record support and coefficients; the declared rule is applied at every random allocation.
 list(omitted=omit,subject_ids=p$subject_ids,foldid=as.integer(fold),edge_indices=which(B[ep]==1L)-1L,coefficient=beta[ep],standardized_abs=norm[ep],relative_lambda=lambda)
}
start<-proc.time()[3];made<-0L
for(b in lo:hi){
 path<-file.path(o,pair,sprintf('allocation_%03d.json',b));labels<-as.integer(design$allocations[b,]);signature<-digest::digest(list(M,labels,cfg[c('nodes','cv_folds','lambda_rule','ridge_floor')],body(fit_graph)),algo='sha256')
 if(file.exists(path)){old<-jsonlite::read_json(path);stopifnot(old$signature==signature,old$complete);next}
 rows<-list();n<-0L
 for(g in 0:1){group<-design$ids[labels==g];stopifnot(length(group)==15)
  for(id in group){q<-fit_graph(group,id);q$assigned_age<-design$ages[g+1];n<-n+1L;rows[[n]]<-q}
 }
 jsonlite::write_json(list(pair=pair,index=b,labels=labels,ids=design$ids,module=design$module,fits=rows,signature=signature,complete=TRUE),paste0(path,'.partial'),auto_unbox=TRUE,digits=16)
 stopifnot(file.rename(paste0(path,'.partial'),path));made<-made+30L
 cat(pair,'allocation',b,'newgraphs',made,'elapsed',proc.time()[3]-start,'\n');flush.console()
}
jsonlite::write_json(list(status='passed',pair=pair,first=lo,last=hi,new_graphs=made,seconds=unname(proc.time()[3]-start)),file.path(o,paste0('RUN_',pair,'_',lo,'_',hi,'.json')),auto_unbox=TRUE,pretty=TRUE)
