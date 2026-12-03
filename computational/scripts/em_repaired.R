# SPDX-License-Identifier: GPL-3.0-or-later
# License text: LICENSES/GPL-3.0.txt in the software companion.
# Gaussian power-mean mixture with shared SAD1 covariance.
# ECM maximizes the SAME likelihood as the native family, using finite
# innovations (no stationary AR restriction, no singular formula at phi=1).
sad_innovations <- function(X,phi) {
 X<-as.matrix(X);if(ncol(X)>1L)X[,-1L]<-X[,-1L,drop=FALSE]-phi*X[,-ncol(X),drop=FALSE];X
}
sad_covariance <- function(phi,gamma,d) {
 L<-diag(d);for(i in seq_len(d))for(j in seq_len(i))L[i,j]<-phi^(i-j)
 gamma^2*tcrossprod(L)
}
em_state <- function(X,times,theta) {
 k<-length(theta$pi);n<-nrow(X);d<-ncol(X)
 stopifnot(theta$gamma>0,all(theta$pi>0),abs(sum(theta$pi)-1)<1e-8)
 mu<-theta$A*exp(outer(theta$b,log(times/theta$center)))
 Z<-sad_innovations(X,theta$phi);V<-sad_innovations(mu,theta$phi)
 ld<-vapply(seq_len(k),function(j)-.5*rowSums(sweep(Z,2,V[j,])^2)/theta$gamma^2,
            numeric(n))-d*(log(theta$gamma)+log(2*pi)/2)
 joint<-sweep(ld,2,log(theta$pi),'+');mx<-apply(joint,1,max)
 llrow<-mx+log(rowSums(exp(joint-mx)));post<-exp(joint-llrow)
 stopifnot(all(is.finite(llrow)),all(is.finite(post)))
 list(loglik=sum(llrow),posterior=post,mu=mu)
}
em_mean_update <- function(avg,times,theta,j,maxit) {
 # Conditional weighted least squares: eliminate amplitude exactly; optimize b.
 u<-log(times/theta$center);yy<-as.numeric(sad_innovations(matrix(avg,1),theta$phi))
 norm<-max(sum(yy^2),1e-12)
 calc<-function(b,gradient=FALSE){
  v<-exp(b*u)
  if(any(!is.finite(v)))return(if(gradient)0 else 1e100)
  vv<-as.numeric(sad_innovations(matrix(v,1),theta$phi))
  dv<-as.numeric(sad_innovations(matrix(v*u,1),theta$phi))
  den<-sum(vv^2);if(!is.finite(den)||den<1e-200)return(if(gradient)0 else 1e100)
  a<-sum(vv*yy)/den;r<-yy-a*vv
  if(gradient)-2*a*sum(r*dv)/norm else sum(r^2)/norm
 }
 fit<-optim(theta$b[j],calc,gr=function(b)calc(b,TRUE),method='BFGS',
            control=list(maxit=maxit,reltol=1e-12))
 v<-as.numeric(sad_innovations(matrix(exp(fit$par*u),1),theta$phi))
 a<-sum(v*yy)/sum(v^2)
 list(A=a,b=unname(fit$par),status=fit$convergence)
}
fun_clu_repaired <- function(data,k,iter.max=1000L,initial.pars=NULL,
                            ll_tol=1e-3,posterior_tol=1e-5,parameter_tol=1e-5,
                            inner_maxit=300L) {
 data<-as.matrix(data);data<-data[,order(colSums(data)),drop=FALSE]
 times<-log10(colSums(data)+1);X<-log10(data+1);n<-nrow(X);d<-ncol(X)
 stopifnot(all(is.finite(X)),all(times>0),k>=2,k<n,iter.max>=1)
 if(is.null(initial.pars))initial.pars<-get('get_par_int',asNamespace('idopNetwork'))(X,k,times)
 center<-exp(mean(log(times)));p<-as.matrix(initial.pars$initial_mu_params)
 theta<-list(pi=as.numeric(initial.pars$initial_probibality),A=p[,1]*center^p[,2],b=p[,2],
             phi=initial.pars$initial_cov_params[1],gamma=abs(initial.pars$initial_cov_params[2]),center=center)
 state<-em_state(X,times,theta);history<-list();converged<-FALSE;reason<-'iteration_limit';inner_ok<-FALSE
 for(iter in seq_len(iter.max)) {
  old<-theta;oldstate<-state;w<-state$posterior;nk<-colSums(w)
  if(any(nk<1e-8)){reason<-'vanishing_component';break}
  theta$pi<-nk/n;av<-crossprod(w,X)/nk;st<-integer(k)
  for(j in seq_len(k)) {
   up<-em_mean_update(av[j,],times,old,j,inner_maxit)
   theta$A[j]<-up$A;theta$b[j]<-up$b;st[j]<-up$status
  }
  mu<-theta$A*exp(outer(theta$b,log(times/center)))
  numerator<-denominator<-0
  for(j in seq_len(k)){
   r<-sweep(X,2,mu[j,]);numerator<-numerator+sum(w[,j]*rowSums(r[,-1,drop=FALSE]*r[,-d,drop=FALSE]))
   denominator<-denominator+sum(w[,j]*rowSums(r[,-d,drop=FALSE]^2))
  }
  if(!is.finite(denominator)||denominator<=0){reason<-'degenerate_covariance';break}
  theta$phi<-numerator/denominator
  rss<-0;for(j in seq_len(k))rss<-rss+sum(w[,j]*rowSums(sad_innovations(sweep(X,2,mu[j,]),theta$phi)^2))
  theta$gamma<-sqrt(rss/(n*d));state<-em_state(X,times,theta)
  delta<-state$loglik-oldstate$loglik
  pd<-max(abs(state$posterior-oldstate$posterior))
  td<-max(abs(unlist(theta)-unlist(old))/(1+abs(unlist(old))))
  inner_ok<-all(st==0L)
  history[[iter]]<-data.frame(iter=iter,loglik=state$loglik,delta=delta,posterior_change=pd,
                             parameter_change=td,inner_ok=inner_ok)
  if(delta < -1e-7*(1+abs(oldstate$loglik))){reason<-'likelihood_decrease';break}
  if(inner_ok&&abs(delta)<=ll_tol&&pd<=posterior_tol&&td<=parameter_tol){converged<-TRUE;reason<-'converged';break}
 }
 # All exported fields below are derived from exactly this saved theta.
 state<-em_state(X,times,theta);labels<-max.col(state$posterior,ties.method='first');npar<-3*k+1L
 list(theta=theta,omega=state$posterior,labels=labels,cluster=cbind(X,cluster=labels),
      observed_loglik=state$loglik,BIC=-2*state$loglik+log(n)*npar,AIC=-2*state$loglik+2*npar,
      cov_par=c(theta$phi,theta$gamma),mu_par=cbind(a=theta$A/center^theta$b,b=theta$b),
      probibality=theta$pi,Time=times,original_data=data,X=X,k=k,npar=npar,
      converged=converged,reason=reason,iterations=iter,inner_ok=inner_ok,
      history=if(length(history))do.call(rbind,history)else data.frame())
}
