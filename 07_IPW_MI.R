mi_predictors52<-function(D,current,j,ry,wy){
  x<-D$aux
  for(k in setdiff(seq_len(ncol(current)),j)){
    z<-current[,k];miss<-is.na(z)
    if(all(miss))next
    med<-median(D$v[,k],na.rm=TRUE);if(!is.finite(med))next
    z[miss]<-med
    x<-cbind(x,z,as.numeric(miss));colnames(x)[(ncol(x)-1):ncol(x)]<-c(colnames(current)[k],paste0("unavailable_",colnames(current)[k]))
  }
  # Remove columns without donor variation, then exact/near collinearity.
  # Standardize predictors on observed donors for stable ridge/QR calculations.
  s<-apply(x[ry,,drop=FALSE],2,sd);keep<-is.finite(s)&s>1e-10
  x<-x[,keep,drop=FALSE];s<-s[keep]
  if(ncol(x)){
    x<-sweep(sweep(x,2,colMeans(x[ry,,drop=FALSE]),"-"),2,s,"/")
    q<-qr(x[ry,,drop=FALSE],tol=1e-7);rank<-q$rank
    x<-x[,sort(q$pivot[seq_len(rank)]),drop=FALSE]
  }
  # Predictor dimension checks.
  if(!ncol(x))stop("No identifiable PMM predictors")
  if(sum(ry)<max(MI_DONORS52,20L,2L*(ncol(x)+1L)))stop("Too few eligible donors for predictor dimension")
  if(any(!is.finite(x[ry|wy,,drop=FALSE])))stop("Nonfinite PMM design")
  x
}
mi_frame52<-function(D,E,current,refs,tr){
  a<-E$rows %>% filter(Trait==tr,eligible);out<-list()
  for(k in unique(a$block)){
    r<-filter(a,block==k);w<-unique(r$wave);j<-D$blocks$cols[[k]]
    b<-D$base[D$base$wave==w,];d<-b[match(r$pid,b$pid),,drop=FALSE]
    Y<-rowMeans(current[r$row_index,j,drop=FALSE]);ref<-refs[refs$Trait==tr&refs$wave==w,]
    stopifnot(nrow(ref)==1,is.finite(ref$sd),ref$sd>0,all(is.finite(Y)))
    d$Y1<-Y
    if(D$h=="H1"){
      d$z1<-(Y-ref$mu)/ref$sd
      for(y in sort(unique(d$youth_year)))d[[paste0("yr_",y)]]<-as.numeric(d$youth_year==y)
    }else d$x<-(Y-ref$mu)/ref$sd
    out[[length(out)+1L]]<-d
  }
  bind_rows(out)
}
mi_verify_cc52<-function(D,refs){
  for(tr in TRAITS52){
    a<-if(D$h=="H1")h1_frame52(tr)$data else h2_frame52(tr)$data
    e<-mi_elig52(D,"MI1");e$rows$eligible<-e$rows$n_valid==3;b<-mi_frame52(D,e,D$v,refs,tr)
    ka<-if(D$h=="H1")as.character(a$pid)else paste(a$pid,a$period)
    kb<-if(D$h=="H1")as.character(b$pid)else paste(b$pid,b$period)
    stopifnot(setequal(ka,kb),length(ka)==length(kb))
    v<-if(D$h=="H1")"z1"else"x";stopifnot(max(abs(a[[v]]-b[[v]][match(ka,kb)]))<1e-10)
  }
  invisible(TRUE)
}
augment_aux53 <- function(D,W){
  for(tr in TRAITS52)if(!is.null(W[[tr]])){
    b<-W[[tr]]$b
    for(w in unique(D$base$wave)){
      z<-b[b$wave==w,];x<-qlogis(z$p_response[match(D$ids,z$pid)]);miss<-!is.finite(x)
      x[miss]<-if(any(!miss))median(x[!miss])else 0
      D$aux<-cbind(D$aux,x,as.numeric(miss));colnames(D$aux)[(ncol(D$aux)-1):ncol(D$aux)]<-paste0(c('logit_response_','unavailable_response_'),tr,'_',w)
    }
  };D
}

weighted_fit <- function(D,E,current,refs,W) {
  bind_rows(lapply(TRAITS52,function(tr) {
    d<-mi_frame52(D,E,current,refs,tr)
    result_row(weighted_core53(d,W[[tr]],D$h),d,D$h,tr,"IPW_MI")
  }))
}
mi_pool52<-function(q,m){
  # Rubin pooling on the regression coefficient scale.
  good<-q$status=="ok"&is.finite(q$est)&is.finite(q$se)&q$se>0&!is.na(q$df)&q$df>0
  n<-sum(good);extra<-tibble(m_requested=m,m_ok=n,within_var=NA_real_,between_var=NA_real_,total_var=NA_real_,df_complete=NA_real_,lambda=NA_real_,fmi=NA_real_,mcse_est=NA_real_,mcse_over_se=NA_real_,relative_efficiency=NA_real_)
  if(nrow(q)!=m||n!=m){
    note<-paste0("Require all ",m," successful fits; ",n," successful. ",paste(unique(q$note[!good]),collapse=" | "))
    return(bind_cols(stat(note=note),extra))
  }
  u<-mean(q$se^2);b<-var(q$est);total<-u+(1+1/m)*b;dc<-min(q$df);lam<-(1+1/m)*b/total
  # Exactly identical fitted data: preserve the complete-data df and zero FMI.
  if(b<1e-20&&diff(range(q$se))<1e-10&&diff(range(q$df))<1e-10){df<-dc;fmi<-0}else{
    old<-if(lam>0)(m-1)/lam^2 else Inf
    obs<-if(is.infinite(dc))Inf else (dc+1)/(dc+3)*dc*(1-lam)
    df<-1/(1/old+1/obs);fmi<-lam+(1-lam)*2/(df+3)
  }
  r<-if(is.finite(df)&&df>=MIN_DF)stat(mean(q$est),sqrt(total),df,"ok","Rubin pooling; Barnard-Rubin df")else stat(note="Pooled degrees of freedom below minimum")
  bind_cols(r,tibble(m_requested=m,m_ok=n,within_var=u,between_var=b,total_var=total,df_complete=dc,lambda=lam,fmi=fmi,mcse_est=sqrt(b/m),mcse_over_se=sqrt(b/m)/sqrt(total),relative_efficiency=1/(1+fmi/m)))
}
mi_diag52<-function(D,E,v,j,chain,iter,imp){
  z<-v[E$mask[,j],j];o<-D$v[E$donor[,j],j];
  a<-tibble(item=colnames(v)[j],chain=chain,iteration=iter,imputation=imp,n_imputed=length(z),n_donors=length(o),mean_imputed=mean(z),sd_imputed=if(length(z)>1)sd(z)else NA_real_,mean_donors=mean(o),sd_donors=sd(o),min_imputed=min(z),max_imputed=max(z))
  for(k in 1:7){a[[paste0("imputed_n",k)]]<-sum(z==k);a[[paste0("donors_n",k)]]<-sum(o==k)}
  a
}
mi_run52<-function(D,refs,mode,W,m=MI_M52,iter=MI_ITER52,chains=MI_CHAINS52,diagnostics=TRUE){
  stopifnot(m>=2,iter>=1,chains>=1);E<-mi_elig52(D,mode);v0<-D$v;jj<-which(colSums(E$mask)>0);chains<-min(chains,m)
  fits<-traces<-preds<-list();imp<-0L
  # Independent chains, initialized from eligible observed donors. Retained
  # draws separated by iter full FCS sweeps; no single deterministic fill.
  if(!length(jj)){
    fit<-weighted_fit(D,E,v0,refs,W);fits<-lapply(seq_len(m),function(i)mutate(fit,imputation=i))
  }else for(ch in seq_len(chains)){
    v<-v0
    for(j in jj){o<-v0[E$donor[,j],j];if(length(o)<MI_DONORS52)stop("Insufficient donors for ",colnames(v)[j]);v[E$mask[,j],j]<-sample(o,sum(E$mask[,j]),replace=TRUE)}
    n_draw<-m%/%chains+as.integer(ch<=m%%chains)
    for(t in seq_len(n_draw*iter)){
      for(j in jj){
        ry<-E$donor[,j];wy<-E$mask[,j];x<-mi_predictors52(D,v,j,ry,wy)
        yy<-v0[,j];sel<-ry|wy
        warnings<-character()
        fill<-withCallingHandlers(mice::mice.impute.pmm(y=yy[sel],ry=ry[sel],x=x[sel,,drop=FALSE],wy=wy[sel],donors=MI_DONORS52,matchtype=1L,ridge=1e-5),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
        if(length(warnings))stop("PMM warning for ",colnames(v)[j],": ",paste(unique(warnings),collapse=" | "))
        if(length(fill)!=sum(wy)||anyNA(fill)||!all(fill%in%1:7)||!all(fill%in%yy[ry]))stop("Invalid PMM donor draw")
        v[wy,j]<-fill
        if(diagnostics&&t==1L)preds[[length(preds)+1L]]<-tibble(chain=ch,item=colnames(v)[j],n_predictors=ncol(x),predictors=paste(colnames(x),collapse=";"))
      }
      if(diagnostics)for(j in jj)traces[[length(traces)+1L]]<-mi_diag52(D,E,v,j,ch,t,if(t%%iter==0L)imp+1L else NA_integer_)
      if(t%%iter==0L){
        stopifnot(identical(v[!E$mask],v0[!E$mask]),all(v[E$mask]%in%1:7))
        imp<-imp+1L;fits[[imp]]<-mutate(weighted_fit(D,E,v,refs,W),imputation=imp)
      }
    }
  }
  fit<-bind_rows(fits);assert_key(fit,c("Trait","imputation"),"MI fits")
  out<-list()
  for(tr in TRAITS52){
    q<-filter(fit,Trait==tr);stopifnot(nrow(q)==m,length(unique(q$n_rows))==1L,length(unique(q$n_target))==1L)
    extra<-q[1,setdiff(names(q),c("est","se","df","p","lo95","hi95","status","note","imputation")),drop=FALSE]
    out[[length(out)+1L]]<-bind_cols(extra,mi_pool52(q,m))
  }
  tab<-bind_rows(out) %>% mutate(Mode=mode,Weight="uncapped")
  list(results=tab,trace=bind_rows(traces),predictors=bind_rows(preds),fits=fit)
}
