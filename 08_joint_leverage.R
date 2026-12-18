capname55 <- function(c)if(is.infinite(c))'uncapped'else paste0('cap_',format(c,scientific=FALSE,trim=TRUE))
# Preserve respondent order in score aggregation.
blocks55 <- function(pid){
  g<-match(pid,unique(pid));G<-max(g);n<-tabulate(g,G)
  if(any(n>2L)||G<MIN_DF+1L)stop('Unsupported cluster size or too few risk clusters')
  a<-match(seq_len(G),g);b<-length(g)+1L-match(seq_len(G),rev(g));b[n==1L]<-NA_integer_
  list(g=g,G=G,a=a,b=b,two=which(n==2L))
}
rs55 <- function(x,B)rowsum(as.matrix(x),B$g,reorder=FALSE)
# Apply deleted-cluster Woodbury update, solving (I-D K) t = r within
# each person. Q = design matrix; QI = Q %*% inverse full information;
# D = nonnegative row information weights; K = Q I^-1 Q'.
# We also compute the largest eigenvalue of the symmetric hat block.
# Vectorized closed form for 1x1 and 2x2 blocks; no per-person refits.
blocksolve55 <- function(Q,QI,D,r,B,tol=1e-8){
  kdiag<-rowSums(Q*QI);h<-D*kdiag
  if(any(!is.finite(h))||any(h< -tol)||any(h>=1-tol))stop('Near-unit or invalid row leverage')
  t<-r/(1-h);lev<-h[B$a];j<-B$two
  if(length(j)){
    a<-B$a[j];b<-B$b[j];k<-rowSums(QI[a,,drop=FALSE]*Q[b,,drop=FALSE])
    lev[j]<-(h[a]+h[b]+sqrt((h[a]-h[b])^2+4*D[a]*D[b]*k^2))/2
    det<-(1-h[a])*(1-h[b])-D[a]*D[b]*k^2
    if(any(!is.finite(det))||any(det<=tol^2)||any(lev[j]>=1-tol))stop('Near-unit or singular person leverage block')
    t[a]<-((1-h[b])*r[a]+D[a]*k*r[b])/det
    t[b]<-(D[b]*k*r[a]+(1-h[a])*r[b])/det
  }
  if(any(!is.finite(t)))stop('Nonfinite leverage-adjusted score')
  list(t=t,leverage=lev,row_leverage=h)
}
# Fixed-design deletion refits.
fit_glm55 <- function(X,y,w=rep(1,length(y)),label='logistic'){
  warn<-character();fit<-withCallingHandlers(glm.fit(X,y,weights=w,family=quasibinomial()),warning=function(e){warn<<-c(warn,conditionMessage(e));invokeRestart('muffleWarning')})
  if(length(warn)||!isTRUE(fit$converged)||isTRUE(fit$boundary)||fit$rank!=ncol(X)||any(!is.finite(fit$coefficients))||any(fit$fitted.values<1e-8|fit$fitted.values>1-1e-8))stop(label,': unstable fit ',paste(warn,collapse='; '))
  fit
}
fit_out55 <- function(X,y,w,h){
  if(qr(X)$rank!=ncol(X)||any(!is.finite(X))||any(!is.finite(y))||any(!is.finite(w)|w<=0))stop('Invalid weighted outcome design')
  if(h=='H1'){
    f<-lm.wfit(X,y,w);if(f$rank!=ncol(X)||any(!is.finite(f$coefficients)))stop('Rank-deficient weighted linear fit')
    list(beta=f$coefficients,mu=drop(X%*%f$coefficients),v=rep(1,length(y)))
  }else{
    f<-fit_glm55(X,y,w,label='weighted outcome');mu<-f$fitted.values
    list(beta=f$coefficients,mu=mu,v=mu*(1-mu))
  }
}
core55 <- function(d,W,h,cap=Inf,exact_top=0L){
  k<-outcome_design(d,W,h);X<-k$X;y<-k$y;idx<-k$idx;Z<-W$Z;b<-W$b;p<-b$p_response;B<-blocks55(b$pid);G<-B$G
  w0<-1/p[idx];w<-pmin(w0,cap);f<-fit_out55(X,y,w,h);res<-y-f$mu
  HR<-W$H;HY<-crossprod(X,X*(w*f$v));if(rcond(HR)<1e-10||rcond(HY)<1e-12)stop('Ill-conditioned joint information')
  RI<-solve(HR);YI<-solve(HY);DR<-p*(1-p);rR<-b$R-p
  XP<-matrix(0,nrow(b),ncol(X));XP[idx,]<-X;DY<-CW<-UY<-numeric(nrow(b));DY[idx]<-w*f$v
  UY[idx]<-w*res;CW[idx]<-w*(1-p[idx])*res*as.numeric(w0<cap)
  U<-XP*UY;C<-crossprod(XP,Z*CW)
  # At an exact cap kink use derivative zero, report count of nearby rows.
  kink<-if(is.finite(cap))sum(abs(w0-cap)<1e-7*max(1,cap))else 0L
  IR<-rs55(W$S%*%RI,B);IY<-rs55(U,B);I0<-(IY-IR%*%t(C))%*%YI
  V0<-crossprod(I0)*G/(G-1)
  # Invert HR-HRi with a rank-one/two Woodbury update.
  ZI<-Z%*%RI;rdel<-blocksolve55(Z,ZI,DR,rR,B);a<-rs55(ZI*rdel$t,B)
  # Cross block C-Ci matters: delete each person's cross derivative as well.
  cia<-rs55(XP*(CW*rowSums(Z*a[B$g,,drop=FALSE])),B)
  b0<-(IY-a%*%t(C)+cia)%*%YI
  # Invert HY-HYi on the resulting right hand side.
  XI<-XP%*%YI;yr<-DY*rowSums(XP*b0[B$g,,drop=FALSE]);ydel<-blocksolve55(XP,XI,DY,yr,B)
  I1<-b0+rs55(XI*ydel$t,B)
  V1<-crossprod(sweep(I1,2,colMeans(I1)))*(G-1)/G
  # Exact conditional deletion check of most influential persons (no IDs exported).
  deletion_cache<-new.env(parent=emptyenv())
  exact_delete<-function(g){
    key<-as.character(g);if(exists(key,envir=deletion_cache,inherits=FALSE))return(get(key,envir=deletion_cache,inherits=FALSE))
    keep<-B$g!=g;ko<-keep[idx];ff<-fit_glm55(Z[keep,,drop=FALSE],b$R[keep],label='deleted response')
    pp<-rep(NA_real_,nrow(b));pp[keep]<-ff$fitted.values
    beta<-fit_out55(X[ko,,drop=FALSE],y[ko],pmin(1/pp[idx[ko]],cap),h)$beta
    assign(key,beta,envir=deletion_cache);beta
  }
  isout<-tabulate(B$g[idx],G)>0;levR<-rdel$leverage;levY<-ydel$leverage
  # Person-level influence diagnostics; never exported with actual pid.
  results<-diags<-exact<-list()
  for(l in names(k$L)){
    L<-k$L[[l]];est<-sum(L*f$beta);u<-drop(I0%*%L);v<-drop(I1%*%L);vc<-v-mean(v)
    se0<-sqrt(drop(t(L)%*%V0%*%L));se1<-sqrt(drop(t(L)%*%V1%*%L))
    if(any(!is.finite(c(se0,se1)))||min(se0,se1)<=0)stop('Invalid contrast covariance')
    results[[l]]<-stat(est,se1,G-1,'ok','One-step joint deletion jackknife')
    s<-sort(vc^2,decreasing=TRUE);ord<-order(abs(v),decreasing=TRUE);q<-sum(s)
    diags[[l]]<-tibble(G=G,n_outcome_person=sum(isout),max_response_hat=max(levR),max_outcome_hat=max(levY),p99_outcome_hat=unname(quantile(levY[isout],.99)),
       max_abs_delete=max(abs(v)),max_abs_delete_over_SE=max(abs(v))/se1,top1_variance_share=s[1]/q,top5_variance_share=sum(head(s,5))/q,top10_variance_share=sum(head(s,10))/q,
       influence_concentration_ESS=q^2/sum(s^2),variance_share_nonoutcome=sum(vc[!isout]^2)/q,SE_original_joint=se0,SE_leverage_adjusted=se1,SE_ratio_JK_HC1=se1/se0,
       capped_outcome_rows=sum(w0>cap),n_near_cap_kink=kink,weight_max_outcome=max(w),weight_q99_outcome=unname(quantile(w,.99)),event_ESS=ess53(w[d$g==1]),ref_ESS=ess53(w[d$g==0]))
    if(exact_top>0L)for(j in seq_len(min(exact_top,G))){
      gi<-ord[j];msg<-'';act<-tryCatch(sum(L*(exact_delete(gi)-f$beta)),error=function(e){msg<<-conditionMessage(e);NA_real_})
      exact[[paste(l,j)]]<-tibble(rank=j,
       approx_delete_change=-v[gi],exact_delete_change=act,approx_minus_exact=-v[gi]-act,refit_ok=is.finite(act),refit_note=msg)
    }
  }
  ans<-list(results=bind_rows(results),diagnostics=bind_rows(diags),exact=bind_rows(exact),w=w,idx=idx)
  ans
}
weights55<-function(W,h,tr){
  b<-W$b;r<-b$R==1;out<-list();bal<-list();cell<-list()
  for(cap in CAPS){
    w<-pmin(b$ipw[r],cap);wr<-rep(NA_real_,nrow(b));wr[r]<-w
    tag<-tibble(Hypothesis=h,Trait=tr,Weight=capname55(cap),cap=cap)
    out[[length(out)+1L]]<-bind_cols(tag,tibble(n_risk=nrow(b),n_valid=sum(r),n_HetBi=sum(r&!is.na(b$g)),response_rate=mean(r),p_min=min(b$p_response),weight_max=max(w),weight_q95=unname(quantile(w,.95)),weight_q99=unname(quantile(w,.99)),weight_cv=sd(w)/mean(w),weight_ESS=ess53(w),event_ESS=ess53(wr[which(r&b$g==1)]),n_capped=sum(b$ipw[r]>cap)))
    for(j in seq_len(ncol(W$balance_X))){x<-W$balance_X[,j];s<-sd(x);bal[[length(bal)+1L]]<-bind_cols(tag,tibble(predictor=colnames(W$balance_X)[j],SMD_before=if(s>0)(mean(x[r])-mean(x))/s else NA_real_,SMD_after=if(s>0)(weighted.mean(x[r],w)-mean(x))/s else NA_real_))}
    cell[[length(cell)+1L]]<-mutate(b,w=wr) %>% filter(R==1,!is.na(g)) %>% group_by(g) %>% summarise(n=n(),ESS=ess53(w),max_weight=max(w),q95=unname(quantile(w,.95)),q99=unname(quantile(w,.99)),.groups='drop') %>% mutate(Hypothesis=h,Trait=tr,Weight=capname55(cap),cap=cap)
  };list(weights=bind_rows(out),balance=bind_rows(bal),cells=bind_rows(cell))
}
