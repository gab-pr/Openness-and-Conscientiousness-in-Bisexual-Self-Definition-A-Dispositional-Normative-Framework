key53 <- function(d,h) if(h=='H1')as.character(d$pid)else paste(d$pid,d$period,sep=':')
ess53 <- function(w) if(length(w)&&all(is.finite(w))&&sum(w^2)>0)sum(w)^2/sum(w^2)else NA_real_
# Construct the two response-model populations.
risk53 <- function(h){
  if(h=='H1'){
    b <- youth %>% transmute(pid,sex,gebjahr,psample,youth_year=year,age_youth,woman=as.numeric(sex=='Women'),wave='Y')
    op0 <- do.call(cbind,lapply(c(2016,2019,2024),function(y) y>b$youth_year & adult_age_eligible(y-b$gebjahr)))
    dead <- do.call(cbind,lapply(c(2016,2019,2024),function(y) death_ineligible(b$pid,y)))
    op <- op0 & !dead
    first <- apply(op0,1,function(z)if(any(z))c(2016,2019,2024)[which(z)[1]]else NA_real_)
    prior <- so_valid %>% group_by(pid) %>% summarise(first_valid=min(syear),.groups='drop')
    b <- b %>% mutate(n_opp=rowSums(op),n_calendar_opp=rowSums(op0),first_opp=first,n_death_excluded=rowSums(op0 & dead)) %>% left_join(prior,by='pid') %>%
      mutate(prior_valid=!is.na(first_valid)&first_valid<=youth_year,calendar_eligible=n_opp>0&!prior_valid)
    audit <- b %>% summarise(Hypothesis="H1",Interval="Youth",n_calendar_before_death=sum(rowSums(op0)>0&!prior_valid),
      n_opportunities_excluded=sum(n_death_excluded[!prior_valid]),n_removed_by_death=sum(rowSums(op0)>0&n_opp==0&!prior_valid),n_risk=sum(calendar_eligible),n_undated_death_retained=sum(undated_death(pid)&calendar_eligible))
    b <- b %>% filter(calendar_eligible) %>% select(-first_valid,-prior_valid,-calendar_eligible) %>%
      left_join(A_master %>% select(pid,report_year,age_report,group),by='pid') %>%
      mutate(R=as.integer(!is.na(group)),g=case_when(group=='Bi'~1,group=='Het'~0,TRUE~NA_real_),
             cutoff=youth_year)
    stopifnot(setequal(b$pid[b$R==1],A_master$pid));assert_key(b,'pid','H1 risk')
  }else{
    parts <- lapply(1:2,function(k){
      w<-intervals52[[k]];a<-if(k==1)2016L else 2019L;z<-if(k==1)2019L else 2024L
      s<-so_valid %>% filter(syear==a,so_cat=='Het',adult_age_eligible(w$year-gebjahr),adult_age_eligible(z-gebjahr)) %>%
        transmute(pid,sex,gebjahr,psample,so_start=so_cat,woman=as.numeric(sex=='Women'),period=w$period,Interval=w$label,
                  wave=as.character(w$year),start_year=a,end_year=z,cutoff=a,age10=(w$year-gebjahr-40)/10,age10_sq=age10^2)
      death <- death_ineligible(s$pid,z)
      audit <- tibble(Hypothesis="H2",Interval=w$label,n_calendar_before_death=nrow(s),n_opportunities_excluded=sum(death),n_removed_by_death=sum(death),n_risk=sum(!death),n_undated_death_retained=sum(undated_death(s$pid)&!death))
      s <- s[!death,,drop=FALSE]
      data <- s %>% left_join(so_valid %>% filter(syear==z) %>% select(pid,so_end=so_cat),by='pid') %>%
        mutate(R=as.integer(!is.na(so_end)),g=case_when(so_end=='Bi'~1,so_end=='Het'~0,TRUE~NA_real_))
      list(data=data,audit=audit)
    })
    b <- bind_rows(lapply(parts,`[[`,'data'));audit <- bind_rows(lapply(parts,`[[`,'audit'))
    assert_key(b,c('pid','period'),'H2 risk')
    stopifnot(!any(b$pid[b$period==0&!is.na(b$g)&b$g==1]%in%b$pid[b$period==1]))
  }
  b<-arrange(b,pid,wave);ids<-sort(unique(b$pid));a<-mi_raw52(h,b,ids)
  D<-c(list(h=h,base=b,ids=ids,blocks=mi_blocks52(h)),a)
  # Prior questionnaire-record history.
  history<-bind_rows(pl_raw %>% select(pid,year=syear),yraw_codes52 %>% select(pid,year)) %>% distinct(pid,year)
  b$prior_records5<-0; b$prior_last<-0
  for(y in unique(b$cutoff)){
    ii<-which(b$cutoff==y);z<-history %>% filter(year<y,year>=y-5) %>% count(pid,name='n')
    b$prior_records5[ii]<-coalesce(z$n[match(b$pid[ii],z$pid)],0L)
    b$prior_last[ii]<-as.integer(b$pid[ii]%in%history$pid[history$year==y-1])
  }
  D$base<-b;D$eligibility_audit<-audit;D
}
response_frame53 <- function(D,tr,mode){
  E<-mi_elig52(D,if(mode=='CC')'MI1'else mode)
  a<-E$rows %>% filter(Trait==tr,if(mode=='CC')n_valid==3 else eligible)
  b<-D$base[match(paste(a$pid,a$wave),paste(D$base$pid,D$base$wave)),,drop=FALSE]
  if(!nrow(b))stop('Empty baseline risk set')
  for(t in c('Openness','Conscientiousness','Neuroticism')){
    v<-rep(NA_real_,nrow(b));n<-integer(nrow(b));iv<-if(D$h=='H1')youth_items[[t]]else adult_items[[t]]
    for(w in unique(b$wave)){
      ii<-which(b$wave==w);u<-D$v[match(b$pid[ii],D$ids),paste0('v',w,'_',iv),drop=FALSE]
      n[ii]<-rowSums(!is.na(u));v[ii]<-rowMeans(u,na.rm=TRUE)
      med<-if(any(is.finite(v[ii])))median(v[ii][is.finite(v[ii])])else 4
      v[ii[!is.finite(v[ii])]]<-med
    }
    b[[paste0('proxy_',t)]]<-v;b[[paste0('n_',t)]]<-n
  }
  s<-as.character(b$psample);s[is.na(s)|!is.finite(b$psample)|b$psample<0]<-'unknown'
  groups<-if(D$h=='H1')rep('Youth',nrow(b))else b$Interval
  b$sample_group<-s;b$sample_code<-s
  for(g in unique(groups)){
    ii<-which(groups==g);rare<-names(which(table(s[ii])<50));b$sample_group[ii[s[ii]%in%rare]]<-'other_small'
  }
  b$sample_group<-factor(b$sample_group)
  b
}
# All indicator levels are retained for balance diagnostics, independently of
# the reference categories or QR reduction used for probability estimation.
response_balance_matrix53 <- function(b,h){
  traits<-c('Openness','Conscientiousness','Neuroticism')
  numeric_names<-c('woman',if(h=='H2')c('age10','age10_sq')else character(),'prior_records5','prior_last',
    if(h=='H1')c('n_opp','n_calendar_opp')else 'period',paste0('proxy_',traits),paste0('n_',traits))
  X<-as.matrix(b[,numeric_names,drop=FALSE]);storage.mode(X)<-'double'
  for(nm in c('sample_group','sample_code',if(h=='H1')c('youth_year','first_opp')else character())){
    for(lev in sort(unique(as.character(b[[nm]])))){
      X<-cbind(X,as.numeric(as.character(b[[nm]])==lev));colnames(X)[ncol(X)]<-paste0(nm,'=',lev)
    }
  }
  for(tr in traits){
    X<-cbind(X,as.numeric(b[[paste0('n_',tr)]]==0),b$woman*b[[paste0('proxy_',tr)]])
    colnames(X)[(ncol(X)-1):ncol(X)]<-c(paste0('zero_items_',tr),paste0('woman:proxy_',tr))
  }
  stopifnot(all(is.finite(X)));X
}
# Flexible H1 calendar-year and first-opportunity indicators. The two H2
# intervals have distinct response models; their stacked scores are clustered
# on the common person ID for subsequent covariance estimation.
response_matrix53 <- function(b,h){
  b<-droplevels(b)
  if(h=='H1'){
    b$youth_year<-factor(b$youth_year);b$first_opp<-factor(b$first_opp)
  }
  traits<-c('Openness','Conscientiousness','Neuroticism')
  rhs<-c('woman',if(h=='H2')c('age10','age10_sq')else character(),'prior_records5','prior_last','sample_group',
         if(h=='H1')c('youth_year','first_opp')else character(),
         paste0('proxy_',traits),paste0('n_',traits))
  # Include a separate zero-item indicator where both categories have support.
  for(tr in traits){
    nm<-paste0('zero_items_',tr);b[[nm]]<-as.numeric(b[[paste0('n_',tr)]]==0)
    if(min(table(factor(b[[nm]],levels=0:1)))>=50)rhs<-c(rhs,nm)
  }
  rhs<-rhs[vapply(rhs,function(n)length(unique(b[[n]]))>1,logical(1))]
  X<-model.matrix(reformulate(if(length(rhs))rhs else '1'),b,na.action=na.fail)
  if('woman'%in%rhs)for(t in traits){
    nm<-paste0('proxy_',t);if(nm%in%rhs){X<-cbind(X,b$woman*b[[nm]]);colnames(X)[ncol(X)]<-paste0('woman:',nm)}
  }
  if(ncol(X)>1){s<-apply(X[,-1,drop=FALSE],2,sd);X<-X[,c(TRUE,is.finite(s)&s>1e-10),drop=FALSE]
    if(ncol(X)>1)X[,-1]<-scale(X[,-1,drop=FALSE])}
  q<-qr(X,tol=1e-8);X<-X[,sort(q$pivot[seq_len(q$rank)]),drop=FALSE]
  stopifnot(nrow(X)==nrow(b),all(is.finite(X)));X
}
response_fit_part53 <- function(b,h){
  Z<-response_matrix53(b,h);pdim<-ncol(Z)
  if(min(table(factor(b$R,levels=0:1)))<max(20,2*pdim))stop('Insufficient response/nonresponse cases for response model')
  warn<-character();fit<-withCallingHandlers(glm.fit(Z,b$R,family=binomial()),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')})
  p<-fit$fitted.values
  if(length(warn)||!isTRUE(fit$converged)||isTRUE(fit$boundary)||any(!is.finite(fit$coefficients))||fit$rank!=pdim||any(p<1e-8|p>1-1e-8))stop('Unstable response model: ',paste(warn,collapse='; '))
  list(Z=Z,p=p,coef=setNames(fit$coefficients,colnames(Z)))
}
response_fit53 <- function(b,h){
  if(!all(b$R%in%0:1))stop('Invalid response indicator')
  if(h=='H1'){
    f<-response_fit_part53(b,h);Z<-f$Z;p<-f$p;coef<-f$coef
  }else{
    groups<-split(seq_len(nrow(b)),b$Interval);stopifnot(length(groups)==2L)
    fits<-lapply(groups,function(ii)response_fit_part53(b[ii,,drop=FALSE],h))
    sizes<-vapply(fits,function(f)ncol(f$Z),integer(1));Z<-matrix(0,nrow(b),sum(sizes));p<-numeric(nrow(b));coef<-numeric();offset<-0L
    for(k in seq_along(groups)){
      ii<-groups[[k]];f<-fits[[k]];jj<-offset+seq_len(sizes[k]);Z[ii,jj]<-f$Z;p[ii]<-f$p
      coef<-c(coef,setNames(f$coef,paste0(names(groups)[k],':',names(f$coef))));offset<-offset+sizes[k]
    }
    colnames(Z)<-names(coef)
  }
  stopifnot(max(abs(plogis(drop(Z%*%coef))-p))<1e-8)
  H<-crossprod(Z,Z*(p*(1-p)));if(rcond(H)<1e-10)stop('Ill-conditioned response information')
  b$p_response<-p;b$ipw<-ifelse(b$R==1,1/p,NA_real_)
  list(b=b,Z=Z,H=H,S=Z*(b$R-p),coef=coef,h=h,balance_X=response_balance_matrix53(b,h))
}
response_diagnostics53 <- function(W,h,tr,mode){
  b<-W$b;groups<-list(Pooled=seq_len(nrow(b)))
  if(h=='H2')groups<-c(groups,split(seq_len(nrow(b)),b$Interval))
  diag<-balance<-list()
  for(k in names(groups)){
    ii<-groups[[k]];z<-b[ii,,drop=FALSE];r<-z$R==1;target<-r&!is.na(z$g);p<-z$p_response;w<-z$ipw[r]
    diag[[k]]<-tibble(Hypothesis=h,Trait=tr,Mode=mode,Interval=k,n_risk=nrow(z),n_risk_person=n_distinct(z$pid),n_valid=sum(r),n_HetBi=sum(target),n_other_valid=sum(r&!target),n_other_orientation=sum((if(h=='H1')z$group else z$so_end)=='Other',na.rm=TRUE),n_homosexual=sum((if(h=='H1')z$group else z$so_end)=='Homo',na.rm=TRUE),n_nonresponse=sum(!r),response_rate=mean(r),p_min=min(p),p_q01=unname(quantile(p,.01)),p_max=max(p),n_p_lt05=sum(p<.05),n_p_lt10=sum(p<.10),weight_max=max(w),weight_q99=unname(quantile(w,.99)),weight_mean=mean(w),weight_cv=sd(w)/mean(w),weight_ess=ess53(w),target_ess=ess53(z$ipw[target]),event_ess=ess53(z$ipw[which(target&z$g==1)]),ref_ess=ess53(z$ipw[which(target&z$g==0)]))
    X<-W$balance_X[ii,,drop=FALSE]
    balance[[k]]<-bind_rows(lapply(seq_len(ncol(X)),function(j){x<-X[,j];s<-sd(x);tibble(Hypothesis=h,Trait=tr,Mode=mode,Interval=k,predictor=colnames(X)[j],risk_mean=mean(x),response_unweighted_mean=mean(x[r]),response_weighted_mean=weighted.mean(x[r],w),SMD_before=if(s>0)(mean(x[r])-mean(x))/s else NA_real_,SMD_after=if(s>0)(weighted.mean(x[r],w)-mean(x))/s else NA_real_)}))
  }
  cell<-b %>% mutate(Interval=if(h=='H1')'Youth'else Interval) %>% group_by(Interval,sex) %>% summarise(n_risk=n(),n_valid=sum(R),n_HetBi=sum(R==1&!is.na(g)),n_event=sum(g==1,na.rm=TRUE),n_ref=sum(g==0,na.rm=TRUE),ESS_event=ess53(ipw[which(g==1)]),ESS_ref=ess53(ipw[which(g==0)]),.groups='drop') %>% mutate(Hypothesis=h,Trait=tr,Mode=mode)
  prior<-if(h=='H1')b %>% group_by(age_youth,prior_records5,prior_last) %>% summarise(n=n(),n_valid=sum(R),.groups='drop') %>% mutate(Trait=tr,Mode=mode)else tibble()
  list(diag=bind_rows(diag),cell=cell,balance=bind_rows(balance),prior=prior)
}
