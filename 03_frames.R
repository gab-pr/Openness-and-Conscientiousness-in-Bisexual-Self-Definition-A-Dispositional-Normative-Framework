h1_frame52 <- function(tr) {
  d <- A_master %>% inner_join(youth_scores[[tr]] %>% transmute(pid,Y1=mean_complete),by="pid",relationship="one-to-one") %>% filter(group%in%c("Bi","Het"),is.finite(Y1))
  ref <- scale_reference(d,"Het") %>% filter(Sex=="All")
  d <- d %>% mutate(g=as.numeric(group=="Bi"),woman=as.numeric(sex=="Women"),z1=(Y1-ref$mu)/ref$sd)
  for(y in sort(unique(d$youth_year))) d[[paste0("yr_",y)]] <- as.numeric(d$youth_year==y)
  list(data=d,reference=ref)
}
intervals52 <- list(list(pair="P1619",year=2013L,period=0L,label="2016_2019"),list(pair="P1924",year=2019L,period=1L,label="2019_2024"))
h2_raw52 <- function(tr,k) {
  w<-intervals52[[k]]
  p<-pairs[[w$pair]] %>% filter(so_end%in%c("Het","Bi"),so_start=="Het")
  b<-adult_scores[[tr]] %>% filter(year==w$year) %>% transmute(pid,Y1=mean_complete)
  p %>% inner_join(b,by="pid",relationship="one-to-one") %>% filter(adult_age_eligible(w$year-gebjahr),is.finite(Y1)) %>%
    mutate(g=as.numeric(so_end=="Bi"),woman=as.numeric(sex=="Women"),age10=(w$year-gebjahr-40)/10,age10_sq=age10^2,period=w$period,Interval=w$label)
}
h2_frame52 <- function(tr) {
  refs<-list();frames<-list()
  for(k in 1:2){
    d<-h2_raw52(tr,k);r<-scale_reference(d,"Stable_Het") %>% filter(Sex=="All")
    refs[[k]]<-mutate(r,Interval=intervals52[[k]]$label,Trait=tr)
    d$x<-(d$Y1-r$mu)/r$sd
    frames[[k]]<-d
  }
  s<-bind_rows(frames);assert_key(s,c("pid","period"),"H2 frame")
  if(any(!is.finite(s$x)))stop("Non-finite H2 score; invalid baseline reference for ",tr)
  if(any(s$pid[s$period==0&s$g==1]%in%s$pid[s$period==1]))stop("2019 orientation inconsistent across intervals")
  list(data=s,reference=bind_rows(refs))
}

result_row <- function(q,d,h,tr,method) {
  bind_cols(tibble(Hypothesis=h,Trait=tr,Method=method,
    Scale=if(h=="H1")"pooled_Het_youth_SD"else"interval_specific_HH_baseline_SD",
    n_rows=nrow(d),n_person=n_distinct(d$pid),n_repeated=n_distinct(d$pid[duplicated(d$pid)]),
    n_target=sum(d$g==1),n_ref=sum(d$g==0),n_target_person=n_distinct(d$pid[d$g==1]),n_ref_person=n_distinct(d$pid[d$g==0])),q)
}
# Holm adjustment across the two trait tests within each hypothesis and specification.
finish_results <- function(x) {
  x %>% group_by(Hypothesis,Method,Mode,Weight) %>% group_modify(function(d,k) {
    stopifnot(nrow(d)==2L,setequal(d$Trait,TRAITS52))
    d$p_holm <- p.adjust(d$p,method="holm",n=2L); d
  }) %>% ungroup() %>% mutate(OR=ifelse(Hypothesis=="H2",exp(est),NA_real_),
    OR_lo95=ifelse(Hypothesis=="H2",exp(lo95),NA_real_),OR_hi95=ifelse(Hypothesis=="H2",exp(hi95),NA_real_))
}
