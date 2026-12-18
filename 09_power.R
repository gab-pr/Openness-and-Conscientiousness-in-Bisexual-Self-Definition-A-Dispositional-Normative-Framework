valid_power52<-function(se,df)length(se)==1L&&is.finite(se)&&se>0&&length(df)==1L&&!is.na(df)&&df>0
pow2_52<-function(delta,se,df,alpha=.05){
  if(!valid_power52(se,df))return(NA_real_);z<-abs(delta)/se;c<-qt(1-alpha/2,df)
  if(is.infinite(df))pnorm(-c-z)+pnorm(z-c)else pt(-c,df,ncp=z)+pt(c,df,ncp=z,lower.tail=FALSE)
}
powdir52<-function(delta,se,df,alpha=.05,two_sided=TRUE){
  if(!valid_power52(se,df))return(NA_real_);z<-delta/se;c<-qt(1-alpha/(if(two_sided)2 else 1),df)
  if(is.infinite(df))pnorm(z-c)else pt(c,df,ncp=z,lower.tail=FALSE)
}
mdes52<-function(se,df,alpha=.05,power=.80){
  if(!valid_power52(se,df))return(NA_real_)
  f<-function(x)pow2_52(x,se,df,alpha)-power
  hi<-se*max(10,qt(1-alpha/2,df)*3);tryCatch(uniroot(f,c(0,hi),tol=1e-10)$root,error=function(e)NA_real_)
}

primary_power <- function(tab) {
  stopifnot(nrow(tab)==4L,all(tab$status=="ok"),all(is.finite(tab$est)),
    all(is.finite(tab$se)&tab$se>0),all(!is.na(tab$df)&tab$df>0),
    setequal(paste(tab$Hypothesis,tab$Trait),as.vector(outer(c("H1","H2"),TRAITS52,paste))))
  out<-list()
  for(i in seq_len(nrow(tab))) {
    z<-tab[i,];h<-z$Hypothesis;sgn<-if(z$Trait=="Openness")1 else -1
    truth<-if(h=="H1")sgn*c(0,.15,.2,.26,.3,.35,.45,.5)else sgn*log(c(1,1.25,1.4,1.6,1.8))
    for(a in c(ALPHA,ALPHA/2)) {
      md<-mdes52(z$se,z$df,a)
      out[[length(out)+1L]]<-bind_cols(z[rep(1,length(truth)),c("Hypothesis","Trait","Method","n_rows","n_target","se","df")],
        tibble(alpha=a,true_effect=truth,true_OR=if(h=="H2")exp(truth)else NA_real_,
        MDES80_abs=md,MDES80_OR_lower=if(h=="H2")exp(-md)else NA_real_,MDES80_OR_upper=if(h=="H2")exp(md)else NA_real_,
        power_two_sided=vapply(truth,pow2_52,numeric(1),se=z$se,df=z$df,alpha=a),
        power_correct_direction=vapply(truth,function(t)if(t==0)NA_real_ else powdir52(abs(t),z$se,z$df,a),numeric(1))))
    }
  }
  ans<-bind_rows(out);stopifnot(all(is.finite(ans$MDES80_abs)),all(is.finite(ans$power_two_sided)));write_table(ans,"04_primary_IPW_power")
  write_table(ans %>% select(-true_effect,-true_OR,-power_two_sided,-power_correct_direction) %>% distinct(),"04_primary_IPW_MDES")
}
