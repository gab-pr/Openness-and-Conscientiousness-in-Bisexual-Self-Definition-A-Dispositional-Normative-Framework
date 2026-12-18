outcome_design <- function(d,W,h){
  b<-W$b;idx<-match(key53(d,h),key53(b,h));target<-which(b$R==1&!is.na(b$g))
  if(anyNA(idx)||anyDuplicated(idx)||!setequal(idx,target)||!all(b$g[idx]==d$g))stop('Weighted outcome frame != eligible observed contrast')
  if(min(table(factor(d$g,levels=0:1)))<MIN_GROUP)stop('Group count below minimum')
  if(h=='H1'){
    rhs<-c('g','woman',paste0('yr_',sort(unique(d$youth_year))[-1L]))
    rhs<-rhs[vapply(rhs,function(z)z%in%names(d)&&length(unique(d[[z]]))>1,logical(1))]
    y<-d$z1;main<-'g'
  }else{
    if(any(table(factor(d$period,levels=0:1),factor(d$g,levels=0:1))==0))stop('No outcome variation in an interval')
    rhs<-c('x','period','woman','age10','age10_sq');y<-d$g;main<-'x'
  }
  X<-model.matrix(reformulate(rhs),d,na.action=na.fail)
  L<-setNames(rep(0,ncol(X)),colnames(X));L[main]<-1
  list(X=X,y=y,idx=idx,L=list(Pooled=L))
}
weighted_core53 <- function(d,W,h){
  core55(d,W,h=h,cap=Inf,exact_top=0L)$results
}
