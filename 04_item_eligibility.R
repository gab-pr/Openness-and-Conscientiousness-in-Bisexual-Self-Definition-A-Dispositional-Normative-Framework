mi_blocks52 <- function(h) {
  waves <- if(h=="H1") "Y" else c("2013","2019")
  iv <- if(h=="H1") youth_items else adult_items
  bind_rows(lapply(waves,function(w)bind_rows(lapply(TRAITS52,function(tr)
    tibble(wave=w,Trait=tr,cols=list(paste0("v",w,"_",iv[[tr]])),other=list(paste0("v",w,"_",setdiff(unlist(iv,use.names=FALSE),iv[[tr]]))))))))
}
mi_candidates52 <- function(h) {
  if(h=="H1")return(A_master %>% filter(group%in%c("Het","Bi")) %>%
      mutate(g=as.numeric(group=="Bi"),woman=as.numeric(sex=="Women"),gxw=g*woman,wave="Y"))
  bind_rows(lapply(1:2,function(k){
    w<-intervals52[[k]]
    pairs[[w$pair]] %>% filter(so_start=="Het",so_end%in%c("Het","Bi")) %>%
      mutate(g=as.numeric(so_end=="Bi"),woman=as.numeric(sex=="Women"),age10=(w$year-gebjahr-40)/10,
             age10_sq=age10^2,period=w$period,Interval=w$label,wave=as.character(w$year),age_eligible=adult_age_eligible(w$year-gebjahr))
  }))
}
# 2023 personality items enter the imputation predictor matrix.
mi_raw52 <- function(h,base,ids) {
  iv<-if(h=="H1")youth_items else adult_items;items<-unlist(iv,use.names=FALSE)
  if(h=="H1"){
    r<-yraw_codes52;idx<-match(paste(ids,base$youth_year),paste(r$pid,r$year))
    raw<-as.matrix(r[idx,items,drop=FALSE]);colnames(raw)<-paste0("vY_",items)
    rec<-matrix(!is.na(idx),ncol=1,dimnames=list(NULL,"Y"))
  }else{
    b<-base[match(ids,base$pid),];r<-pl_raw;chunks<-list();records<-list()
    for(w in c(2013,2019,2023)){
      idx<-match(ids,r$pid[r$syear==w]);ii<-which(r$syear==w)[idx]
      eligible<-adult_age_eligible(w-b$gebjahr)
      ii[!eligible]<-NA_integer_;raw0<-do.call(cbind,lapply(items,function(nm)as.numeric(r[[nm]][ii])));storage.mode(raw0)<-"double"
      colnames(raw0)<-paste0("v",w,"_",items);chunks[[as.character(w)]]<-raw0;records[[as.character(w)]]<-!is.na(ii)
    }
    raw<-do.call(cbind,chunks);rec<-do.call(cbind,records)
  }
  storage.mode(raw)<-"double";v<-raw;v[!v%in%1:7]<-NA_real_
  revs<-if(h=="H1")c("ylh0016","ylh0024")else c("plh0218","plh0226")
  for(j in which(sub("^v[^_]+_","",colnames(v))%in%revs))v[,j]<-8-v[,j]
  list(raw=raw,v=v,rec=rec)
}
# Wide person-level imputation predictors.
mi_aux52 <- function(D){
  b<-D$base;ids<-D$ids
  if(D$h=="H1"){
    b<-b[match(ids,b$pid),];out<-cbind(woman=b$woman,g=b$g,gxw=b$gxw)
    for(y in sort(unique(b$youth_year))[-1L])out<-cbind(out,setNames(data.frame(as.numeric(b$youth_year==y)),paste0("yr_",y)))
  }else{
    b0<-b[match(ids,b$pid),];age<-(2013-b0$gebjahr-40)/10
    out<-cbind(woman=b0$woman,age10=age,age10_sq=age^2)
    # age in 2019 is an affine transformation; these two terms span both.
    for(w in c("2013","2019")){
      z<-b[b$wave==w,];idx<-match(ids,z$pid);entry<-as.numeric(!is.na(idx));g<-z$g[idx];g[is.na(g)]<-0
      out<-cbind(out,setNames(data.frame(entry,g,g*b0$woman,entry*b0$woman),paste0(c("entry_","event_","event_sex_","entry_sex_"),w)))
    }
  }
  out<-as.matrix(out);storage.mode(out)<-"double";stopifnot(all(is.finite(out)));out
}
mi_design52 <- function(h,base=NULL){
  if(is.null(base))base<-mi_candidates52(h)
  if(h=="H2")base<-filter(base,age_eligible)
  if(!nrow(base))stop("No candidate rows for ",h)
  assert_key(base,if(h=="H1")"pid"else c("pid","period"),"MI candidate rows")
  if(h=="H2"&&any(base$pid[base$period==0&base$g==1]%in%base$pid[base$period==1]))stop("Invalid observed risk histories")
  ids<-sort(unique(base$pid));if(h=="H1")base<-base[match(ids,base$pid),]
  a<-mi_raw52(h,base,ids);D<-c(list(h=h,base=base,ids=ids,blocks=mi_blocks52(h)),a)
  D$aux<-mi_aux52(D);D
}
mi_elig52 <- function(D,mode="MI1"){
  stopifnot(mode%in%c("MI1","MI2"));v<-D$v;raw<-D$raw;mask<-matrix(FALSE,nrow(v),ncol(v),dimnames=dimnames(v));donor<-mask;rows<-list()
  for(k in seq_len(nrow(D$blocks))){
    b<-D$blocks[k,];j<-b$cols[[1]];other<-b$other[[1]];w<-b$wave
    d<-D$base[D$base$wave==w,];ix<-match(d$pid,D$ids);a<-v[ix,j,drop=FALSE];r<-raw[ix,j,drop=FALSE]
    nv<-rowSums(!is.na(a));no<-rowSums(!is.na(v[ix,other,drop=FALSE]));rec<-D$rec[ix,w]
    allowed<-matrix(r%in%MI_CODES52,nrow(r),ncol(r));miss<-is.na(a);all_allowed<-rowSums(miss&!allowed)==0L
    ok<-rec&all_allowed&(nv>=1|(mode=="MI2"&no>=MI_MIN_OTHER52));ok[nv==3]<-TRUE
    status<-case_when(nv==3~"complete",!rec~"no_record",!all_allowed~"non_imputable_code_or_unknown",nv>0~"partial_recoverable",no>=MI_MIN_OTHER52~"all_missing_with_same_wave_evidence",TRUE~"insufficient_same_wave_evidence")
    mask[ix,j]<-miss&ok;donor[ix,j]<-!miss
    rows[[k]]<-tibble(pid=d$pid,wave=w,Trait=b$Trait,sex=d$sex,g=d$g,n_valid=nv,n_other=no,record=rec,eligibility=status,eligible=ok,n_impute=ifelse(ok,3L-nv,0L),row_index=ix,block=k)
  }
  stopifnot(!any(mask&!is.na(v)),!any(mask&donor))
  list(mask=mask,donor=donor,rows=bind_rows(rows))
}
# Complete-case reference constants.
mi_refs52<-function(h){
  bind_rows(lapply(TRAITS52,function(tr){
    if(h=="H1")mutate(h1_frame52(tr)$reference,wave="Y",Trait=tr)else
      mutate(h2_frame52(tr)$reference,wave=ifelse(Interval=="2016_2019","2013","2019"))
  }))
}
