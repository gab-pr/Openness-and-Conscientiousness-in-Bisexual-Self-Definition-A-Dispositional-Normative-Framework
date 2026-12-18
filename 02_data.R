read_selected <- function(file, required, optional=character()) {
  # Named tidyselect vectors can rename columns; preserve raw SOEP names.
  required <- unname(required)
  optional <- unname(optional)
  path <- file.path(SOEP_DIR,file)
  if(!file.exists(path)) stop("Missing required file: ",path)
  hdr <- haven::read_dta(path,n_max=0)
  assert_cols(hdr,required,file)
  haven::read_dta(path,col_select=all_of(unique(c(required,intersect(optional,names(hdr))))))
}
num_or_na <- function(d,nm) if(nm %in% names(d)) as.numeric(d[[nm]]) else rep(NA_real_,nrow(d))
pp <- read_selected("ppathl.dta",c("pid","syear","sex","gebjahr","todjahr","netto"),c("psample"))
pp <- pp %>% mutate(pid=as.numeric(pid),syear=as.numeric(syear),sex_num=clean_num(sex),birth=clean_num(gebjahr),psample=num_or_na(.,"psample"),todjahr=as.numeric(todjahr),netto=as.numeric(netto))
assert_key(pp,c("pid","syear"),"ppathl")
pp_valid <- pp %>% filter(sex_num %in% 1:2,birth>1900,birth<=syear)
pp_conf <- pp_valid %>% group_by(pid) %>% summarise(n_sex=n_distinct(sex_num),n_birth=n_distinct(birth),.groups="drop")
# Consistent demographic records.
ppath_df <- pp_valid %>% semi_join(filter(pp_conf,n_sex==1,n_birth==1),by="pid") %>% arrange(pid,syear) %>% group_by(pid) %>%
  summarise(sex=factor(ifelse(first(sex_num)==1,"Men","Women"),levels=c("Men","Women")),gebjahr=first(birth),psample=first(psample[is.finite(psample)&psample>=0],default=NA_real_),.groups="drop")
assert_key(ppath_df,"pid","person demographics")
adult_items <- list(Openness=c("plh0215","plh0220","plh0225"),Conscientiousness=c("plh0212","plh0218","plh0222"),Neuroticism=c("plh0216","plh0221","plh0226"))
youth_items <- list(Openness=c("ylh0013","ylh0018","ylh0023"),Conscientiousness=c("ylh0010","ylh0016","ylh0020"),Neuroticism=c("ylh0014","ylh0019","ylh0024"))
so_cols <- c("pld0298_h","pld0298_v1","pld0298_v2","pld0298_v3","pld0298_v4")
pl_raw <- read_selected("pl.dta",c("pid","syear",unlist(adult_items, use.names = FALSE)),so_cols)
if(!any(so_cols %in% names(pl_raw))) stop("No orientation variable found")
pl_raw <- pl_raw %>% mutate(pid=as.numeric(pid),syear=as.numeric(syear))
assert_key(pl_raw,c("pid","syear"),"pl")
# Death year and earliest confirmed-deceased tracking status.
# A missing year of death alone does not date a death to a particular wave.
first_or_inf <- function(x) if(length(x))min(x)else Inf
last_tracking_year <- max(pp$syear,na.rm=TRUE)
mortality <- pp %>% group_by(pid) %>% summarise(
  death_year=first_or_inf(todjahr[is.finite(todjahr)&todjahr>=1900&todjahr<=last_tracking_year]),
  first_confirmed_dead=first_or_inf(syear[which(netto==99)]),
  death_year_unknown=any(todjahr==-1,na.rm=TRUE),.groups="drop")
assert_key(mortality,"pid","mortality tracking")
# A questionnaire record or a realized personal interview in the same year
# establishes an assessment opportunity even when death occurs later that year.
alive_interview <- bind_rows(pl_raw %>% select(pid,syear),
  pp %>% filter(netto %in% c(10,12,15,16,19)) %>% select(pid,syear)) %>% distinct(pid,syear)
alive_keys <- paste(alive_interview$pid,alive_interview$syear,sep=":")
death_ineligible <- function(pid,year){
  stopifnot(length(year)==1L||length(year)==length(pid))
  year<-rep_len(year,length(pid));i<-match(pid,mortality$pid)
  dy<-mortality$death_year[i];ds<-mortality$first_confirmed_dead[i]
  dy[is.na(dy)]<-Inf;ds[is.na(ds)]<-Inf
  boundary<-pmin(dy,ds)
  boundary<year | (boundary==year & !paste(pid,year,sep=":")%in%alive_keys)
}
undated_death <- function(pid){
  i<-match(pid,mortality$pid)
  coalesce(mortality$death_year_unknown[i]&!is.finite(mortality$death_year[i])&!is.finite(mortality$first_confirmed_dead[i]),FALSE)
}
# Map each original questionnaire version before using the harmonized fallback.
orientation_code <- function(x,other=NA_real_,refusal=4){
  case_when(x==1~"Het",x==2~"Homo",x==3~"Bi",!is.na(other)&x==other~"Other",
            x==refusal~"Refusal",TRUE~NA_character_)
}
so_wave <- pl_raw %>% filter(syear %in% c(2016,2019,2024)) %>%
  transmute(pid,syear,raw_h=num_or_na(.,"pld0298_h"),raw_v1=num_or_na(.,"pld0298_v1"),raw_v2=num_or_na(.,"pld0298_v2"),raw_v3=num_or_na(.,"pld0298_v3"),raw_v4=num_or_na(.,"pld0298_v4")) %>%
  mutate(cat_v1=orientation_code(raw_v1,other=4,refusal=5),
         cat_v2=orientation_code(raw_v2),cat_v3=orientation_code(raw_v3,other=5),
         cat_v4=orientation_code(raw_v4,other=5),cat_h=orientation_code(raw_h),
         cat_specific=case_when(syear==2016~cat_v1,syear==2019~coalesce(cat_v3,cat_v2),syear==2024~cat_v4),
         conflict=coalesce(syear==2019 & !is.na(cat_v2)&!is.na(cat_v3)&cat_v2!=cat_v3,FALSE) |
           coalesce(!is.na(cat_specific)&cat_h%in%c("Het","Bi","Homo")&cat_specific!=cat_h,FALSE),
         selected_cat=coalesce(cat_specific,cat_h),
         so_cat=case_when(!conflict&selected_cat%in%c("Het","Homo","Bi","Other")~selected_cat,TRUE~NA_character_),
         is_sample_q=syear==2019&!is.na(cat_v3),
         status=case_when(conflict~"code_conflict",!is.na(so_cat)~so_cat,selected_cat=="Refusal"~"refusal",TRUE~"missing_or_inapplicable")) %>%
  inner_join(ppath_df,by="pid") %>% mutate(age_so=syear-gebjahr,death_excluded=death_ineligible(pid,syear))
so_valid <- so_wave %>% filter(!is.na(so_cat),adult_age_eligible(age_so),!death_excluded)
if(!all(c(2016,2019,2024) %in% so_valid$syear)) stop("At least one orientation wave has no valid reports; check v42 mapping")
# Aggregate harmonization counts for the three assessment waves.
orientation_audit <- so_wave %>% count(syear,status,death_excluded,name="n")
pair_map <- function(a,b) case_when(a=="Het" & b=="Het"~"Stable_Het",a=="Bi" & b=="Bi"~"Stable_Bi",a=="Homo" & b=="Homo"~"Stable_Homo",a=="Het" & b=="Bi"~"Het_to_Bi",a=="Het" & b=="Homo"~"Het_to_Homo",a=="Bi" & b=="Het"~"Bi_to_Het",a=="Homo" & b=="Het"~"LG_to_Het",a=="Bi" & b=="Homo"~"Bi_to_LG",a=="Homo" & b=="Bi"~"LG_to_Bi",TRUE~NA_character_)
build_pair <- function(a,b) {
  x <- so_valid %>% filter(syear==a) %>% select(pid,sex,gebjahr,psample,so_start=so_cat,age_start=age_so,sq_start=is_sample_q)
  y <- so_valid %>% filter(syear==b) %>% select(pid,so_end=so_cat,age_end=age_so,sq_end=is_sample_q)
  inner_join(x,y,by="pid") %>% mutate(pair=paste(a,b,sep="_"),start_year=a,end_year=b,group=pair_map(so_start,so_end),sample_q=sq_start|sq_end)
}
pairs <- list(P1619=build_pair(2016,2019),P1924=build_pair(2019,2024))
pl_items <- pl_raw %>% filter(syear %in% c(2013,2019)) %>% select(pid,year=syear,all_of(unlist(adult_items, use.names = FALSE))) %>%
  mutate(across(-c(pid,year),clean_bfi))
assert_cols(pl_items, unlist(adult_items, use.names = FALSE), "adult BFI after selection")
pl_items <- pl_items %>% mutate(across(all_of(c("plh0218","plh0226")),~8-.)) %>%
  inner_join(ppath_df %>% select(pid,gebjahr),by="pid") %>% filter(adult_age_eligible(year-gebjahr)) %>% select(-gebjahr)
assert_key(pl_items,c("pid","year"),"adult BFI")
yfile <- if(file.exists(file.path(SOEP_DIR,"youthl.dta"))) "youthl.dta" else "jugendl.dta"
yraw <- read_selected(yfile,c("pid","syear",unlist(youth_items, use.names = FALSE)))
yraw_codes52 <- yraw %>% transmute(pid=as.numeric(pid),year=as.numeric(syear),across(all_of(unlist(youth_items,use.names=FALSE)),as.numeric))
yraw <- yraw %>% transmute(pid=as.numeric(pid),year=as.numeric(syear),across(all_of(unlist(youth_items, use.names = FALSE)),clean_bfi))
assert_cols(yraw, unlist(youth_items, use.names = FALSE), "youth BFI after selection")
yraw <- yraw %>% mutate(across(all_of(c("ylh0016","ylh0024")),~8-.)) %>% inner_join(ppath_df,by="pid") %>%
  mutate(age_youth=year-gebjahr,n_any=rowSums(!is.na(across(all_of(unlist(youth_items, use.names = FALSE)))))) %>% filter(age_youth == YOUTH_CALENDAR_AGE)
assert_key(yraw,c("pid","year"),"youth BFI")
# Common assessment date, chosen before scoring or orientation classification.
youth <- yraw %>% filter(n_any>=2) %>% arrange(pid,desc(n_any),year) %>% distinct(pid,.keep_all=TRUE)
first_so <- youth %>% select(pid,youth_year=year) %>% inner_join(so_valid %>% select(pid,report_year=syear,group=so_cat,age_report=age_so,sample_q=is_sample_q),by="pid",relationship="many-to-many") %>%
  arrange(pid,report_year) %>% distinct(pid,.keep_all=TRUE) %>% filter(report_year>youth_year)
A_master <- youth %>% select(pid,sex,gebjahr,psample,youth_year=year,age_youth) %>% inner_join(first_so,by=c("pid","youth_year"))
# Complete three-item mean.
score_items <- function(d,items) {
  x <- as.matrix(d[,items,drop=FALSE]); n <- rowSums(!is.na(x)); m <- rowMeans(x,na.rm=TRUE)
  tibble(pid=d$pid,year=d$year,n_valid=n,mean_complete=ifelse(n==length(items),m,NA_real_))
}
adult_scores <- lapply(adult_items,function(iv) score_items(pl_items,iv))
youth_scores <- lapply(youth_items,function(iv) score_items(youth,iv))
