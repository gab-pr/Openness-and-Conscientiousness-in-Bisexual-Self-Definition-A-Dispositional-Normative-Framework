adult_age_eligible <- function(age) {
  is.finite(age) & age >= ADULT_MIN_CALENDAR_AGE & age <= ADULT_MAX_CALENDAR_AGE
}
clean_num <- function(x) { v <- as.numeric(x); v[!is.finite(v) | v < 0] <- NA_real_; v }
clean_bfi <- function(x) { v <- as.numeric(x); v[!v %in% 1:7] <- NA_real_; v }
assert_cols <- function(d, cols, what) {
  absent <- setdiff(cols, names(d)); if(length(absent)) stop(what, ": missing ", paste(absent, collapse=", "))
}
assert_key <- function(d, cols, what) {
  assert_cols(d, cols, what)
  if(anyNA(d[,cols,drop=FALSE]) || anyDuplicated(d[,cols,drop=FALSE])) stop(what, ": missing or duplicate key ", paste(cols, collapse=", "))
  invisible(TRUE)
}
valid_sd <- function(x) length(x[is.finite(x)]) >= 2L && is.finite(sd(x,na.rm=TRUE)) && sd(x,na.rm=TRUE)>0
stat <- function(est=NA_real_, se=NA_real_, df=NA_real_, status="not_estimable", note="") {
  ok <- is.finite(est) && is.finite(se) && se>0 && !is.na(df) && df>0
  if(!ok) return(tibble(est=est,se=se,df=df,p=NA_real_,lo95=NA_real_,hi95=NA_real_,status=status,note=note))
  tibble(est=est,se=se,df=df,p=2*pt(-abs(est/se),df),lo95=est-qt(.975,df)*se,hi95=est+qt(.975,df)*se,
         status=status,note=note)
}
# Fixed reference statistics calculated on observed-baseline eligible reference group.
scale_reference <- function(d, ref="Stable_Het") {
  v <- d$Y1[d$group == ref]; v <- v[is.finite(v)]
  tibble(Sex="All",n_ref=length(v),mu=if(length(v))mean(v)else NA_real_,sd=if(valid_sd(v))sd(v)else NA_real_)
}
write_table <- function(x, name) {
  write.csv(x,file.path(OUT_DIR,paste0(name,".csv")),row.names=FALSE,na="")
}
