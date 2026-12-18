# Reproduce the article's analyses from SOEP-Core v42 Stata files.
# From the repository directory: source("run_analysis.R")
local({
  repo <- normalizePath(getwd(),mustWork=TRUE)
  if(!file.exists(file.path(repo,"code","01_helpers.R")))stop("Set the working directory to the repository root.")
  packages <- c("haven","dplyr","tibble","tidyr","mice")
  absent <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(absent))stop("Install required packages: ",paste(absent,collapse=", "))
  if(packageVersion("dplyr")<"1.1.1")stop("Install dplyr >= 1.1.1")
  suppressPackageStartupMessages({library(dplyr);library(tibble);library(tidyr);library(haven)})
  SOEP_DIR <- Sys.getenv("SOEP_DIR",unset="")
  if(!nzchar(SOEP_DIR)||!dir.exists(SOEP_DIR))stop("Set SOEP_DIR to the directory containing the SOEP-Core v42 Stata files.")
  STAGE <- Sys.getenv("SOEP_STAGE",unset="all")
  if(!STAGE%in%c("primary","all"))stop("SOEP_STAGE must be primary or all")
  OUT_DIR <- Sys.getenv("SOEP_OUTPUT_DIR",unset=file.path(repo,"results",STAGE))
  dir.create(OUT_DIR,recursive=TRUE,showWarnings=FALSE)
  OUT_DIR <- normalizePath(OUT_DIR,mustWork=TRUE)
  YOUTH_CALENDAR_AGE <- 17L
  ADULT_MIN_CALENDAR_AGE <- 19L
  ADULT_MAX_CALENDAR_AGE <- 100L
  TRAITS52 <- c("Openness","Conscientiousness")
  ALPHA <- .05
  MIN_GROUP <- 10L
  MIN_DF <- 4L
  MI_M52 <- 50L
  MI_ITER52 <- 10L
  MI_CHAINS52 <- 5L
  MI_DONORS52 <- 5L
  MI_CODES52 <- c(-1,-9)
  MI_MIN_OTHER52 <- 2L
  CAPS <- c(Inf,20,10)
  EXACT_TOP <- 5L
  SEED <- 20261268L
  set.seed(SEED,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  writeLines(capture.output(sessionInfo()),file.path(OUT_DIR,"session_info.txt"))
  write.csv(data.frame(stage=STAGE,status="running"),file.path(OUT_DIR,"run_manifest.csv"),row.names=FALSE)
  for(f in c("01_helpers.R","02_data.R","03_frames.R","04_item_eligibility.R",
             "05_response_weights.R","06_primary_IPW.R","07_IPW_MI.R","08_joint_leverage.R","09_power.R"))
    source(file.path(repo,"code",f),local=environment())
  primary <- mi <- leverage <- refs_out <- diagnostics <- balance <- cells <- trace <- list()
  influence <- deletion <- capweights <- capbalance <- capcells <- list()
  prior <- eligibility <- prepared <- list()
  # First complete the primary models and weighting diagnostics for both designs.
  for(h in c("H1","H2")) {
    message("Preparing ",h)
    R <- risk53(h)
    D <- mi_design52(h)
    if(h=="H1") {
      stopifnot(all(R$base$age_youth==YOUTH_CALENDAR_AGE),
                all(D$base$age_youth==YOUTH_CALENDAR_AGE),
                all(adult_age_eligible(D$base$age_report)),
                all(D$base$report_year>D$base$youth_year))
    } else {
      stopifnot(all(adult_age_eligible(as.numeric(R$base$wave)-R$base$gebjahr)),
                all(adult_age_eligible(R$base$start_year-R$base$gebjahr)),
                all(adult_age_eligible(R$base$end_year-R$base$gebjahr)),
                all(adult_age_eligible(as.numeric(D$base$wave)-D$base$gebjahr)),
                all(adult_age_eligible(D$base$age_start)),
                all(adult_age_eligible(D$base$age_end)))
    }
    refs <- mi_refs52(h)
    refs_out[[h]] <- mutate(refs,Hypothesis=h)
    eligibility[[h]] <- R$eligibility_audit
    mi_verify_cc52(D,refs)
    E <- mi_elig52(D,"MI1"); E$rows$eligible <- E$rows$n_valid==3
    for(tr in TRAITS52) {
      k <- paste(h,tr,sep="_");message("Primary IPW: ",k)
      b <- response_frame53(R,tr,"CC")
      a <- filter(E$rows,Trait==tr,eligible)
      stopifnot(setequal(paste(b$pid[b$R==1&!is.na(b$g)],b$wave[b$R==1&!is.na(b$g)]),paste(a$pid,a$wave)))
      W <- response_fit53(b,h)
      q <- response_diagnostics53(W,h,tr,"CC")
      diagnostics[[k]] <- q$diag; balance[[k]] <- q$balance; cells[[k]] <- q$cell; prior[[k]] <- q$prior
      d <- mi_frame52(D,E,D$v,refs,tr)
      z <- core55(d,W,h=h,cap=Inf,exact_top=EXACT_TOP)
      primary[[k]] <- result_row(z$results,d,h,tr,"IPW_joint_jackknife") %>% mutate(Mode="CC",Weight="uncapped")
      influence[[k]] <- mutate(z$diagnostics,Hypothesis=h,Trait=tr,Weight="uncapped",cap=Inf)
      deletion[[k]] <- mutate(z$exact,Hypothesis=h,Trait=tr,Weight="uncapped",cap=Inf)
      if(h=="H1") {
        # Uncapped primary estimate is also the reference for the capped estimates.
        for(cap in CAPS) {
          j <- if(is.infinite(cap))z else core55(d,W,h=h,cap=cap,exact_top=EXACT_TOP)
          kc <- paste(k,capname55(cap),sep="_")
          leverage[[kc]] <- result_row(j$results,d,h,tr,"IPW_joint_jackknife") %>% mutate(Mode="CC",Weight=capname55(cap),cap=cap)
          if(is.finite(cap)){
            influence[[kc]] <- mutate(j$diagnostics,Hypothesis=h,Trait=tr,Weight=capname55(cap),cap=cap)
            deletion[[kc]] <- mutate(j$exact,Hypothesis=h,Trait=tr,Weight=capname55(cap),cap=cap)
          }
        }
        w <- weights55(W,h,tr)
        capweights[[k]] <- w$weights; capbalance[[k]] <- w$balance; capcells[[k]] <- w$cells
      }
    }
    if(STAGE=="all")prepared[[h]] <- list(R=R,D=D,refs=refs)
  }
  p <- finish_results(bind_rows(primary))
  j <- finish_results(bind_rows(leverage))
  stopifnot(nrow(p)==4L,nrow(j)==6L,all(p$status=="ok"),all(j$status=="ok"))
  write_table(p,"01_primary_IPW")
  write_table(j,"03_H1_sensitivity_leverage")
  primary_power(p)
  write_table(bind_rows(refs_out),"reference_constants")
  write_table(bind_rows(eligibility),"mortality_eligibility_counts")
  write_table(orientation_audit,"orientation_harmonization_counts")
  write_table(bind_rows(diagnostics),"response_weight_diagnostics")
  write_table(bind_rows(balance),"response_covariate_balance")
  write_table(bind_rows(cells),"response_sample_counts")
  write_table(bind_rows(prior),"H1_prior_participation_counts")
  inf <- bind_rows(influence)
  write_table(filter(inf,Weight=="uncapped"),"primary_influence_summary")
  write_table(filter(inf,Hypothesis=="H1"),"H1_influence_summary")
  # Aggregate deletion comparisons without exporting individual records.
  del <- bind_rows(deletion) %>% group_by(Hypothesis,Trait,Weight,cap) %>%
    summarise(n_checks=n(),n_success=sum(refit_ok),
              max_abs_exact_change=if(any(refit_ok))max(abs(exact_delete_change[refit_ok]))else NA_real_,
              max_abs_difference=if(any(refit_ok))max(abs(approx_minus_exact[refit_ok]))else NA_real_,.groups="drop")
  write_table(filter(del,Weight=="uncapped"),"primary_deletion_check_summary")
  write_table(filter(del,Hypothesis=="H1"),"H1_deletion_check_summary")
  write_table(bind_rows(capweights),"H1_weight_diagnostics")
  write_table(bind_rows(capbalance),"H1_covariate_balance")
  write_table(bind_rows(capcells),"H1_outcome_group_weight_diagnostics")
  if(STAGE=="all"){
    # Use the same response and outcome specifications for the MI sensitivities.
    for(h in c("H1","H2")){
      R<-prepared[[h]]$R;D<-prepared[[h]]$D;refs<-prepared[[h]]$refs
      for(mode in c("MI1","MI2")){
        W <- setNames(vector("list",length(TRAITS52)),TRAITS52)
        E <- mi_elig52(D,mode)
        for(tr in TRAITS52){
          k<-paste(h,mode,tr,sep="_");message("Response model: ",k)
          b<-response_frame53(R,tr,mode);a<-filter(E$rows,Trait==tr,eligible)
          stopifnot(setequal(paste(b$pid[b$R==1&!is.na(b$g)],b$wave[b$R==1&!is.na(b$g)]),paste(a$pid,a$wave)))
          W[[tr]]<-response_fit53(b,h);q<-response_diagnostics53(W[[tr]],h,tr,mode)
          diagnostics[[k]]<-q$diag;balance[[k]]<-q$balance;cells[[k]]<-q$cell;prior[[k]]<-q$prior
        }
        message("Multiple imputation and IPW: ",h," / ",mode)
        z<-mi_run52(augment_aux53(D,W),refs,mode,W)
        k<-paste(h,mode,sep="_");mi[[k]]<-z$results;trace[[k]]<-mutate(z$trace,Hypothesis=h,Mode=mode)
      }
    }
    m<-finish_results(bind_rows(mi));stopifnot(nrow(m)==8L,all(m$status=="ok"))
    write_table(m,"02_sensitivity_IPW_MI")
    write_table(bind_rows(diagnostics),"response_weight_diagnostics")
    write_table(bind_rows(balance),"response_covariate_balance")
    write_table(bind_rows(cells),"response_sample_counts")
    write_table(bind_rows(prior),"H1_prior_participation_counts")
    write_table(bind_rows(trace),"MI_chain_diagnostics")
  }
  write_table(tibble(package=packages,version=vapply(packages,function(p)as.character(packageVersion(p)),character(1))),"package_versions")
  write_table(tibble(stage=STAGE,status="complete",primary_rows=nrow(p),H1_sensitivity_rows=nrow(j),MI_rows=if(STAGE=="all")nrow(m)else 0L),"run_manifest")
  message("Results: ",OUT_DIR)
})
