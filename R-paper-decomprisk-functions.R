validate_flist <- function(fl){
  err <- 0
  err_msg <- c("Error in assessing the validity of a flist-object:")
  test_D0 <- tryCatch({tst <- fl[["D0"]](2); length(tst)==2 && all(is.numeric(tst))}, error=function(err)return(F))
  test_D1 <- tryCatch({tst <- fl[["D1"]](2); length(tst)==2 && all(is.numeric(tst))}, error=function(err)return(F))
  test_Y0 <- tryCatch({tst <- fl[["Y0"]](2); length(tst)==2 && all(is.numeric(tst))}, error=function(err)return(F))
  test_Y1 <- tryCatch({tst <- fl[["Y1"]](2); length(tst)==2 && all(is.numeric(tst))}, error=function(err)return(F))
  if(!(test_D0 && test_D1 && test_Y0 && test_Y1)){
    err <- 1
    err_msg <- c(err_msg, paste0("The elements need to be functions such that calling e.g. 'fl[['D0']](n)' produces n (potential) event times. Test failed for: ",
                                 paste0(c("D0","D1","Y0","Y1")[which(c(!test_D0,!test_D1,!test_Y0,!test_Y1))],collapse=", ")))
  }
  #}
  list(err = err,
       msg = paste0(err_msg,collapse="\n-"))
}

as_flist <- function(fl){
  tst <- validate_flist(fl)
  if(tst$err == 1){
    stop(tst$msg)
  }
  else{
    out <- fl
    class(out) <- "flist"
    return(out)
  }
}


flist <- function(...){
  out <- list(...)
  as_flist(out)
}



# Simulates a data frame containing all potential outcomes for each individual and the observed data
sim_data <- function(n,flist,tcut,pr_trt = 0.5){
  fl <- as_flist(flist)
  
  maxt <- max(tcut)
  out <- data.frame(id=1:n,gr=sample(0:1,n,replace=T, prob = c(1-pr_trt,pr_trt)),
                    tD_c1 = fl[["D1"]](n), tD_c0 = fl[["D0"]](n),
                    tY_1c = fl[["Y1"]](n), tY_0c = fl[["Y0"]](n))
  
  out$stop_1c <- with(out, pmin(tY_1c, maxt))
  out$stop_0c <- with(out, pmin(tY_0c,maxt))
  out$event_1c <- with(out, as.numeric(tY_1c <= maxt))
  out$event_0c <- with(out, as.numeric(tY_0c <= maxt))
  
  out$stop_c1 <- with(out, pmin(tD_c1, maxt))
  out$stop_c0 <- with(out, pmin(tD_c0,maxt))
  out$event_c1 <- with(out, ifelse(tD_c1 <= maxt,2,0))
  out$event_c0 <- with(out, ifelse(tD_c0 <= maxt,2,0))
  
  out$stop_11 <- with(out, pmin(tY_1c,tD_c1,maxt))
  out$event_11 <- 0
  out$event_11[with(out, tY_1c < tD_c1 & tY_1c <= maxt)] <- 1
  out$event_11[with(out, tD_c1 <= tY_1c & tD_c1 <= maxt)] <- 2
  
  out$stop_00 <- with(out, pmin(tY_0c,tD_c0,maxt))
  out$event_00 <- 0
  out$event_00[with(out, tY_0c < tD_c0 & tY_0c <= maxt)] <- 1
  out$event_00[with(out, tD_c0 <= tY_0c & tD_c0 <= maxt)] <- 2
  
  out$stop_10 <- with(out, pmin(tY_1c,tD_c0,maxt))
  out$event_10 <- 0
  out$event_10[with(out, tY_1c < tD_c0 & tY_1c <= maxt)] <- 1
  out$event_10[with(out, tD_c0 <= tY_1c & tD_c0 <= maxt)] <- 2
  
  out$stop_01 <- with(out, pmin(tY_0c,tD_c1,maxt))
  out$event_01 <- 0
  out$event_01[with(out, tY_0c < tD_c1 & tY_0c <= maxt)] <- 1
  out$event_01[with(out, tD_c1 <= tY_0c & tD_c1 <= maxt)] <- 2
  
  out$stop_obs <- with(out, ifelse(gr==1, stop_11, stop_00))
  out$event_obs <- with(out,ifelse(gr==1, event_11, event_00))
  
  tdat <- data.frame(tstart=tcut[-length(tcut)], tstop = tcut[-1])
  
  out_long <- tidyr::expand_grid(out, tdat)
  out_long$endpt_1c <- with(out_long,ifelse((stop_1c > tstart & stop_1c <= tstop) | tstart >= stop_1c, 
                                            event_1c, 0))
  out_long$endpt_0c <- with(out_long,ifelse((stop_0c > tstart & stop_0c <= tstop) | tstart >= stop_0c, 
                                            event_0c, 0))
  out_long$endpt_c1 <- with(out_long,ifelse((stop_c1 > tstart & stop_c1 <= tstop) | tstart >= stop_c1, 
                                            event_c1, 0))
  out_long$endpt_c0 <- with(out_long,ifelse((stop_c0 > tstart & stop_c0 <= tstop) | tstart >= stop_c0, 
                                            event_c0, 0))
  
  out_long$endpt_11 <- with(out_long,ifelse((stop_11 > tstart & stop_11 <= tstop) | tstart >= stop_11, 
                                            event_11, 0))
  out_long$endpt_10 <- with(out_long,ifelse((stop_10 > tstart & stop_10 <= tstop) | tstart >= stop_10, 
                                            event_10, 0))
  out_long$endpt_01 <- with(out_long,ifelse((stop_01 > tstart & stop_01 <= tstop) | tstart >= stop_01, 
                                            event_01, 0))
  out_long$endpt_00 <- with(out_long,ifelse((stop_00 > tstart & stop_00 <= tstop) | tstart >= stop_00, 
                                            event_00, 0))
  
  out_long$endpt_obs <- with(out_long, ifelse((stop_obs > tstart & stop_obs <= tstop) | tstart > stop_obs,
                                              event_obs, 0))
  rownames(out) <- NULL
  rownames(out_long) <- NULL
  
  list("data"=out,
       "data_long" = out_long,
       "tcut" = tcut,
       "flist"=fl)
}


# Compute the true effects within a simulated sample
# sim_obj expected to be output from sim_data()
true_effects_from_sim <- function(sim_obj){
  dd <- sim_obj[["data"]]
  tc <- sort(sim_obj[["tcut"]])
  # all effects to zero at time 0
  out <- list(time = min(tcut), prY_1c = 0, prY_0c = 0, prD_c1 = 0, prD_c0 = 0,
              prY_11 = 0, prY_10 = 0, prY_01 = 0, prY_00 = 0,
              prD_11 = 0, prD_10 = 0, prD_01 = 0, prD_00 = 0,
              TE_y = 0, INTref_y = 0, INTmed_y = 0, PIE_y = 0,
              TE_d = 0, INTref_d = 0, INTmed_d = 0, PIE_d = 0)
  # go through each time interval specified by time_cut and compute cumulative incidences
  for(i in 2:(length(tc))){
    tt <- tc[i]
    out$time[i] <- tt
    out$prY_1c[i] <- mean(dd$event_1c == 1 & dd$stop_1c <= tt)
    out$prY_0c[i] <- mean(dd$event_0c == 1 & dd$stop_0c <= tt)
    out$prD_c1[i] <- mean(dd$event_c1 == 2 & dd$stop_c1 <= tt)
    out$prD_c0[i] <- mean(dd$event_c0 == 2 & dd$stop_c0 <= tt)
    out$prY_11[i] <- mean(dd$event_11 == 1 & dd$stop_11 <= tt)
    out$prD_11[i] <- mean(dd$event_11 == 2 & dd$stop_11 <= tt)
    out$prY_10[i] <- mean(dd$event_10 == 1 & dd$stop_10 <= tt)
    out$prD_10[i] <- mean(dd$event_10 == 2 & dd$stop_10 <= tt)
    out$prY_01[i] <- mean(dd$event_01 == 1 & dd$stop_01 <= tt)
    out$prD_01[i] <- mean(dd$event_01 == 2 & dd$stop_01 <= tt)
    out$prY_00[i] <- mean(dd$event_00 == 1 & dd$stop_00 <= tt)
    out$prD_00[i] <- mean(dd$event_00 == 2 & dd$stop_00 <= tt)
  }
  out$TE_y <- out$prY_11 - out$prY_00
  out$CDE_y <-  out$prY_1c - out$prY_0c
  out$INTref_y <-  out$prY_10 - out$prY_00 - out$prY_1c + out$prY_0c
  out$INTmed_y <-  out$prY_11 - out$prY_10 - out$prY_01 + out$prY_00
  out$PIE_y <- out$prY_01 - out$prY_00
  out$TE_d <- out$prD_11 - out$prD_00
  out$CDE_d <- out$prD_c1 - out$prD_c0
  out$INTref_d <- out$prD_01 - out$prD_00 - out$prD_c1 + out$prD_c0
  out$INTmed_d <- out$prD_11 - out$prD_01 - out$prD_10 + out$prD_00
  out$PIE_d <- out$prD_10 - out$prD_00
  out$NDE_y <- out$prY_10 - out$prY_00
  out$NIE_y <- out$prY_11 - out$prY_10
  out$TDE_y <- out$prY_11 - out$prY_01
  out$NDE_d <- out$prD_01 - out$prD_00
  out$NIE_d <- out$prD_11 - out$prD_01
  out$TDE_d <- out$prD_11 - out$prD_10
  out_cinc <- data.frame(out)
  
  
  tlen <- c(0,diff(tc))
  out_rmst <- data.frame(lapply(out, \(x)-cumsum(tlen*x)))
  out_rmst$time <- out$time
  
  res <- list("cinc" = out_cinc,
              "rmst" = out_rmst,
              "time_cut" = tc)
  class(res) <- c("dcmpeff","list")
  res
}

# Plot the true decomposition effects form simulated data

plot.dcmpeff  <- function(obj, type="cinc", event = "both", effects=c("TE","CDE","INTref","INTmed","PIE"), lwd=1.5){
  if(!tolower(type)%in%c("cinc","rmst","both")){stop("Available choices for 'type' are 'cinc' or 'rmst' or 'both'")}
  if(!tolower(event)%in%c("y","d","both")){stop("Available choices for 'event' are 'Y', 'D' or 'both'")}
  if(tolower(type) == "both" & tolower(event)=="both"){stop("Using 'type' = 'both' and 'event' = 'both' not supported")}

  check_effects(effects)
  tp <- tolower(type)
  ev <- tolower(event)
  incl_eff <- switch(ev, both = c(paste0(effects, "_y"), paste0(effects,"_d")),
                     y = paste0(effects,"_y"),
                     d = paste0(effects, "_d"))
  cincs <- obj$cinc[,c("time",incl_eff)]
  rmsts <- obj$rmst[,c("time",incl_eff)]
  
  ## construct dataframe containing the desired effects
  #  incl_eff <- if(event == "both"){c(paste0(effects, "_y"), paste0(effects,"_d"))}else{paste0(effects,"_",tolower(event))}
  if(tp=="both"){
    dd_est <- rbind.data.frame(cincs |> dplyr::mutate(ef__ = "Cinc"),
                               rmsts |> dplyr::mutate(ef__ = "RMST")) |> 
      dplyr::select(time, dplyr::all_of(incl_eff), ef__)
  }else{
    dd_est <- switch(tp, cinc=cincs, rmst=rmsts) |> dplyr::select(time, dplyr::all_of(incl_eff)) |> dplyr::mutate(ef__ = NA)
  }
  
  gg <- dd_est |> 
    tidyr::pivot_longer(cols=tidyr::all_of(incl_eff), names_to="Effect", values_to="val") |> 
    dplyr::mutate(Response = factor(toupper(substr(Effect, nchar(Effect), nchar(Effect))),levels=c("Y","D")),
                  Response = dplyr::case_when(tp == "both" ~ factor(paste0(Response," (", ef__,")"), levels = c("Y (Cinc)", "D (Cinc)", "Y (RMST)", "D (RMST)")),
                                              ev == "both" ~ factor(Response, levels=c("Y","D")),
                                              TRUE ~ Response),
                  Effect = factor(gsub("_d|_y","",Effect), levels=effects)) |> 
    dplyr::filter(!is.na(Effect)) |> 
    ggplot2::ggplot(ggplot2::aes(x=time, y=val))+
    ggplot2::geom_step(linewidth=lwd)+
    ggplot2::facet_grid(Response ~ Effect, scales="free")+
    ggplot2::theme_bw()+
    ggplot2::geom_hline(yintercept = 0,lty=2,col="grey50")
  
  ylb <- switch(tp, rmst = "Restricted survival time", cinc = "Cumulative risk", both = "Effect size")
  gg + ggplot2::ylab(ylb)
}

check_effects <- function(effs){
  available_effects <- c("TE","CDE","INTref","INTmed","PIE","NDE","NIE","TDE")
  if(any(!tolower(effs)%in%tolower(available_effects))){
    bad_effs <- which(!tolower(effs)%in%tolower(available_effects))
    if(length(bad_effs) == length(effs)){
      return(stop("None of the effects were recognised. Available effects are: ", paste0(available_effects,collapse=", ")))
    }else{
      return(warning(paste0("Following effects were not recognised and were discarded: ", paste0(effs[bad_effs], collapse=", "))))
    }
  }
}

# Plots the decomposition effects estimated by fit_logit()
plot.dcmpfit <- function(fit, type="cinc", event = "both", effects = c("TE","CDE","INTref","INTmed","PIE"), ci = .95, ci_type = "quantile"){
  if(!tolower(type)%in%c("cinc","rmst","both")){stop("Available choices for 'type' are 'cinc' or 'rmst' or 'both'")}
  if(!tolower(event) %in% c("y","d","both")){stop("Available choices for 'event' are 'Y', 'D' or 'both'")}
  if(!tolower(ci_type)%in%c("quantile","wald")){stop("Available choices for 'ci_type' are 'quantile' or 'wald'")}
  check_effects(effects)
  time_var <- fit$time_var
  tp <- tolower(type)
  ev <- tolower(event)
  cincs <- fit$Estimates$cinc
  rmsts <- fit$Estimates$rmst
  names(cincs)[which(names(cincs)==time_var)] <- "time"
  names(rmsts)[which(names(rmsts)==time_var)] <- "time"
  ## construct dataframe containing the desired effects
  incl_eff <- if(event == "both"){c(paste0(effects, "_y"), paste0(effects,"_d"))}else{paste0(effects,"_",tolower(event))}
  if(tp=="both"){
    dd_est <- rbind.data.frame(cincs |> dplyr::mutate(ef__ = "Cinc"),
                               rmsts |> dplyr::mutate(ef__ = "RMST")) |> 
      dplyr::select(time, dplyr::all_of(incl_eff), ef__)
  }else{
    dd_est <- switch(tp, cinc=cincs, rmst=rmsts) |> dplyr::select(time, dplyr::all_of(incl_eff)) |> dplyr::mutate(ef__ = NA)
  }
  
  gg <- dd_est |> 
    tidyr::pivot_longer(cols=tidyr::all_of(incl_eff), names_to="Effect", values_to="val") |> 
    dplyr::mutate(Response = factor(toupper(substr(Effect, nchar(Effect), nchar(Effect))),levels=c("Y","D")),
                  Response = dplyr::case_when(tp == "both" ~ factor(paste0(Response," (", ef__,")"), levels = c("Y (Cinc)", "D (Cinc)", "Y (RMST)", "D (RMST)")),
                                              ev == "both" ~ factor(Response, levels=c("Y","D")),
                                              TRUE ~ Response),
                  Effect = factor(gsub("_d|_y","",Effect), levels=effects)) |> 
    dplyr::filter(!is.na(Effect)) |> 
    ggplot2::ggplot(ggplot2::aes(x=time, y=val))+
    ggplot2::geom_step()+
    ggplot2::facet_grid(Response ~ Effect, scales="free")+
    ggplot2::theme_bw()+
    ggplot2::geom_hline(yintercept = 0,lty=2,col="grey50")
  
  
  if(is.numeric(ci) & !is.null(fit$bs)){
    if(ci <= 0 | ci >= 1){
      stop("ci must be in the open interval (0,1)")
    }
    cincs_bs <- fit$bs$cinc
    rmsts_bs <- fit$bs$rmst
    names(cincs_bs)[which(names(cincs_bs)==time_var)] <- "time"
    names(rmsts_bs)[which(names(rmsts_bs)==time_var)] <- "time"
    if(type == "both"){
      dd_bs <- rbind.data.frame(cincs_bs |> dplyr::select(time, iter, dplyr::all_of(incl_eff)) |> dplyr::mutate(ef__ = "Cinc"),
                                rmsts_bs |> dplyr::select(time, iter, dplyr::all_of(incl_eff)) |> dplyr::mutate(ef__ = "RMST"))
      gr_list <- list(time = dd_bs$time,
                      ef__ = dd_bs$ef__)
    }else{
      dd_bs <- switch(tp, cinc = cincs_bs, rmst = rmsts_bs) |> dplyr::mutate(ef__ = NA)
      gr_list <- list(time = dd_bs$time)
    }
    
    if(tolower(ci_type) == "quantile"){
      dd_low <- aggregate(dd_bs[,incl_eff], gr_list, FUN = \(x)quantile(x, (1-ci)/2))
      dd_up <- aggregate(dd_bs[,incl_eff], gr_list, FUN = \(x)quantile(x, 1-(1-ci)/2))
      #  dd_low <- dd_bs |> dplyr::group_by(time) |> dplyr::summarise(dplyr::across(CDE_y:TE_d, ~quantile(.x,.025)))
      #  dd_up <- dd_bs |> dplyr::group_by(time) |> dplyr::summarise(dplyr::across(CDE_y:TE_d, ~quantile(.x,.975)))
    }
    if(tolower(ci_type) == "wald"){
      dd_sd <- aggregate(dd_bs[,incl_eff], gr_list, FUN = sd)
      dd_low <- cbind.data.frame(time = dd_sd[,names(gr_list)],dd_est[,incl_eff] + qnorm((1-ci)/2)*dd_sd[,incl_eff])
      dd_up <- cbind.data.frame(time = dd_sd[,names(gr_list)],dd_est[,incl_eff] + qnorm(1-(1-ci)/2)*dd_sd[,incl_eff])
    }
    
    cis <- lapply(list("low" = dd_low, "up" = dd_up),\(ddd){
      if(!"ef__" %in% names(ddd)){ddd$ef__ <- NA}
      ddd |> 
        tidyr::pivot_longer(cols=tidyr::all_of(incl_eff), names_to="Effect", values_to="val") |> 
        dplyr::mutate(Response = factor(toupper(substr(Effect, nchar(Effect), nchar(Effect))),levels=c("Y","D")),
                      Response = dplyr::case_when(tp == "both" ~ factor(paste0(Response," (", ef__,")"), levels = c("Y (Cinc)", "D (Cinc)", "Y (RMST)", "D (RMST)")),
                                                  ev == "both" ~ factor(Response, levels=c("Y","D")),
                                                  TRUE ~ Response),
                      Effect = factor(gsub("_d|_y","",Effect), levels=effects)) |> 
        dplyr::filter(!is.na(Effect))
    })
    low <- cis$low
    up <- cis$up
    
    gg <- gg + 
      ggplot2::geom_step(data = low,lty=2)+
      ggplot2::geom_step(data = up, lty=2)
  }
  ylb <- switch(tp, rmst = "Restricted survival time", cinc = "Cumulative risk", both = "Estimate")
  #  ylb <- dplyr::case_when(tp=="rmst" ~ "Restricted survival time", tp == "cinc" ~ "Cumulative incidence", tp=="both" ~ "Effect size")
  
  gg + ggplot2::ylab(ylb)
}


# Expands a "standard" survival data consisting of one row per individual into an 
# interval-type data containing the statuses at the end of each interval determined by the vector of timepoints

# data:                     data frame with one row per individual
# t1:                       stopping times
# event:                    the events that occurred at the exit times
# tcut:                     vector of the discrete time points
# t0:                       starting times
# time_label, event_label:  names to be given for the variables for time and statuses at each time
# c_ind:                    value given for censored observations
dat2long <- function(data, t1, event, tcut, t0 = NULL, time_label="time", event_label="endpt", c_ind = 0){
  
  if(missing(t1)){
    stop("Use argument t1 to specify stopping times")
  }
  stops <- eval(substitute(t1),data, parent.frame())
  # if the result is a string, t1 was likely meant to name the stopping time variable in the data
  if(length(stops) == 1 & is.character(stops)){
    stops <- data[[stops]]
  }
  if(!is.numeric(stops)){
    stop("Stopping times need to be numeric")
  }
  
  # same thing with starting times; set to 0 by default, or min(tcut) if (for some reason) tcut has times less than zero
  starts <- if(is.null(t0)){rep(min(0,min(tcut)), length(stops))}else{eval(substitute(t0),data, parent.frame())}
  if(length(starts) == 1 & is.character(starts)){
    starts <- data[[starts]]
  }
  if(!is.numeric(starts)){
    stop("Starting times need to be numeric")
  }
  
  if(length(stops) != length(starts)){
    stop("Starting and stoppping times not of the same length")
  }
  
  i0 <- findInterval(starts, tcut, left.open=F) # starting time = tcut[i0]
  i0[i0==0] <- 1 # starting times before the first time point are truncated to the first time
  i1 <- findInterval(stops,tcut, left.open=T) + 1 # follow-up stops at tcut[i1]
  i1 <- pmin(i1, length(tcut))
  
  evs <- eval(substitute(event), data, parent.frame())
  if(length(evs) == 1 & is.character(evs)){
    evs <- data[[evs]]
  }
  if(length(evs) != length(stops)){
    stop("Stopping times and events not of the same length")
  }
  evs[i1 > length(tcut)] <- c_ind # FU ends at censored if the event time is beyond the last time point
  
  if(!missing(data)){
    dd <- data
    dd$orig_row_id <- 1:nrow(data)
  }else{
    dd <- data.frame(orig_row_id = 1:length(evs))
    dd[[event_label]] <- evs
    dd[["t0"]] <- starts
    dd[["t1"]] <- stops
  }
  
  
  # remove rows where the stopping time not strictly greater than starting time
  bad_rows <- which(starts >= stops | i1 <= 1 | i0 >= length(tcut))
  if(length(bad_rows) > 0){
    warning(sprintf("Found some rows with starting time >= stopping time; %d rows removed", length(bad_rows)))
    i0 <- i0[-bad_rows]; i1 <- i1[-bad_rows]; evs <- evs[-bad_rows]
    dd <- dd[-bad_rows,]
  }
  
  rows <- rep(seq_len(nrow(dd)), i1 - i0) # gives vector of indices, each index repeated the number of intervals that the corresponding row in original data stayed in the follow-up
  ii <- unlist(Map(seq, i0, i1 - 1)) # for each starting interval - stopping interval -pair in the orig data, lists the indices of all intervals the individual will start during FU
  # e.g. if the entry time of the 2nd row is within the 3rd interval and the stopping time in within the 7th,
  # the values in the corresponding indices of ii and rows are c(3,4,5,6) and c(2,2,2,2), respectively
  
  out <- dd[rows, ] # repeat the rows in the original data corresponding to the long version
  out[[paste0(time_label,"0")]] <- tcut[ii] # the actual times corresponding to the interval indices 
  out[[time_label]]  <- tcut[ii + 1] # the actual stopping times of the intervals
  out[[event_label]] <- c_ind # set up the end-of-interval statuses at censored
  out[[event_label]][cumsum(i1-i0)] <- evs # 'evs' contains the statuses at end of follow up corresponding to the rows of orig data; 
  # cumsum(i1-i0) gives a vector of indices of the last intervals corresponding to the rows of original data; these are the intervals that end with the events 'evs'
  
  rownames(out) <- NULL
  out
}