## Function to estimate the decomposition effects

# formula_list: formulas for the two logit-models
# data:         data in the long format
# tcut:         time discretization
# event_var:    name of the variable containing status at each time point
# time_var:     name of the variable containing the time points
# trt_var:      name of the treatment variable
# id_var:       name of the variable indicating individual identifier
# newdata:      dataframe describing the target population (further described below)
fit_logit <- function(formula_list, data, tcut, event_var, time_var, trt_var,
                      id_var="orig_row_id", event_labels = c("Y" = 1, "D" = 2), 
                      trt_labels = c("Untreated"=0, "Treated"=1),
                      newdata=NULL, bs=T, n_bs = 500){
  t0 <- Sys.time()
  
  if(!(is.character(time_var) & length(time_var)==1)){
    stop("time_var needs to be a string specifying the time variable in the data")
  }
  if(!time_var%in%names(data)){
    stop("time_var not found in data")
  }
  badtimes <- which(!data[[time_var]] %in% tcut)
  if(length(badtimes) > 0){
    data <- data[-badtimes,]
    warning(paste0("Found ",length(badtimes)," rows with times that are not included in tcut. These rows were removed. ",
                   "Recall that there needs to be, for each individual, one row per each timepoint in tcut that they are considered to be in the follow up,",
                   "and the the timepoint is to be indicated in time_var"))
  }
  
  
  if(!(is.character(event_var) & length(event_var) == 1)){
    stop("'event_var' needs to be a string specifying the name of the event variable in data")
  }
  if(!event_var%in%names(data)){
    stop("event_var not found in data")
  }
  if(!(is.character(trt_var) & length(trt_var) == 1)){
    stop("'trt_var' needs to be a string specifying the name of the treatment variable in data")
  }
  if(!trt_var %in% names(data)){
    stop("trt_var not found in data")
  }
  
  ev_inds <- unique(data[[event_var]]) #check all event types found in data
  # all but those given in event_labels interpreted as censorings
  c_inds <- ev_inds[!ev_inds %in% c(event_labels[["Y"]], event_labels[["D"]])]
  if(length(c_inds) > 1){
    message(paste0("Following event labels are interpreted as censoring: ", paste0(c_inds,collapse=", ")))
  }
  
  # check that there are both events in the data
  if(sum(data[[event_var]] == event_labels[["Y"]]) == 0){
    warning("No Y events in the data")
  }
  if(sum(data[[event_var]] == event_labels[["D"]]) == 0){
    warning("No D events in the data")
  }
  
  # identify the treatment levels
  if(length(unique(na.omit(data[[trt_var]]))) != 2){
    stop("More or less than two unique treatment levels found")
  }
  if(!(length(trt_labels) == 2 & all(trt_labels%in%data[[trt_var]]))){
    trt_vals_uniq <- sort(unique(data[[trt_var]]))
    trt_labels <- c("Untreated" = trt_vals_uniq[1], "Treated" = trt_vals_uniq[2])
    warning(paste0("could not interpret argument trt_labels; the following treatment coding is assumed:\n",trt_labels[1]," = Untreated\n",trt_labels[2],
                   " = Treated"))
  }
  if(is.null(names(trt_labels))){
    names(trt_labels) <- c("Untreated","Treated")
    message("Names not found for trt_labels so the first value is interpreted as 'Untreated' and second as 'Treated'")
  }
  
  
  dat <- data
  
  
  # covariates used in the models
  covsY <- all.vars(delete.response(terms(as.formula(formula_list[["Y"]]), data=dat)))
  covsD <- all.vars(delete.response(terms(as.formula(formula_list[["D"]]), data=dat)))
  covs <- unique(c(covsY,covsD))
  covs <- covs[!covs%in%c(event_var, trt_var, time_var)]
  
  if(!all(covs %in% names(dat))){
    badcovind <- which(!covs%in%names(dat))
    stop(paste0("Following covariates were found in the formulas but not found in data: ", paste0(covs[badcovind], collapse=", ")))
  }
  
  # variable name w_pr__ will be used to refer to covariate strata probabilities; in the unlikely case that this clashes with the name of some other relevant
  # variable, an error is thrown
  if("w_pr__" %in% c(covs, event_var, trt_var, time_var)){
    stop("variable name 'w_pr__' is reserved to be used as the covariate stratum probability; please do not use it as a covariate, event_var, trt_var or time_var")
  }
  if("w_ind__" %in% c(covs, event_var, trt_var, time_var)){
    stop("variable name 'w_ind__' is reserved for internal use; please do not use it as a covariate, event_var, trt_var or time_var")
  }
  
  # newdata represents the population over which the effects are computed.
  # Each row is taken to represent one covariate stratum, and the prevalence of that stratum can be specified in a variable w_pr;
  # if not specified the prevalences for all strata are taken to be 1/nrow(newdata). 
  # Rows with identical covariate combinations are pooled together to make the data more compact; since all the groups are expanded to contain all timepoints in tcut, the
  # the objects can become very large and processing very slow. If there are continuous covariates, however, no row is duplicated and we must operate with
  # grouped vectors of length nrow(newdata)*length(tcut) containing nrow(newdata) groups.
  # Estimating confidence intervals by resampling from the asymptotic parameter joint distribution will deal with a vector of length
  # nrow(newdata)*length(tcut)*n_bs, with nrow(newdata)*n_bs groups
  
  if(!is.null(newdata) && is.data.frame(newdata)){
    # newdata needs to contain all model covariates; otherwise cant use predict()
    if(!all(covs %in% names(newdata))){
      stop(paste0("The following covariates seem to be included in the model formulas but not found in newdata:\n",
                  paste0(covs[!covs%in%names(newdata)], collapse=", ")))
    }
    
    # check if covariate strata probabilities are given by user
    if('w_pr__'%in%names(newdata)){
      checksum <- abs(sum(newdata[["w_pr__"]])-1) < sqrt(.Machine$double.eps) # check that the given stratum probs sum to 1 and rescale if not
      if(!checksum){
        newdata[["w_pr__"]] <- newdata[["w_pr__"]]/sum(newdata[["w_pr__"]])
        warning("newdata[['w_pr__']] did not sum to 1 and have been rescaled")
      }
    }else{
      # if newdata contains some variables not belonging to covs but sum to 1, give a warning in case one of these were meant to 
      # represent the covariate strata probabilities
      if(ncol(newdata) > length(covs) && any(apply(newdata[,which(!names(newdata)%in%covs)], 2, \(x)abs(sum(x)-1) < .Machine$double.eps))){
        warning("The covariate probabilities are set to 1/nrow(newdata). However, newdata contains variables not belonging to covs but do sum to 1. If one of these was meant to represent the covariate strata probabilities, please rename it as 'w_pr__'")
      }
      newdata[["w_pr__"]] <- 1/nrow(newdata)
    }
    
    # if there are no covariates, no need to specify a target population as everyone is exchangeable to one another
    if(length(covs)==0){
      w_dat <- data.frame(w_ind__=1, w_pr__=1)
    }else{
      # group identical covariate combinations together
      w_dat <- newdata |> 
        na.omit() |> 
        dplyr::group_by(dplyr::across(dplyr::all_of(covs))) |> 
        dplyr::summarise(w_pr__ = sum(w_pr__),.groups="drop") |> 
        dplyr::mutate(w_ind__ = dplyr::row_number())
    }
    
  }else{ # if newdata is not specified, construct it from the given data. This requires an id_var since the data is in long format
    if(!all(id_var %in% names(dat))){
      stop("id_var not found in data. Give a valid id_var or specify newdata directly")
    }
    
    if(length(covs)==0){
      w_dat <- data.frame(w_ind__ = 1, w_pr__ = 1)
    }else{
      w_dat <- dat |>
        dplyr::select(dplyr::all_of(c(covs,id_var))) |> 
        na.omit() |>
        dplyr::distinct() |> 
        dplyr::select(dplyr::all_of(covs)) |> 
        dplyr::group_by(dplyr::across(dplyr::everything())) |>
        dplyr::count(name = "w_pr__") |> 
        dplyr::ungroup() |> 
        dplyr::mutate(w_pr__ = w_pr__/sum(w_pr__),
                      w_ind__ = dplyr::row_number())
    }
  }
  ###
  
  ## Set up the datasets to be passed to the two logit models
  # Individuals experiencing D event at time t_k are not at risk for the Y event at that time
  ind_D_ev <- which(dat[[event_var]] == event_labels[["D"]])
  dat_Y <- dat[-ind_D_ev,]
  dat_D <- dat
  
  add_lhs <- function(formula, lhs) {
    reformulate(attr(terms(formula), "term.labels"), response = lhs)
  }
  
  formulaY <- as.formula(formula_list$Y)
  formulaY <- add_lhs(formulaY, paste0("I(",event_var," == ",event_labels[["Y"]],")"))
  formulaD <- as.formula(formula_list$D)
  formulaD <- add_lhs(formulaD, paste0("I(",event_var," == ",event_labels[["D"]],")"))
  
  t_premod <- Sys.time()
  #fit logit models
  mod_y <- glm(formulaY, dat_Y, family="binomial")
  mod_d <- glm(formulaD, dat_D, family="binomial")
  
  t_postmod <- Sys.time()
  
  
  tcut <- sort(tcut)
  
  trt_l0 <- names(trt_labels[1])
  trt_l1 <- names(trt_labels[2])
  trt_v0 <- trt_labels[1]
  trt_v1 <- trt_labels[2]
  
  #w_dat$w_ind__ <- 1:nrow(w_dat)
  pred_dat2 <- w_dat |> 
    tidyr::expand_grid(tcut[-1],c(trt_v0, trt_v1)) |>
    `names<-`(c(colnames(w_dat),time_var, trt_var)) |> 
    dplyr::arrange(dplyr::pick(dplyr::all_of(time_var)))
  
  t_precomp <- Sys.time()
  
  hzY <- predict(mod_y, pred_dat2, type="response")
  hzD <- predict(mod_d, pred_dat2, type="response")
  
  trt_info <- list("vname" = trt_var,
                   "v1" = trt_v1,
                   "v0" = trt_v0)
  est_list <- eff_fun(pred_dat2, hzY, hzD, time_var, trt_info)
  
  t_postcomp <- Sys.time()
  t_prebs <- Sys.time()
  
  if(bs && n_bs > 2){
    cc_y <- MASS::mvrnorm(n = n_bs, mu = coef(mod_y), Sigma = vcov(mod_y)) # sample of size n_bs from the joint parameter sampling distribution
    cc_d <- MASS::mvrnorm(n = n_bs, mu = coef(mod_d), Sigma = vcov(mod_d))
    
    bs_y <- model.matrix(mod_y$formula[-2], pred_dat2, xlev = mod_y$xlevels, contrasts.arg=mod_y$contrasts) %*% t(cc_y) # linear predictors for each sample
    bs_d <- model.matrix(mod_d$formula[-2], pred_dat2, xlev = mod_d$xlevels, contrasts.arg = mod_d$contrasts) %*% t(cc_d)
    
    bs_y <- exp(bs_y)/(1+exp(bs_y)) # transform to the probability scale
    bs_d <- exp(bs_d)/(1+exp(bs_d))
    
    # discrete time hazards in a single long vector
    hzY_bs <- as.vector(t(bs_y))
    hzD_bs <- as.vector(t(bs_d))
    
    out_bs <- bs_fun(pred_dat2, hzY_bs, hzD_bs, n_bs, time_var, trt_info)
  }else{
    out_bs <- list("cinc" = NULL,
                   "rmst" = NULL,
                   "prob" = NULL)
  }
  
  t_postbs <- Sys.time()
  out <- list(
    "Estimates" = est_list,
    "bs" = out_bs,
    "Models" = list("Y" = mod_y,
                    "D" = mod_d),
    "data" = list("All" = dat,
                  "Y" = dat_Y,
                  "D" = dat_D,
                  "W" = w_dat),
    "trt_var" = trt_var,
    "trt_labels" = trt_labels,
    "event_var" = event_var,
    "event_labels" = event_labels,
    "time_var" = time_var,
    "n_bs" = n_bs,
    "tcut" = tcut,
    "comparison" = paste0(trt_l1," (",trt_v1,") \u2212 ", trt_l0," (",trt_v0,")"),
    "runtime" = list("total" = Sys.time() - t0,
                     "glmfit" = t_postmod - t_premod,
                     "effects" = t_postcomp - t_precomp,
                     "bs" = t_postbs - t_prebs)
  )
  class(out) <- c("dcmpfit")
  
  out
}

eff_fun <- \(pred_dat2, hzY, hzD, time_var, trt_info){
  trt_var <- trt_info$vname
  trt_v1 <- trt_info$v1
  trt_v0 <- trt_info$v0
  # collect variables to keep track of
  w_inds <- pred_dat2$w_ind__
  trt <- pred_dat2[[trt_var]]
  times <- pred_dat2[[time_var]]
  w_pr <- pred_dat2$w_pr__
  
  # P(Y_k = 0) = \prod_{j=1}^k (1 - P(Y_j=1 | Y_{j-1} = 0)), that is, the cumulative product of one minus the discrete times hazards
  SY <- ave(x = hzY, w_inds, trt, FUN = \(xx)cumprod(1-xx))
  SD <- ave(x = hzD, w_inds, trt, FUN = \(xx)cumprod(1-xx))
  SY_lag <- ave(x = SY, w_inds, trt, FUN = \(xx)c(1,xx[-length(xx)]))
  SD_lag <- ave(x = SD, w_inds, trt, FUN = \(xx)c(1,xx[-length(xx)]))
  
  # same-world probabilities
  prY_single <- ave(hzY*SY_lag*SD, w_inds, trt, FUN = cumsum)
  prD_single <- ave(hzD*SY_lag*SD_lag, w_inds, trt, FUN = cumsum)
  
  # controlled probabilities
  prY_c <- ave(hzY*SY_lag, w_inds, trt, FUN = cumsum)
  prD_c <- ave(hzD*SD_lag, w_inds, trt, FUN = cumsum)
  
  # cross-world probabilities
  # swap the untreated values in place of the treated and vice versa
  inds1 <- as.numeric(which(trt == trt_v1)) # indices of the original vector containing the treated values
  inds0 <- as.numeric(which(trt == trt_v0)) # same for untreated
  
  # check that the time and covariate strata are in the same order within both treatment groups
  if(!(all.equal(times[inds1], times[inds0]) && all.equal(w_inds[inds1], w_inds[inds0]))){
    stop("something went wrong with computing the effect estimates")
  }
  
  SD_swap <- vector("double", length = length(SD))
  SD_swap[inds1] <- SD[inds0] # put untreated values in the places of the treated
  SD_swap[inds0] <- SD[inds1] # treated values in the places of the untreated
  SY_lag_swap <- vector("double", length = length(SY_lag))
  SY_lag_swap[inds1] <- SY_lag[inds0]
  SY_lag_swap[inds0] <- SY_lag[inds1]
  
  # use the same grouping as before but the swapped versions of SY_lag and SD so the quantities corresponding to Y will use the 
  # untreated survival probabilities of D with the treated probabilities of Y and so on
  # this will produce the probabilities P(Y_k^{a, a*} = 1) and P(Y_k^{a^*, a} = 1) and similarly for D
  prY_cross <- ave(hzY*SY_lag*SD_swap, w_inds, trt, FUN = cumsum)
  prD_cross <- ave(hzD*SY_lag_swap*SD_lag, w_inds, trt, FUN = cumsum)
  
  # extract the probabilities in each world and sum over the covariate distribution
  tt <- times[inds1]
  wi <- w_inds[inds1]
  ww <- w_pr[inds1]
  
  # compute the average cumulative incidences (=probabilities) weighted by the background covariate distribution
  rs <- \(x){rowsum(x*ww, tt, reorder=F)}
  
  prY_11 <- rs(prY_single[inds1])
  prY_00 <- rs(prY_single[inds0])
  prY_1c <- rs(prY_c[inds1])
  prY_0c <- rs(prY_c[inds0])
  prY_10 <- rs(prY_cross[inds1])
  prY_01 <- rs(prY_cross[inds0])
  
  prD_11 <- rs(prD_single[inds1])
  prD_00 <- rs(prD_single[inds0])
  prD_c1 <- rs(prD_c[inds1])
  prD_c0 <- rs(prD_c[inds0])
  prD_10 <- rs(prD_cross[inds0])
  prD_01 <- rs(prD_cross[inds1])
  
  # compute the effects;
  CDE_y <- prY_1c-prY_0c
  INTref_y <- prY_10-prY_00-prY_1c+prY_0c
  INTmed_y <- prY_11-prY_10-prY_01+prY_00
  PIE_y <- prY_01 - prY_00
  TE_y <- prY_11 - prY_00
  NDE_y <- prY_10 - prY_00
  NIE_y <- prY_11 - prY_10
  TDE_y <- prY_11 - prY_01
  CDE_d <- prD_c1-prD_c0
  INTref_d <- prD_01-prD_00-prD_c1+prD_c0
  INTmed_d <- prD_11-prD_10-prD_01+prD_00
  PIE_d <- prD_10 - prD_00
  TE_d <- prD_11 - prD_00
  NDE_d <- prD_01 - prD_00
  NIE_d <- prD_11 - prD_01
  TDE_d <- prD_11 - prD_10
  
  tt_new <- unique(tt)
  est_cinc <- data.frame("time"=tt_new, CDE_y, CDE_d, INTref_y, INTref_d, INTmed_y, INTmed_d, PIE_y, PIE_d, TE_y, TE_d, NDE_y, NDE_d,
                         NIE_y, NIE_d, TDE_y, TDE_d) |> 
    `rownames<-`(NULL)
  est_rmst <- cbind.data.frame(time = tt_new, apply(est_cinc[,-1], 2, \(x)-c(0,cumsum(diff(tt_new)*x[-length(x)]))))
  est_prob <- data.frame("time"=tt_new, prY_1c, prY_0c, prY_11, prY_10, prY_01, prY_00, prD_c1, prD_c0, prD_11, prD_01, prD_10, prD_00) |> 
    `rownames<-`(NULL)
  names(est_cinc)[1] <- time_var
  names(est_rmst)[1] <- time_var
  names(est_prob)[1] <- time_var
  
  return(list("cinc" = est_cinc,
              "rmst" = est_rmst,
              "prob" = est_prob))
  
}
bs_fun <- \(pred_dat2, hzY_bs, hzD_bs, n_bs, time_var, trt_info){
  trt_var <- trt_info$vname
  trt_v1 <- trt_info$v1
  trt_v0 <- trt_info$v0
  # grouping variables
  w_inds_bs <- rep(pred_dat2$w_ind__, each = n_bs)
  trt_bs <- rep(pred_dat2[[trt_var]], each = n_bs)
  iter_bs <- rep(1:n_bs, nrow(pred_dat2))
  gr_bs <- interaction(w_inds_bs, trt_bs, iter_bs)
  
  # which timepoint each index corresponds to:
  tt_bs <- rep(pred_dat2[[time_var]], each = n_bs)
  ww_bs <- rep(pred_dat2$w_pr__, each = n_bs) # also the probabilities corresponding to each covariate stratum
  
  
  # compute survival probabilities
  SY_bs <- ave(hzY_bs, gr_bs, FUN = \(x)cumprod(1-x))
  SD_bs <- ave(hzD_bs, gr_bs, FUN = \(x)cumprod(1-x))
  
  SY_lag_bs <- ave(SY_bs, gr_bs, FUN = \(x)c(1, x[-length(x)]))
  SD_lag_bs <- ave(SD_bs, gr_bs, FUN = \(x)c(1, x[-length(x)]))
  
  # same-world probabilities
  prY_single_bs <- ave(hzY_bs*SY_lag_bs*SD_bs, gr_bs, FUN = cumsum)
  prD_single_bs <- ave(hzD_bs*SY_lag_bs*SD_lag_bs, gr_bs, FUN = cumsum)
  
  # controlled probabilities
  prY_c_bs <- ave(hzY_bs*SY_lag_bs, gr_bs, FUN = cumsum)
  prD_c_bs <- ave(hzD_bs*SD_lag_bs, gr_bs, FUN = cumsum)
  
  # cross-world probabilities
  # swap the untreated values in place of the treated and vice versa
  i1_bs <- as.numeric(which(trt_bs == trt_v1)) # indices of the original vector containing the treated values
  i0_bs <- as.numeric(which(trt_bs == trt_v0)) # same for untreated
  SD_swap_bs <- vector("double", length = length(SD_bs))
  SD_swap_bs[i1_bs] <- SD_bs[i0_bs] # put untreated values in the places of the treated
  SD_swap_bs[i0_bs] <- SD_bs[i1_bs] # treated values in the places of the untreated
  SY_lag_swap_bs <- vector("double", length = length(SY_lag_bs))
  SY_lag_swap_bs[i1_bs] <- SY_lag_bs[i0_bs]
  SY_lag_swap_bs[i0_bs] <- SY_lag_bs[i1_bs]
  
  # use the same grouping variable as before but the swapped versions of SY_lag and SD so the quantities corresponding to Y will use the 
  # untreated survival probabilities of D with the treated probabilities of Y and so on
  # this will produce the probabilities P(Y_k^{a, a*} = 1) and P(Y_k^{a^*, a} = 1) and similarly for D
  prY_cross_bs <- ave(hzY_bs*SY_lag_bs*SD_swap_bs, gr_bs, FUN = cumsum)
  prD_cross_bs <- ave(hzD_bs*SY_lag_swap_bs*SD_lag_bs, gr_bs, FUN = cumsum)
  # extract the probabilities in each world
  
  tt2_bs <- tt_bs[i0_bs]
  ii2_bs <- iter_bs[i0_bs]
  wi2_bs <- w_inds_bs[i0_bs]
  ww2_bs <- ww_bs[i0_bs]
  gr2_bs <- interaction(tt2_bs,ii2_bs)
  
  rs <- \(x)rowsum(x*ww2_bs, gr2_bs, reorder=FALSE)
  prY_11_bs <- rs(prY_single_bs[i1_bs])
  prY_00_bs <- rs(prY_single_bs[i0_bs])
  prY_1c_bs <- rs(prY_c_bs[i1_bs])
  prY_0c_bs <- rs(prY_c_bs[i0_bs])
  prY_10_bs <- rs(prY_cross_bs[i1_bs])
  prY_01_bs <- rs(prY_cross_bs[i0_bs])
  
  prD_11_bs <- rs(prD_single_bs[i1_bs])
  prD_00_bs <- rs(prD_single_bs[i0_bs])
  prD_c1_bs <- rs(prD_c_bs[i1_bs])
  prD_c0_bs <- rs(prD_c_bs[i0_bs])
  prD_10_bs <- rs(prD_cross_bs[i0_bs])
  prD_01_bs <- rs(prD_cross_bs[i1_bs])
  
  # just to check that the grouping variables were in the exact same order when swapping trt0 indices and trt1 indices
  if(!(all.equal(tt_bs[i0_bs], tt_bs[i1_bs]) && all.equal(w_inds_bs[i0_bs], w_inds_bs[i1_bs]) && all.equal(iter_bs[i0_bs], iter_bs[i1_bs]) && all.equal(ww_bs[i0_bs], ww_bs[i1_bs]))){
    stop("Something went wrong computing bootstrap estimates")
  }
  
  # compute the effects 
  CDE_y_bs <- prY_1c_bs - prY_0c_bs
  INTref_y_bs <- prY_10_bs - prY_00_bs - prY_1c_bs + prY_0c_bs
  INTmed_y_bs <- prY_11_bs-prY_10_bs-prY_01_bs+prY_00_bs
  PIE_y_bs <- prY_01_bs - prY_00_bs
  TE_y_bs <- prY_11_bs - prY_00_bs
  CDE_d_bs <- prD_c1_bs - prD_c0_bs
  INTref_d_bs <- prD_01_bs - prD_00_bs - prD_c1_bs + prD_c0_bs
  INTmed_d_bs <- prD_11_bs - prD_10_bs - prD_01_bs + prD_00_bs
  PIE_d_bs <- prD_10_bs - prD_00_bs
  TE_d_bs <- prD_11_bs - prD_00_bs
  NDE_y_bs <- prY_10_bs - prY_00_bs
  NIE_y_bs <- prY_11_bs - prY_10_bs
  TDE_y_bs <- prY_11_bs - prY_01_bs
  NDE_d_bs <- prD_01_bs - prD_00_bs
  NIE_d_bs <- prD_11_bs - prD_01_bs
  TDE_d_bs <- prD_11_bs - prD_10_bs
  
  tt__<- rep(unique(tt2_bs),each = n_bs)
  iter__ <- rep(1:n_bs, length(unique(tt2_bs)))
  outt_cinc <- data.frame(tt__,
                          iter = iter__,
                          prY_11_bs, prY_00_bs, prY_1c_bs , prY_0c_bs, prY_10_bs, prY_01_bs,
                          prD_11_bs, prD_00_bs, prD_c1_bs, prD_c0_bs, prD_10_bs, prD_01_bs,
                          TE_y_bs,CDE_y_bs, INTref_y_bs, INTmed_y_bs, PIE_y_bs, NDE_y_bs, NIE_y_bs, TDE_y_bs,
                          TE_d_bs,CDE_d_bs, INTref_d_bs, INTmed_d_bs, PIE_d_bs, NDE_d_bs, NIE_d_bs, TDE_d_bs)
  rownames(outt_cinc) <- NULL
  names(outt_cinc) <- gsub("_bs","",names(outt_cinc))
  names(outt_cinc)[1] <- time_var
  
  outt_prob <- data.frame(tt__,
                          iter = iter__,
                          prY_11_bs, prY_00_bs, prY_1c_bs , prY_0c_bs, prY_10_bs, prY_01_bs,
                          prD_11_bs, prD_00_bs, prD_c1_bs, prD_c0_bs, prD_10_bs, prD_01_bs)
  rownames(outt_prob) <- NULL
  names(outt_prob) <- gsub("_bs","",names(outt_prob))
  names(outt_prob)[1] <- time_var
  
  
  tdif <- diff(unique(tt2_bs))
  iter_new_bs <- rep(1:n_bs, length(unique(tt2_bs)))
  outt_rmst <- cbind.data.frame(outt_cinc[,1:2],apply(outt_cinc[-c(1:2)],2,\(x)-ave(x, iter_new_bs, FUN = \(xx)c(0,cumsum(tdif*xx[-length(xx)])))))
  return(list("cinc" = outt_cinc,
              "rmst" = outt_rmst,
              "prob" = outt_prob))
}

