source("R-paper-decomprisk-functions.R")
source("R-paper-decomprisk-fit.R")
library(tidyverse)

#### Illustrations of the effects ####
set.seed(42)

# format numbers without the leading zeros
dropLeadingZero <- function(l){
  stringr::str_replace(l, '0(?=.)', '')
}


# to plot the four controlled event time distributios used for illustrations
plot_weib <- function(fl,time_cut=seq(0,10,.1),type="dist"){
  r_to_d <- function(fun){
    out <- fun
    if(tolower(type)%in%c("cinc","cum","cumulative")){
      body(out)[[1]] <- quote(pweibull)
    }
    
    else{
      body(out)[[1]] <- quote(dweibull)
    }
    out
  }
  ytxt <- ifelse(tolower(type)%in%c("cinc","cum","cumulative"), "Cumulative density", "density")
  fl_new <- lapply(fl,r_to_d)
  data.frame(x = time_cut, D0 = fl_new[["D0"]](time_cut), D1 = fl_new[["D1"]](time_cut), Y0 = fl_new[["Y0"]](time_cut), Y1=fl_new[["Y1"]](time_cut)) |> 
    tidyr::pivot_longer(cols=-x, names_to="gr",values_to="dens") |> 
    dplyr::mutate(Event = factor(substr(gr,1,1),levels=c("Y","D")),
                  Trt = dplyr::case_when(gr%in%c("D1","Y1") ~ "Treated",
                                         TRUE ~ "Untreated"),
                  Trt = factor(Trt,levels=c("Treated","Untreated"))) |>  
    ggplot2::ggplot(ggplot2::aes(x=x,y=dens,lty=Trt,col=Event))+
    ggplot2::geom_line(lwd=1)+
    ggplot2::theme_bw()+
    ggplot2::scale_color_manual(values=viridis::viridis_pal()(2))+
    ggplot2::xlab("Time")+ggplot2::ylab(ytxt)
}

tcut <- seq(0,10,.1)

#### Illustrations ####
d1 <- \(x)rweibull(x, 1,   2) # 1 4
d2 <- \(x)rweibull(x, 1.2, 3) # 1 8
d3 <- \(x)rweibull(x, 1.25, 3.2)
d4 <- \(x)rweibull(x, 1.4, 5) # 1.5 12
d5 <- \(x)rweibull(x, 1.6, 7) # 2, 16

dy0 <- d1
dy1 <- d4

# sc1: trt delays D
dd0_1 <- d3
dd1_1 <- d5

# sc2: trt accelerated D
dd0_2 <- d5
dd1_2 <- d3

# sc3: no trt effect on D
dd0_3 <- d2
dd1_3 <- d3

lwd <- .8
set.seed(42)
# Ya* < Da* < Ya < Da
fl1 <- flist(
  "D1" = dd1_1,#d4,
  "D0" = dd0_1,#d2,
  "Y1" = dy1,#d3,
  "Y0" = dy0#d1
)

ss1 <- sim_data(n=10000, flist=fl1, tcut=tcut)
ffl1 <- plot_weib(fl1,seq(0,10,.1),type="cinc")+
  ggplot2::geom_vline(xintercept=10,lty=2,col="grey50")+
  ggplot2::theme(legend.position="bottom")+
  ggplot2::ggtitle("Scenario 1.")+
  ggplot2::scale_y_continuous(labels=dropLeadingZero)+
  ggplot2::scale_x_continuous(labels=dropLeadingZero,breaks=c(1,3,5,7,9))#, limits=c(0,10))
ffl1
ee1 <- true_effects_from_sim(ss1)
fig_ee1 <- plot(ee1, type = "both", event = "Y",lwd=lwd)+
  ggplot2::ggtitle("Scenario 1.")+
  ggplot2::scale_x_continuous(breaks=c(1,3,5,7,9))+
  ggplot2::xlab("Time")+
  ggplot2::scale_y_continuous(labels=dropLeadingZero)

## Scenario 2. Ya* < Da < Ya < Da*
fl2 <- flist(
  "D1" = dd1_2,#d2,
  "D0" = dd0_2,#d4,
  "Y1" = dy1,#d3,
  "Y0" = dy0#d1
)
ss2 <- sim_data(n=10000, flist=fl2, tcut=tcut)

ffl2 <- plot_weib(fl2,tcut,type="cinc")+
  ggplot2::geom_vline(xintercept=10,lty=2,col="grey50")+
  ggplot2::theme(legend.position="bottom")+
  ggplot2::ggtitle("Scenario 2.")+
  ggplot2::scale_y_continuous(labels=dropLeadingZero)+
  ggplot2::scale_x_continuous(labels=dropLeadingZero,breaks=c(1,3,5,7,9), limits=c(0,10))

ee2 <- true_effects_from_sim(ss2)
fig_ee2 <- plot(ee2, type = "both", event = "Y",lwd=lwd)+
  ggplot2::ggtitle("Scenario 2.")+
  ggplot2::scale_x_continuous(breaks=c(1,3,5,7,9))+
  ggplot2::xlab("Time")+
  ggplot2::scale_y_continuous(labels=dropLeadingZero)

#fig_ee2

## Scenario 3.
# Da* < Ya* < Ya < Da
fl3 <- list(
  "D1" = dd1_3,#d4,
  "D0" = dd0_3,#d1,
  "Y1" = dy1,#d3,
  "Y0" = dy0#d2
)
ss3 <- sim_data(n=10000, flist=fl3, tcut=tcut)
ffl3 <- plot_weib(fl3,tcut,type="cinc")+
  ggplot2::geom_vline(xintercept=10,lty=2,col="grey50")+
  ggplot2::theme(legend.position="bottom")+
  ggplot2::ggtitle("Scenario 3.")+
  ggplot2::scale_y_continuous(labels=dropLeadingZero)+
  ggplot2::scale_x_continuous(labels=dropLeadingZero,breaks=c(1,3,5,7,9), limits=c(0,10))


ee3 <- true_effects_from_sim(ss3)
fig_ee3 <- plot(ee3,type="both", event = "Y",lwd=lwd)+
  ggplot2::ggtitle("Scenario 3.")+
  ggplot2::scale_x_continuous(breaks=c(1,3,5,7,9))+
  ggplot2::xlab("Time")+
  ggplot2::scale_y_continuous(labels=dropLeadingZero)

brtmp <- c(-.6,-.4,-.2,0,.2)
fig_ill <- ggpubr::ggarrange(ffl1+ggplot2::theme(axis.title.x=ggplot2::element_blank()),fig_ee1+ggplot2::ylab("Effect size")+ggplot2::theme(axis.title.x=ggplot2::element_blank()),
                             ffl2+ggplot2::theme(axis.title.x=ggplot2::element_blank()),fig_ee2+ggplot2::ylab("Effect size")+ggplot2::theme(axis.title.x = ggplot2::element_blank()),
                             ffl3,fig_ee3+ggplot2::ylab("Effect size"),
                             nrow=3, ncol=2, common.legend = T, legend="bottom",widths=c(1,1.5))

fig_ill



#### Example analysis: Prostate ####

# prostate cancer data available at: https://hbiostat.org/data/
prostate <- haven::read_dta("prostate.dta") 

source("~/mvgn/Jatko-opinnot/Artikkeli 2/fit_logit.R")

head(prostate)

d_prost <- prostate |> 
  dplyr::mutate(hg2 = factor(hg < 10),
                agec = cut(age, c(0,60,70,80,100)),
                act = factor(pf==1),
                status = dplyr::case_when(status == 1 ~ 0,
                                          status == 2 ~ 1,
                                          status %in% 3:10 ~ 2),
                trt = dplyr::case_when(rx == 1 ~ 0,
                                       rx == 4 ~ 1)) |> 
  dplyr::filter(!is.na(trt) & dtime > 0) |>
  dplyr::select(patno, dtime, status, trt, hg2, agec, act, hx) |> 
  dat2long(t1 = dtime, tcut = seq(0,72,1), event = status) # data to appropriate long format

# use natural cubic splines with one inner knot placed at the median event time
kn <- as.vector(quantile(prostate$dtime[prostate$status%in%1:2], c(0,.5,1)))
kn_in <- kn[2:(length(kn)-1)]
kn_out <- kn[c(1,length(kn))]

# formulas to be passed to the two logistic regression models
frml <- list("Y"=paste0("~ splines2::nsk(time, knots = ",deparse(kn_in),", Boundary.knots=",deparse(kn_out),
                        ")*factor(trt)+factor(agec)+factor(hx)+factor(act)+factor(hg2)"),
             "D" = paste0("~ splines2::nsk(time, knots = ",deparse(kn_in),", Boundary.knots=",deparse(kn_out),
                          ")*factor(trt)+factor(agec) + factor(hx)+factor(act)+factor(hg2)"))

# fit model
fit_prost <- fit_logit(frml, data = d_prost, tcut = seq(0,72, 1), event_var = "endpt", time_var = "time", trt_var = "trt", 
                       trt_labels = c("Untreated" = 0, "Treated" = 1),event_labels = c("Y" = 1,"D"=2),browse=F, bs = T,n_bs=1000,
                       id_var = "patno")

# Plot estimated cumulative incidences
fig_prob_prost <- fit_prost$Estimates$prob |> dplyr::select(time,dplyr::contains(c("c","00","11"))) |> 
  tidyr::pivot_longer(cols = -time, names_to = "var", values_to = "val") |> 
  dplyr::mutate(Event = factor(dplyr::case_when(var %in%c("prY_11","prY_00") ~ "Y_total",
                                                var %in%c("prY_0c","prY_1c") ~ "Y_controlled",
                                                var %in% c("prD_11","prD_00") ~ "D_total",
                                                var%in%c("prD_c0","prD_c1") ~ "D_controlled"), levels = c("Y_controlled","D_controlled","Y_total","D_total")),
                Event = factor(ifelse(grepl("Y",var), "Y","D"), levels = c("Y","D")),
                Trt = factor(ifelse(grepl("1c|c1|11", var), "Treated","Untreated"), levels = c("Treated","Untreated")),
                Type = factor(ifelse(grepl("c",var), "Controlled","Total"))) |> 
  ggplot2::ggplot(ggplot2::aes(x=time, y = val, col=Event, lty=Trt, group = var))+
  ggplot2::geom_step(lwd = .8)+
  ggplot2::facet_wrap(~Type, ncol=1)+
  ggplot2::theme_bw()+
  ggplot2::scale_color_manual(values = viridis::viridis_pal()(2))+
  ggplot2::ylim(c(0,1))+
  ggplot2::theme(legend.position = c(0.02, 0.98),
                 legend.justification = c("left", "top"),
                 legend.background = ggplot2::element_blank(),
                 legend.key = ggplot2::element_blank())+
  ggplot2::ylab("Cumulative risk")+
  #ggplot2::ggtitle("")+
  ggplot2::xlab("Time since treatment onset (months)")

# plot the decomposition effects
fig_fit_prost <- plot(fit_prost, type = "both", event = "Y", effects = c("TE","CDE","INTref","INTmed","PIE"))+
  ggplot2::xlab("Time since treatment onset (months)")

fig_prost <- ggpubr::ggarrange(fig_prob_prost, fig_fit_prost+ggplot2::theme(legend.position="none"),
                               nrow=1, ncol=2,widths=c(1,1.5))

fig_prost
