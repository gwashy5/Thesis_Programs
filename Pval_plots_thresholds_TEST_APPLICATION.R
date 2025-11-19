library(evd)
library(invgamma)
library(tidyr)
library(VGAM)
library(MASS)
library(ismev)
library(parallel)
library(gofgamma)
library(goftest)
library(tidyverse)
library(psych)
library(poolr)
#lapply(c("evd", "invgamma", "tidyr", "VGAM", "MASS", "ismev", "parallel", "gofgamma", "goftest", "tidyverse"), library, character.only = TRUE)

logpost <- function(theta,t,n1){
  
  eta = theta
  
  return(-(n1+1)*log(eta)-(1/eta)*sum(log(t)))
  
  
}

simpost <- function(t,n1,sim=100,burn=100) {
  
  i <- 0; stp <- sim*2+burn
  jj<-0
  sims <- matrix(0,stp,1)
  eta1 <- seq(0.01,5,0.01)
  while (i < stp) {
    i<-i+1
    # cat(i,' ')
    lpost <- sapply(eta1,function(etacurrent) {logpost(etacurrent,t,n1)})
    valid <- is.finite(lpost)
    valid.eta1 <- eta1[valid]; valid.lpost <- lpost[valid]
    feta<-exp(valid.lpost-max(valid.lpost))
    sims[i,1]<-sample(valid.eta1,1,T,feta)
    eta0<-sims[i,1]
    
    
  }
  sims <- sims[-burn:-1,] # Throw away burn in simulations
  
  return(sims)
}


#data("wavesurge")
#n=2500
reps_per_scenario <-1000# Set to say 2000 for main run
base_scenarios <- rbind(
  expand.grid(
    #Distribution = c("BEVasy"),
    Distribution = c("BEVasy","Binorm05","Binorm_05","BEV","Morg"),
    n = c(250,500,1000,2500)
  ))

#  num_repeats <- length(base_scenarios[,1])
#  k = sort(ceiling(c(0.001,0.005,0.01,0.025,0.05,0.1,0.25,0.5)*n),decreasing = T)
#  # Replicate the vector 'num_repeats' times and then transpose
#  my_matrix_replicate <- t(replicate(num_repeats, k))
# 
# base_scenarios <- cbind(base_scenarios,my_matrix_replicate)
# colnames(base_scenarios) =  c("Distribution", "Q0.5",  "Q0.25",  "Q0.1",  "Q0.05",  "Q0.025",  "Q0.01",  "Q0.005",  "Q0.001" )

n_scenarios <- nrow(base_scenarios)
base_scenarios$Scenario <- seq_len(n_scenarios)
scenarios <- base_scenarios[rep(seq_len(n_scenarios), each = reps_per_scenario), ]
scenarios$rep <- rep(seq_len(reps_per_scenario), times = n_scenarios)
scenarios$ID <- seq_len(nrow(scenarios))

run_scenario <- function(scenario) {
  #cat(i,' ')
  n <- scenario$n#length(wavesurge[,1])#  2500
  Eta <- Quantl <- Testa<-matrix(0,1,8)
  #X = wavesurge
  if (scenario$Distribution %in% "BEVasy") {
    X <-rbvevd(n, dep = 0.3,asy = c(0.5, 0.9), model = "alog")
  }
  if (scenario$Distribution %in% "Binorm05") {
    X <-mvrnorm(n, c(0,0) , matrix(c(1,0.5,0.5,1),2,2))
  }
  if (scenario$Distribution %in% "Binorm_05") {
    X <-mvrnorm(n, c(0,0) , matrix(c(1,-0.5,-0.5,1),2,2))
  }
  if (scenario$Distribution %in% "BEV") {
    X <-rbvevd(n, dep = 0.75, model = "log")
  }
  if (scenario$Distribution %in% "Morg") {
    X <-rbifgmcop(n, apar = 0.75)
  }
  
  
  
  X1<-X[,1]
  X2<-X[,2]
  n<-length(X1)
  
  rx1 <- rank(X1)
  rx2 <- rank(X2)
  
  Y<-matrix(c(rx1,rx2),n,2)
  
  Y1<-1/(-log(Y[,1]/(n+1)))
  Y2<-1/(-log(Y[,2]/(n+1)))
  
  #Trans <- 1/(1-Y/(n+1)) #Pareto transformation 
  Trans <- 1/(-log(Y/(n+1)))
  #  
  NY<-apply(Trans,1,min)
  
  SY<-sort(NY)
  thresholdsk = n#*c(0.5,0.25,0.1,0.05,0.025,0.01)
  Testa<-matrix(0,1,n)
  for (i in thresholdsk) {
    
    Tr<-SY[n-i]
    sxx<-SY[SY>=Tr]
    t<-sxx/Tr
    n1<-length(sxx)
    a<- n1
    b<-sum(log(sxx/Tr))
    PostSim <- simpost(t,n1,sim=1000)
    etas <- PostSim
    y<-rgamma(2000,a,b)
    
    TestA<- ks.test(1/etas,y,exact=TRUE)
    Testa[,i]<-TestA$p.value
    Eta = mean(PostSim)
    #pvalue_stats <- get_stats(PostSim)
    #Quantl[i] = i/n
    
  } 
  # Post_median <- median(PostSim2)
  # alpQuantile <- quantile(PostSim2, probs = c(0.025,0.975))
  data.frame(ID = scenario$ID,
             n = scenario$n,
             Distribution = scenario$Distribution,
             Pvalue = round(Testa, digits = 5))
             #Quantl = Quantl)
  
}

cl <- makePSOCKcluster(40)
clusterSetRNGStream(cl, 402)
cl |> clusterEvalQ({
  library(evd)
  library(ReIns)
  library(VGAM)
  library(invgamma)
  library(parallel)
  library(truncnorm)
  library(gofgamma)
  library(goftest)
  library(tidyverse)
  library(MASS)
  
})
cl |> clusterExport(c('logpost', 'simpost', 'run_scenario'))
###############################################################


# scenariolist <- lapply(c(1,26,51,76,101), function(i) {scenarios[i,]})
# system.time({
#   all_results_raw <- parLapplyLB(cl, scenariolist, run_scenario)
# })
# 
# stopCluster(cl)
# all_results_df <- do.call(rbind, all_results_raw)
################################################################


scenariolist <- lapply(seq_len(nrow(scenarios)), function(i) {scenarios[i,]})
system.time({
  all_results_raw <- parLapplyLB(cl, scenariolist, run_scenario)
})

stopCluster(cl)
#all_results_df <- do.call(rbind, all_results_raw[c(1:2)])

#all_results_raw
# 

#############################################################################################################
#other n data 
all_results_raw <- list.files( path = "C:/Users/Nicholas/Documents/programs/results/Simulations/threshold_sel_Pval/New folder", pattern = "*.rds", full.names = TRUE ) %>%
  map_dfr(readRDS)

ans = na.omit(all_results_raw)
ans = all_results_raw[!(all_results_raw$Quantl == 0 | is.na(all_results_raw$Quantl)), ]

ans %>% mutate(Quantl = recode(as.character(Quantl),
                               "0.01" = 'Q0.010',
                               "0.025" = 'Q0.025',
                               "0.0252" = 'Q0.025',
                               "0.05" = 'Q0.050',
                               "0.1" = 'Q0.100',
                               "0.25" = 'Q0.25',
                               "0.5" = 'Q0.500')) %>% pivot_wider(names_from = c(Quantl), values_from = Pvalue)  -> trans

tran_all = filter(trans,n>249 & n<2501)

tran_all = tran_all[order(tran_all$Distribution,tran_all$n),]

tran_all = tran_all[,c("Distribution","n","Q0.500","Q0.25","Q0.100","Q0.050","Q0.025","Q0.010")]

summary_data <- tran_all %>%
  group_by(Distribution,n) %>%
  summarize(
    #Eta_mean = mean(Eta),
    Average = across(starts_with("Q"),mean)
  )
print(summary_data)
nn= length(summary_data[[1]])
#out = filter(summary_data,n>499 & n<5001)

ee = t(summary_data[,c(3)])
Distribution = as.data.frame(summary_data[,c(1,2)])

Distribution <-Distribution %>% 
  mutate(ord =case_when(
    Distribution == "BEVasy" ~ "E",
    Distribution == "BEV"~ "D",
    Distribution == "Binorm_05"~ "A",
    Distribution == "Binorm05"~ "C",
    Distribution == "Morg"~ "B",
  ))

Distr_ord <- arrange(Distribution, ord,n)

bind= arrange(cbind(Distribution,t(ee)), ord,n)

qq = 1-c(0.5,0.25,0.1,0.05,0.025,0.01)
# 
# out= cbind(qq,t(bind[1,c(4:8)]))
# out2 = cbind(qq,t(bind[2,c(4:8)]))

# plot(out, xlim = (range(out[,1])),type = "l")
# abline(h=0.05,col = "red")
#plot(sort(out[,1],decreasing = TRUE),sort(out[,2],decreasing = FALSE))
#ee = pivot_wider(summary_data,names_from = c(Distribution,n), values_from = c("Average"))

Eta_fun = function(DD,Dist,Distn) {
  ggplot() +  geom_line(data = (as.data.frame(DD)), aes(x= qq, y =DD[,2]), color = "black") +
    theme(axis.title.x = element_text(size = 14),axis.title.y = element_text(size = 14)) +
    ylab("p-value")+ xlab("u") +
    geom_hline(aes(yintercept=0.05 ),color="red", linetype="dashed", linewidth=1) +xlab("u")+theme(
      panel.background = element_rect(fill = "white",
                                      colour = "black",
                                      linewidth = 0.5, linetype = "solid"),
      panel.grid.major = element_line(linewidth = 0.5, linetype = 'solid',
                                      colour = "lightgrey"), 
      panel.grid.minor = element_line(linewidth= 0.25, linetype = 'solid',
                                      colour = "lightgrey")) + ggtitle(paste0(Dist,", n=",Distn))
  
}

BEV_list <- list()
for (i in c(1:nn)){
  #i =4
  out2 = cbind(qq,t(bind[i,c(4:9)]))
  
  #Eta_fun(out2,Distr_ord$Distribution[[i]],Distribution$n[[i]])
  BEV_list[[i]] =Eta_fun(out2,Distr_ord$Distribution[[i]],Distribution$n[[i]])
}
BEV_list

cowplot::plot_grid(plotlist = BEV_list, nrow = 5)
#function to calculate the number of P-values greater than 0.05 and provide a %
