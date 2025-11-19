
library(ReIns)
#install.packages("gofgamma")
library(gofgamma)
library(goftest)
library(tidyverse)
library("MASS")
library(evd)
library(VGAM) 
library(Rfast)
library(mvtnorm)
library(invgamma)
library(stats)
library(SimCop) 
library(copBasic) 
library(eva)
library(copula) 
library(ismev)
library(gridExtra)
library(readxl)
library(psych)
library(fitdistrplus)
library(CopulaCenR)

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

#X<-mvrnorm(n,mu , sigma)#, tol = 1e-6, empirical = FALSE, EISPACK = FALSE)
#X<-rbvevd(n,  0.75, model = "log")

#data(wavesurge)
lapply(c("DescTools","rgl","numDeriv","readxl","fdrtool","extRemes","evd", "invgamma", "tidyr", "VGAM", "MASS", "ismev", 
         "parallel", "gofgamma", "goftest", "tidyverse","gridExtra","goft"), library, character.only = TRUE)


mydata = read.csv("C:/Users/Nicholas/Downloads/Monthy_total.csv",header = T,sep = ";")
#mydata = read.csv("C:/Users/Nicholas/Downloads/Monthy_total.csv",header = T,sep = ";")

colist = CombPairs(c("Freestate","EasternCape","Gauteng","KZN" ,"Limpopo","Mpumalanga", "NorthernCap","NorthWest", "WesternCape"))
olist = (subset(colist,colist$X1 == "Freestate" | colist$X2 == "Freestate"))

n=length(mydata[,1])

ss = sapply(olist,as.list)
nsim = length(ss[,1])

base_scenariosCOP= cbind(olist,n=372, alphaC=0, alphaG=0, alphaF=0,alphaN=0,alphaT=0,
                      clayton_AIC="0",frank_AIC="0",gumbel_AIC="0",normal_AIC="0",t_AIC="0",u=0,u1=0,u2=0,n_gr_t1=0 ,Emp=0,FBARF=0,FBARG=0,FBARN=0,FBARC=0,FBART=0,uu1=0,uu2=0)

Eta_fun = function(DD,Param) {
  ggplot() +  geom_point(data = (as.data.frame(DD)), aes(x= DD[,1], y =DD[,2]), color = "black") +
    theme(axis.title.x = element_text(size = 14),axis.title.y = element_text(size = 14)) +
    ylab("Sim_WC")+ xlab("Sim_FS") +theme(
      panel.background = element_rect(fill = "white",
                                      colour = "black",
                                      linewidth = 0.5, linetype = "solid"),
      panel.grid.major = element_line(linewidth = 0.5, linetype = 'solid',
                                      colour = "lightgrey"), 
      panel.grid.minor = element_line(linewidth= 0.25, linetype = 'solid',
                                      colour = "lightgrey")) + ggtitle(paste0("Param=",Param))
  
}


my_percentile_func <- function(x , prob = 0.9){
  x_sorted <- sort(x)
  n <- length(x)
  pos <- prob * n
  ind_lower <- floor(pos)
  ind_upper <- ceiling(pos)
  u <- c()
  for(i in 1:length(prob)){
    pos.tmp <- pos[i]
    ind_lo <- ind_lower[i]
    ind_up <- ind_upper[i]
    if(ind_lo == ind_up){
      u[i] <- x_sorted[ind_lo]
    }else{
      w1 <- ind_up - pos.tmp
      w2 <- pos.tmp - ind_lo
      u[i] <- w1 * x_sorted[ind_lo] + w2 * x_sorted[ind_up]
    }
  }
  return(u)
}
#nsim = length(ss[,1])
tt<- matrix(0,nsim,1)

#data(wavesurge)
Xp =40
Yp =3

set.seed(402)
system.time(
for (i in 1:nsim){
  cat(i,' ')

  X <- cbind(mydata[[ss[[i]]]], mydata[[ss[[nsim+i]]]])
  X1<-X[,1]
  X2<-X[,2]
  n<-length(X1)
  
  rx1 <- rank(X1)
  rx2 <- rank(X2)
  
  Y<-matrix(c(rx1,rx2),n,2)
  
  Y1<-1/(-log(Y[,1]/(n+1)))
  Y2<-1/(-log(Y[,2]/(n+1)))
  
  #Trans <- 1/(1-Y/(n+1)) #Pareto transformation 
  Trans <- 1/(-log(Y/(n+1))) #Frechet transformation
  
  NY<-apply(Trans,1,min)
  #X= wavesurge
  # thresholds
  if(i==1){
    tt[i,]=n*(1-0.06)
  }else if(i==2){
    tt[i,]=n*(1-0.05)
  }else if(i==3){
    tt[i,]=n*(1-0.12)
  }else if(i==4){
    tt[i,]=n*(1-0.06)
  }else if(i==5){
    tt[i,]=n*(1-0.09)
  }else if(i==6){
    tt[i,]=n*(1-0.08)
  }else if(i==7){
    tt[i,]=n*(1-0.1)
  }else if(i==8){
    tt[i,]=n*(1-0.07)
  }
  # TT<-SY[tt[i,]]
  
  u =base_scenariosCOP$u[[i]] <- my_percentile_func(x = NY, prob = tt[i,]/372)
  k1 <- round(n * (1 - exp(-1/base_scenariosCOP$u[[i]]))) # k1 = k2
  u1 = base_scenariosCOP$u1[[i]] <- sort(X[,1])[n-k1]
  u2 = base_scenariosCOP$u2[[i]] <- sort(X[,2])[n-k1]
  
  # fitX1 <- fitdist(X[,1], "gamma")
  # fitX2   <- fitdist(X[,2], "gamma")
  
#   # Print parameter estimates
# base_scenariosCOP$shape_x1[[i]] = fitX1$estimate[[1]]
# base_scenariosCOP$rate_x1[[i]] = fitX1$estimate[[2]]
# base_scenariosCOP$shape_x2[[i]] = fitX2$estimate[[1]]
# base_scenariosCOP$rate_x2[[i]] = fitX2$estimate[[2]]
  #  filtered_df <- X[X[,1] > 0 & X[,2] > 0, ]
  # # 
  # uv = pobs(filtered_df, ties.method = eval(formals(rank)$ties.method), lower.tail = TRUE)
  uv = pobs(X, ties.method = eval(formals(rank)$ties.method), lower.tail = TRUE)
  
# u <- rank(X[,1], ties.method = "average") / (n + 1)
# v <- rank(X[,2],   ties.method = "average") / (n + 1)
# uv <- cbind(u, v)

clayton_copula <- fitCopula(claytonCopula(dim = 2), uv, method = "ml")
gumbel_copula  <- fitCopula(gumbelCopula(dim = 2),  uv, method = "mpl")
frank_copula   <- fitCopula(frankCopula(),   uv, method = "ml")
normal_copula   <- fitCopula(normalCopula(),   uv, method = "ml")
t_copula   <- fitCopula(tCopula( dispstr="un"),   uv, method = "itau.mpl")


base_scenariosCOP$alphaC[[i]] <- clayton_copula@estimate
base_scenariosCOP$alphaG[[i]]  <- gumbel_copula@estimate
base_scenariosCOP$alphaF[[i]]   <- frank_copula@estimate
base_scenariosCOP$alphaN[[i]]   <- normal_copula@estimate
base_scenariosCOP$alphaT[[i]]   <- t_copula@estimate[1]

 # base_scenariosCOP$loglikC[[i]] <- clayton_copula@loglik
 # base_scenariosCOP$loglikG[[i]]  <- gumbel_copula@loglik
 # base_scenariosCOP$loglikF[[i]]   <- frank_copula@loglik
 # base_scenariosCOP$loglikN[[i]]   <- normal_copula@loglik
 # base_scenariosCOP$loglikT[[i]]   <- t_copula@loglik

base_scenariosCOP$clayton_AIC[[i]] =    paste(round(BIC(clayton_copula),2),";", round(AIC(clayton_copula),2))
base_scenariosCOP$gumbel_AIC[[i]] =    paste(round(BIC(gumbel_copula),2),";",round(AIC(gumbel_copula),2))
base_scenariosCOP$frank_AIC[[i]] =    paste(round(BIC(frank_copula),2),";",round(AIC(frank_copula),2))
base_scenariosCOP$normal_AIC[[i]] =    paste(round(BIC(normal_copula),2),";",round(AIC(normal_copula),2))
base_scenariosCOP$t_AIC[[i]] =    paste(round(BIC(t_copula),2),";",round(AIC(t_copula),2))


# 
# GOFF<-gofCopula(frankCopula(dim=2), uv, 1000,ties = TRUE,
#                 simulation = c( "mult"),
#                 optim.method = "L-BFGS-B", optim.control = list(maxit=20)) #Interpret the p value.
# 
# 
# GOFC<-gofCopula(claytonCopula(dim=2), uv, 1000,ties =TRUE,
#                 simulation = c( "mult"),
#                 optim.method = "L-BFGS-B", optim.control = list(maxit=20)) #Interpret the p value.
# 
# GOFG<-gofEVCopula(gumbelCopula(dim=2), uv, 1000,
#                   simulation = c( "mult"),
#                   optim.method = "L-BFGS-B", optim.control = list(maxit=20)) #Interpret the p value.
# 
# GOFN<-gofCopula(normalCopula(dim=2), uv, 1000,ties = TRUE)
# 
# GOFT<-gofCopula(tCopula(dim=2), uv, 1000,ties = TRUE,method ="SnB")
# 
# # GOFT<-gofEVCopula(tevCopula(), uv, 1000,ties = TRUE,simulation = c( "ml"),
# #                  optim.method = "L-BFGS-B", optim.control = list(maxit=20), ties.method="average")
# 
# 
# base_scenariosCOP$PVC[[i]] <- GOFC$p.value
#   base_scenariosCOP$PVG[[i]] <- GOFG$p.value
#   base_scenariosCOP$PVF[[i]] <- GOFF$p.value
#   base_scenariosCOP$PVN[[i]] <- GOFN$p.value
#   base_scenariosCOP$PVT[[i]] <- GOFT$p.value
  
  kk1 <- round(n * (1 - exp(-1/Xp))) # k1 = k2
  uu1 <- sort(X[,1])[n-kk1]
  
  #restYp = c(1,2,3,4,5,6,7,8)
  #elseYp = c(4,6)
  #i=4
  
  Yp=3
  if (i ==1) {
    kk2 <- round(n * (1 - exp(-1/Yp)))
    uu2 <- sort(X[,2])[n-kk2]
    gr1 <- sum(X[,1] > uu1 & X[,2] > uu2)
    base_scenariosCOP$Emp[[i]] <- gr1/n
  }else {
    kk2 <- round(n * (1 - exp(-1/3)))
    uu2 <- sort(X[,2])[n-kk2]
    gr1 <- sum(X[,1] > uu1 & X[,2] > uu2)
    base_scenariosCOP$Emp[[i]] <- gr1/n
  }
  
  base_scenariosCOP$n_gr_t1[[i]] <- gr1
  # kk2 <- round(n * (1 - exp(-1/Yp)))
  # uu2 <- sort(X[,2])[n-kk2]
  # gr1 <- sum(X[,1] > uu1 & X[,2] > uu2)
  # base_scenariosCOP$Emp[[i]] <- gr1/n
  # cc = sort(X[,1],decreasing = T)
  # cd = sort(X[,2],decreasing = T)
  # 
  # f1 <-gpd.fit(mydata[[ss[[i]]]],threshold = u1)
  # PAR1<-f1$mle
  # f2 <-gpd.fit(mydata[[ss[[nsim+i]]]],threshold = u2)
  # PAR2<-f2$mle
  # 
  # base_scenariosCOP$shape_x1[[i]]=PAR1[2]
  # base_scenariosCOP$sigma_x1[[i]]=PAR1[1]
  # base_scenariosCOP$shape_x2[[i]]=PAR2[2]
  # base_scenariosCOP$sigma_x2[[i]]=PAR2[1]
  # 
  # x1<-uu1 #P(X<400)
  # y1<-uu2
  base_scenariosCOP$uu1[[i]] <- uu1
  base_scenariosCOP$uu2[[i]] <- uu2

  U<-0.97319035#1-(1+(PAR1[2]*(x1-f1$threshold)/PAR1[1]))^(-1/PAR1[2])
  V<-0.715817694
  # if (i==1) {
  #   V<-0.9034853 
  # }else {V=0.715817694}
  #1-(1+(PAR2[2]*(y1-f2$threshold)/PAR2[1]))^(-1/PAR2[2])
  
  alphaC <- base_scenariosCOP$alphaC[[i]]
  alphaG <- base_scenariosCOP$alphaG[[i]]  
  alphaF <- base_scenariosCOP$alphaF[[i]]   
  alphaN <- base_scenariosCOP$alphaN[[i]]   
  alphaT <- base_scenariosCOP$alphaT[[i]] 
  
  #Calculating the joint tail probability witht a copula
  FCOP<- -1/alphaF*log((1-exp(-alphaF)-(1-exp(-alphaF*U))*(1-exp(-alphaF*V)))/(1-exp(-alphaF))) #Frank copula
  BECOP<- exp(-((-log(U))^(alphaG)+(-log(V))^(alphaG))^(1/alphaG)) #Gumbel copula copula
  
  NorCop<-pCopula(c(U,V), copula = normalCopula(alphaN, dim = 2)) #normal Copula
  ClyCOp<- pCopula(c(U,V), copula = claytonCopula(alphaC, dim = 2)) #clayton copula
  TCOp<- pCopula(c(U,V), copula = tCopula(alphaT, dim = 2)) #t Copula
  #pCopula(c(U,V), copula = gumbelCopula(alphaG, dim = 2))
  #pCopula(c(U,V), copula = frankCopula(alphaF, dim = 2))
  
  base_scenariosCOP$FBARF[[i]]<-1-U-V+FCOP 
  base_scenariosCOP$FBARG[[i]]<-1-U-V+BECOP 
  base_scenariosCOP$FBARN[[i]]<-1-U-V+NorCop 
  base_scenariosCOP$FBARC[[i]]<-1-U-V+ClyCOp 
  base_scenariosCOP$FBART[[i]]<-1-U-V+TCOp 
  
}
)
# # Fit marginal distributions
# rank(Freestate, ties.method = "average") / (n + 1)
# 
 rnk = function(x){
   rank(x, ties.method = "average") / (n + 1)
 }
# 
df_modified <- mydata %>%
  mutate(across(c(3:11), rnk))
# 
scatter_fun = function(data,x, y,var1,var2,copfun,colr) {
  ggplot(data) + geom_point(aes(x = .data[[!!x]], y = .data[[!!y]]),size = 2,color = colr) +
    theme(plot.title = element_text(color="Black", size=12, face="bold", hjust = 0.5),axis.title.x = element_text(size=20),axis.title.y = element_text(size=20)  )+
    guides(fill="none") +theme(legend.position="none") + theme(axis.title.x = element_text(size = 12, face="bold"),axis.title.y = element_text(size = 12, face="bold")) +
    theme(axis.text.x = element_text(size = 10, face="bold"),axis.text.y = element_text(size = 10, face="bold")) + ggtitle(paste0(copfun))+
    theme(
      panel.background = element_rect(fill = "white",
                                      colour = "black",
                                      size = 0.5, linetype = "solid"),
      panel.grid.major = element_line(size = 0.5, linetype = 'solid',
                                      colour = "lightgrey"),
      panel.grid.minor = element_line(size = 0.25, linetype = 'solid',
                                      colour = "lightgrey"))
}


copula_names <- c("claytonCopula", "gumbelCopula", "frankCopula","normalCopula","tCopula")
estim = cbind(base_scenariosCOP[,c(1,2)], claytonCopula=0, gumbelCopula=0, frankCopula=0,tCopula=0,normalCopula=0)
scat_list <- list()
for (i in 1:nsim){

  prov_name = paste0(ss[[i]],"-",ss[[nsim+i]])
  x_trans = data.frame(cbind(df_modified[[ss[[i]]]], df_modified[[ss[[nsim+i]]]]))
  colnames(x_trans)[colnames(x_trans) == "X1"] <- ss[[i]]
  colnames(x_trans)[colnames(x_trans) == "X2"] <- ss[[nsim+i]]
  
  scat_list[[prov_name]] = scatter_fun(x_trans,x = ss[[i]], y = ss[[nsim+i]],var1 = ss[[i]],var2 = ss[[nsim+i]],copfun="Original",colr="red")
  
  
  for (name in copula_names) {
  cop_family <- get(name)
  cop <- cop_family(dim = 2)
  #fit <- fitCopula(cop, x_trans, method = "mpl")
  #fitCopula(tCopula( dispstr="un"),   uv, method = "mpl")
  if ("tCopula" %in% name) {
    fit <- fitCopula(tCopula( dispstr="un"),   uv, method = "itau.mpl")
  } else {fit <- fitCopula(cop, x_trans, method = "ml")}
       # # Simulate 10,000 observations from Gumbel copula
   simulated_copulaG <- data.frame(rCopula(1000, cop_family(param = fit@estimate[1])))
   colnames(simulated_copulaG)[colnames(simulated_copulaG) == "X1"] <- ss[[i]]
   colnames(simulated_copulaG)[colnames(simulated_copulaG) == "X2"] <- ss[[nsim+i]]
   
   Scat_name = paste0(prov_name,"-",name)
   
  scat_list[[Scat_name]] = scatter_fun(simulated_copulaG,x = ss[[i]], y = ss[[nsim+i]],var1 = ss[[i]],var2 = ss[[nsim+i]],copfun=name,colr="blue")

  }

}

 scat_list
# 
 plotSW_1 <- grid.arrange(grobs=c(scat_list),nrow=1)
# #plotSW <- grid.arrange(grobs=c(scat_list),nrow=)
# 
# 
set_1 <-list()
set_2 <-list()
set_3 <-list()
set_4 <-list()
set_5 <-list()
set_6 <-list()
set_7 <-list()
set_8 <-list()
# 
# 
# wed = list(c(1:6),c(7:12))
# 
# 
# 
for (i in 1:6){
  set_1[[i]] = scat_list[[i]]
}
 plotSW_1 <- grid.arrange(grobs=c(set_1),nrow=2)

for (i in 7:12){
  set_2[[i]] = scat_list[[i]]
}
set_2 <- Filter(Negate(is.null),set_2)
plotSW_2 <- grid.arrange(grobs=c(set_2),nrow=2)

for (i in 13:18){
  set_3[[i]] = scat_list[[i]]
}
set_3 <- Filter(Negate(is.null),set_3)
plotSW_3 <- grid.arrange(grobs=c(set_3),nrow=2)

for (i in 19:24){
  set_4[[i]] = scat_list[[i]]
}
set_4 <- Filter(Negate(is.null),set_4)
plotSW_4 <- grid.arrange(grobs=c(set_4),nrow=2)

for (i in 25:30){
  set_5[[i]] = scat_list[[i]]
}
set_5 <- Filter(Negate(is.null),set_5)
plotSW_5 <- grid.arrange(grobs=c(set_5),nrow=2)

for (i in 31:36){
  set_6[[i]] = scat_list[[i]]
}
set_6 <- Filter(Negate(is.null),set_6)
plotSW_6 <- grid.arrange(grobs=c(set_6),nrow=2)

for (i in 37:42){
  set_7[[i]] = scat_list[[i]]
}
set_7 <- Filter(Negate(is.null),set_7)
plotSW_7 <- grid.arrange(grobs=c(set_7),nrow=2)

for (i in 43:48){
  set_8[[i]] = scat_list[[i]]
}
set_8 <- Filter(Negate(is.null),set_8)
plotSW_8<- grid.arrange(grobs=c(set_8),nrow=2)

PL <- list(plotSW_1,plotSW_2,plotSW_3,plotSW_4,plotSW_5,plotSW_6,plotSW_7,plotSW_8)

for (i in 1:nsim) {
  ggsave(paste0("~/exc/xlsx/other/figures/copulascat/_copula_",ss[[nsim+i]],".eps"), plot = PL[[i]])
}

## Coefficient parameters lambda ul and U_u
## tau and coeficient calculations
 
 
for (i in 1:7) {
  
  
  # Clayton copula
  theta= base_scenariosCOP$alphaC[[i]]
  base_scenariosCOP$lam.c[[i]] <- lam.c <- lambda(claytonCopula(theta))
  stopifnot(all.equal(lam.c[["lower"]], 2^(-1/theta)),
            all.equal(lam.c[["upper"]], 0))
  
  #Normal
  base_scenariosCOP$lam.n[[i]] <- lam.n <- lambda(normalCopula(base_scenariosCOP$alphaN[[i]]))
  stopifnot(all.equal(lam.n[["lower"]], 0),
            all.equal(lam.n[["lower"]], lam.n[["upper"]]))
  
  ## t copula
  rho = base_scenariosCOP$alphaT[[i]]
  nu = t_copula@estimate[2]
  base_scenariosCOP$lam.t[[i]] <- lam.t <- lambda(tCopula(rho, df = nu))
  stopifnot(all.equal(lam.t[["lower"]],
                      2*pt(-sqrt((nu+1)*(1-rho)/(1+rho)), df = nu + 1)),
            all.equal(lam.t[["lower"]], lam.t[["upper"]]))
  
  # Gumbel--Hougaard copula
  thetag = base_scenariosCOP$alphaG[[i]]
  base_scenariosCOP$lam.g[[i]] <- lam.g <- lambda(gumbelCopula(thetag))
  stopifnot(all.equal(lam.g[["lower"]], 0),
            all.equal(lam.g[["upper"]], 2-2^(1/thetag)))
  
  base_scenariosCOP$K_tauClay[[i]] <- base_scenariosCOP$alphaC[[i]]/(2+base_scenariosCOP$alphaC[[i]])
  base_scenariosCOP$K_tauGum[[i]] <- 1-(1/base_scenariosCOP$alphaG[[i]])
  base_scenariosCOP$K_tauN[[i]] <- (2/pi)* asin(base_scenariosCOP$alphaN[[i]])
  base_scenariosCOP$K_tauT[[i]] <- (2/pi)* asin(base_scenariosCOP$alphaT[[i]])
  base_scenariosCOP$K_tauFrnk[[i]] <- tau_copula(eta = base_scenariosCOP$alphaF[[i]],copula = "Frank")
}


# for (i in 1:nsim) {
#   
#   temp_sct = scatter_list[[i]]
#   temp_chi= chi_list[[i]]
#   temp_chib = chibar_list[[i]]
#   temp_eta = Eta_list[[i]]
#   temp_half = hist_list_alpha[[i]]
#   temp_hrho = hist_list_rho[[i]]
#   temp_prob1 = prob_list1[[i]]
#   temp_prob12 = prob_list12[[i]]
#   temp_pr = prob_listpr[[i]]
#   
#   #FIGURE LOCATION OUT
#   ggsave(paste0("~/exc/xlsx/other/figures/scatter/scatterp_",qq[[nsim+i]],".eps"), plot = temp_sct)
#   ggsave(paste0("~/exc/xlsx/other/figures/chi/chip_",qq[[nsim+i]],".eps"), plot = temp_chi)
#   ggsave(paste0("~/exc/xlsx/other/figures/chibar/chibarp_",qq[[nsim+i]],".eps"), plot = temp_chib)
#   ggsave(paste0("~/exc/xlsx/other/figures/eta/etap_",qq[[nsim+i]],".eps"), plot = temp_eta)
#   ggsave(paste0("~/exc/xlsx/other/figures/hist_alpha/hist_alphap_",qq[[nsim+i]],".eps"), plot = temp_half)
#   ggsave(paste0("~/exc/xlsx/other/figures/hist_rho/hist_rhop_",qq[[nsim+i]],".eps"), plot = temp_hrho)
#   ggsave(paste0("~/exc/xlsx/other/figures/prob/prob1p_",qq[[nsim+i]],".eps"), plot = temp_prob1)
#   ggsave(paste0("~/exc/xlsx/other/figures/prob/prob12p_",qq[[nsim+i]],".eps"), plot = temp_prob12)
#   ggsave(paste0("~/exc/xlsx/other/figures/prob/prp_",qq[[nsim+i]],".eps"), plot = temp_pr)
#   
# }
# 



write.csv(base_scenariosCOP, "C:\\Users\\Nicholas\\Documents\\exc\\xlsx\\Copula_results.csv", row.names=TRUE)
