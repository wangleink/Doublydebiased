# library(rstudioapi)
# setwd(dirname(getActiveDocumentContext()$path))

rm(list=ls())
library(MASS)
library(mvtnorm)
library(caret)
library(gbm)
library(randomForest)
library(nleqslv)
library(glmnet)
library(foreach)
library(doParallel)
library(pqr)
library(emdbook)
library(rlist)

source("Funs.R")


ncore=10

nsim=500
N=400
p=3;q=3;d=200


case=1
pho=0.1
theta0=c(rep(-1,p))
alpha0=c(rep(2,q))
zeta0=c(rep(1,3),rep(0,d-3))


#Gamma_X=0.5*diag(1,p)
#Gamma_Z=2*t(cbind(diag(1,q),matrix(0,nrow = q,ncol = d-q)))

# Gamma_X=matrix(NA,p,q)
# for(int1 in 1:p){
#   for(int2 in 1:q){
#     if(int1==int2){Gamma_X[int1,int2]=0.5}else{
#       Gamma_X[int1,int2]=0.25
#     }
#   }
# }
# Gamma_Z=2*t(cbind(cbind(diag(1,q),diag(1,q)),matrix(0,nrow = q,ncol = d-2*q)))

# Gamma_X=matrix(NA,p,q)
# for(int1 in 1:p){
#   for(int2 in 1:q){
#     if(int1==int2){Gamma_X[int1,int2]=0.5}else{
#       Gamma_X[int1,int2]=0.25
#     }
#   }
# }
# Gamma_Z=t(cbind(diag(1,q),matrix(0,nrow = q,ncol = d-q)))

Gamma_X=matrix(NA,p,q)
for(int1 in 1:p){
  for(int2 in 1:q){
    if(int1==int2){Gamma_X[int1,int2]=0.5}else{
      Gamma_X[int1,int2]=0.25
    }
  }
}
Gamma_Z=t(cbind(cbind(diag(1,q),diag(1,q)),matrix(0,nrow = q,ncol = d-2*q)))

total0=c(Gamma_X%*%alpha0+theta0)
indirect0=c(Gamma_X%*%alpha0)
direct0=c(theta0)

#Gamma_Z%*%alpha0+zeta0

Total_Oracle_hat=Total_Oracle_se=Total_Oracle_cp=matrix(NA,nrow = nsim,ncol = p)
Total_hat=Total_se=Total_cp=matrix(NA,nrow = nsim,ncol = p)
Total_NM_hat=Total_NM_se=Total_NM_cp=matrix(NA,nrow = nsim,ncol = p)
Total_coco_hat=Total_coco_se=Total_coco_cp=matrix(NA,nrow = nsim,ncol = p)

Direct_Oracle_hat=Direct_Oracle_se=Direct_Oracle_cp=matrix(NA,nrow = nsim,ncol = p)
Direct_hat=Direct_se=Direct_cp=matrix(NA,nrow = nsim,ncol = p)
Direct_NM_hat=Direct_NM_se=Direct_NM_cp=matrix(NA,nrow = nsim,ncol = p)
Direct_coco_hat=Direct_coco_se=Direct_coco_cp=matrix(NA,nrow = nsim,ncol = p)


Indirect_Oracle_hat=Indirect_Oracle_se=Indirect_Oracle_cp=matrix(NA,nrow = nsim,ncol = p)
Indirect_hat=Indirect_se=Indirect_cp=matrix(NA,nrow = nsim,ncol = p)
Indirect_NM_hat=Indirect_NM_se=Indirect_NM_cp=matrix(NA,nrow = nsim,ncol = p)
Indirect_coco_hat=Indirect_coco_se=Indirect_coco_cp=matrix(NA,nrow = nsim,ncol = p)


cl <- makeCluster(ncore)
registerDoParallel(cl)
packages <- c("glmnet","mvtnorm","MASS","foreach","doParallel","caret","nleqslv","pqr","ncvreg","emdbook","rlist")
clusterExport(cl, varlist="packages")
clusterEvalQ(cl, lapply(packages, require, character.only=TRUE))

ALLresult <- foreach(run=1:nsim, .combine=abind::abind, .multicombine=TRUE, .init=array(0,c(nrow=36,ncol=p,ndim=0))) %dopar% {
  
  set.seed(run+nsim*1)
  cat(run)
  
  X<-matrix(NA,nrow =N,ncol = p )
  M<-matrix(NA,nrow = N,ncol =q)
  Z<-matrix(NA,nrow = N,ncol =d)
  
  Y<-rep(NA,N)
  
  sigmaxz<-matrix(NA,p+d,p+d)
  for (j in 1:(p+d)) {
    for (jj in 1:(p+d)) {
      sigmaxz[j,jj]=0.5^{abs(j-jj)}
    }
  }
  
  XZ=rmvnorm(N,mean=rep(0,p+d),sigma=sigmaxz)
  
  X=XZ[,1:p]
  Z=XZ[,-(1:p)]
  
  
  # sigmaz<-matrix(NA,d,d)
  # for (j in 1:(d)) {
  #   for (jj in 1:(d)) {
  #     sigmaz[j,jj]=0.5^{abs(j-jj)}
  #   }
  # }
  # 
  # Z=rmvnorm(N,mean=rep(0,d),sigma=sigmaz)
  # X<-Z[,11:13]+rmvnorm(N,rep(0,p),diag(0.5,p,p))
  
  
  sigma2<-matrix(NA,q,q)
  for (j in 1:q) {
    for (jj in 1:q) {
      sigma2[j,jj]=0.5^{abs(j-jj)}
    }
  }
  errm= rmvnorm(N,mean=rep(0,q),sigma=sigma2)
  
  M=X%*%Gamma_X+Z%*%Gamma_Z+errm
  
  switch(case,
         {
           Y=X%*%theta0+M%*%alpha0+Z%*%zeta0+rnorm(N,0,2)
         },
         {
           Y=X%*%theta0+M%*%alpha0+Z%*%zeta0+rt(N,df=3)   
         })
  
  
  sigmau=diag(pho,p,p)
  U=rmvnorm(N,mean=rep(0,p),sigma=sigmau)
  W=X+U
  
  
  ###Gamma_Z%*%alpha0+zeta0 linear effect of Z in total model
  ###########################################Estimation
  
  
  ###################Total
  
  ##################DC
  ZW=cbind(Z,W)
  nFeature=d+p
  cv.fit <- coco(ZW,Y,N,
                 nFeature, p1=d, p2=p, center.Z=F, scale.Z=F, center.y=F, scale.y=F,
                 K=2, tau=sqrt(pho), earlyStopping_max=3, noise="additive", block=T, penalty="lasso", mode="HM")
  init_hat=c(cv.fit$beta.opt)
  init_hat[abs(init_hat) < max(zeta0)/3] <- 0
  zeta_total_init=init_hat[1:d]
  
  H_total.fit=mvr(W,Z,intercept = F,ncv = 10)
  H_total=H_total.fit$Bhat
  
  gamma_hat= ginv(t(W-Z%*% H_total)%*%W/N-sigmau)%*%t(W-Z%*%H_total)%*%(Y-Z%*%zeta_total_init)/N
  
  J_total=t(W-Z%*%H_total)%*%W/N-sigmau
  V_total<-matrix(0,p,p)
  for (int in 1:N) {
    V_total=V_total+ ( (W[int,]-t(H_total)%*%Z[int,])*as.numeric(Y[int]-t(W[int,])%*%gamma_hat-t(Z[int,])%*%zeta_total_init)+sigmau%*%gamma_hat)%*%
      t( (W[int,]-t(H_total)%*%Z[int,])*as.numeric(Y[int]-t(W[int,])%*%gamma_hat-t(Z[int,])%*%zeta_total_init)+sigmau%*%gamma_hat)
    
  }
  V_total= V_total/(N^2)
  Omega_total=ginv(J_total)%*%V_total%*%ginv(J_total)
  
  Total_hat<- c(gamma_hat)
  Total_se<- sqrt(diag(Omega_total))
  Total_cp<-abs(gamma_hat-total0)< Total_se*qnorm(1-0.05/2)
  
  
  #################CoCo
  Total_coco_hat=init_hat[-(1:d)]
  Total_coco_se=c(rep(NA,p))
  Total_coco_cp=c(rep(NA,p))
  
  
  ################DecNM
  WZ=cbind(W,Z)
  cv.glm<-cv.glmnet(WZ,Y,alpha=1,family="gaussian")
  glm.fit<- glmnet(WZ,Y, alpha=1,lambda=cv.glm$lambda.min)
  coef.glm.fit=as.vector(coef(glm.fit))[-1]
  zeta_total_glm_init=coef.glm.fit[-(1:p)]
  zeta_total_glm_init[abs(zeta_total_glm_init) < max(zeta0)/3] <- 0
  
  gamma_NM_hat= ginv(t(W-Z%*% H_total)%*%W/N)%*%t(W-Z%*%H_total)%*%(Y-Z%*%zeta_total_glm_init)/N
  
  J_NM_total=t(W-Z%*%H_total)%*%W/N
  V_NM_total<-matrix(0,p,p)
  for (int in 1:N) {
    V_NM_total=V_NM_total+ ( (W[int,]-t(H_total)%*%Z[int,])*as.numeric(Y[int]-t(W[int,])%*%gamma_NM_hat-t(Z[int,])%*%zeta_total_glm_init))%*%
      t( (W[int,]-t(H_total)%*%Z[int,])*as.numeric(Y[int]-t(W[int,])%*%gamma_NM_hat-t(Z[int,])%*%zeta_total_glm_init))
  }
  V_NM_total= V_NM_total/(N^2)
  Omega_NM_total=ginv(J_NM_total)%*%V_NM_total%*%ginv(J_NM_total)
  
  Total_NM_hat=gamma_NM_hat
  Total_NM_se=sqrt(diag(Omega_NM_total))
  Total_NM_cp=abs(gamma_NM_hat-total0)< Total_NM_se*qnorm(1-0.05/2)
  
  
  ################Oracle
  # Gamma_Z%*%alpha0+zeta0
  Z_oracle_total=Z[,which(c(Gamma_Z%*%alpha0+zeta0)!=0)]
  d_oracle_total=dim(Z_oracle_total)[2]
  XZ_oracle_total=cbind(X,Z_oracle_total)
  
  J_oracle_total=t(XZ_oracle_total)%*%XZ_oracle_total/N
  
  oracle_total_hat=c(ginv(J_oracle_total)%*%t(XZ_oracle_total)%*%Y/N)
  gamma_oracle_hat=oracle_total_hat[1:p]
  
  score2_total<-0
  for (int in 1:N) {
    grad=XZ_oracle_total[int,]%*%t(XZ_oracle_total[int,])
    socre_total=grad%*%oracle_total_hat-XZ_oracle_total[int,]*Y[int]
    score2_total=score2_total+socre_total%*%t(socre_total)
  }
  score2_total=score2_total/(N^2)
  Omega_oracle_total<-ginv(J_oracle_total)%*%score2_total%*%ginv(J_oracle_total)
  
  Total_oracle_hat=gamma_oracle_hat
  Total_oracle_se=c(sqrt(diag(Omega_oracle_total)))[1:p]
  Total_oracle_cp=abs(gamma_oracle_hat-total0)< Total_oracle_se*qnorm(1-0.05/2)
  
  
  
  ##################Direct
  
  ZMW=cbind(Z,M,W)
  nFeature=d+q+p
  cv.fit <- coco(ZMW,Y,N,
                 nFeature, p1=d+q, p2=p, center.Z=F, scale.Z=F, center.y=F, scale.y=F,
                 K=2, tau=sqrt(pho), earlyStopping_max=3, noise="additive", block=T, penalty="lasso", mode="HM")
  init_hat=c(cv.fit$beta.opt)
  init_hat[abs(init_hat) < max(zeta0)/3] <- 0
  zeta_direct_init=init_hat[1:d]
  
  # zeta_direct_init=zeta0
  
  WM=cbind(W,M)
  H_direct.fit=mvr(WM,Z,intercept = F,ncv = 10)
  H_direct= H_direct.fit$Bhat
  
  
  C11=sigmau
  C12=matrix(0,p,q)
  C21=matrix(0,q,p)
  C22=matrix(0,q,q)
  C=rbind( cbind(C11,C12),cbind(C21,C22))
  
  
  HH<-0;SS<-0
  for (int in 1:N) {
    HH=HH+ ((WM[int,]-t(H_direct)%*%Z[int,])%*%t(WM[int,])-C)
    SS=SS+ (WM[int,]-t(H_direct)%*%Z[int,])*c(Y[int]-t(zeta_direct_init)%*%Z[int,])
  }
  HH<-HH/N
  SS<-SS/N
  
  theta_alpha_hat=ginv(HH)%*%SS
  
  
  ########inference
  J_direct=t(WM-Z%*%H_direct)%*%WM/N-C
  V_direct<-matrix(0,p+q,p+q)
  for (int in 1:N) {
    V_direct=V_direct+ ((WM[int,]-t(H_direct)%*%Z[int,])*as.numeric(Y[int]-t(WM[int,])%*%theta_alpha_hat-t(Z[int,])%*%zeta_direct_init )+ C%*%theta_alpha_hat)%*%
      t((WM[int,]-t(H_direct)%*%Z[int,])*as.numeric(Y[int]-t(WM[int,])%*%theta_alpha_hat-t(Z[int,])%*%zeta_direct_init )+C%*% theta_alpha_hat)
  }
  V_direct= V_direct/(N^2)
  Omega_direct=ginv(J_direct)%*%V_direct%*%ginv(J_direct)
  
  
  theta_hat= theta_alpha_hat[1:p]
  Direct_hat<- theta_hat
  Direct_se<- sqrt(diag(Omega_direct))[1:p]
  Direct_cp<-abs(theta_hat-direct0)< Direct_se*qnorm(1-0.05/2)
  
  
  #################CoCo
  Direct_coco_hat=init_hat[-(1:(d+q))]
  Direct_coco_se=c(rep(NA,p))
  Direct_coco_cp=c(rep(NA,p))
  
  
  ###################NM
  WMZ=cbind(W,M,Z)
  cv.glm<-cv.glmnet(WMZ,Y,alpha=1,family="gaussian")
  glm.fit<- glmnet(WMZ,Y, alpha=1,lambda=cv.glm$lambda.min)
  coef.glm.fit=as.vector(coef(glm.fit))[-1]
  zeta_direct_glm_init=coef.glm.fit[-(1:(p+q))]
  zeta_direct_glm_init[abs(zeta_direct_glm_init) < max(zeta0)/3] <- 0
  
  HH<-0;SS<-0
  for (int in 1:N) {
    HH=HH+((WM[int,]-t(H_direct)%*%Z[int,])%*%t(WM[int,]))
    SS=SS+(WM[int,]-t(H_direct)%*%Z[int,])*c(Y[int]-t(zeta_direct_glm_init)%*%Z[int,])
  }
  HH<-HH/N
  SS<-SS/N
  theta_alpha_NM_hat=ginv(HH)%*%SS
  
  ########inference
  J_NM_direct=t(WM-Z%*%H_direct)%*%WM/N
  V_NM_direct<-matrix(0,p+q,p+q)
  for (int in 1:N) {
    V_NM_direct=V_NM_direct+ ((WM[int,]-t(H_direct)%*%Z[int,])*as.numeric(Y[int]-t(WM[int,])%*%theta_alpha_NM_hat-t(Z[int,])%*%zeta_direct_glm_init ))%*%
      t((WM[int,]-t(H_direct)%*%Z[int,])*as.numeric(Y[int]-t(WM[int,])%*%theta_alpha_NM_hat-t(Z[int,])%*%zeta_direct_glm_init ))}
  V_NM_direct= V_NM_direct/(N^2)
  Omega_NM_direct=ginv(J_NM_direct)%*%V_NM_direct%*%ginv(J_NM_direct)
  
  
  theta_NM_hat= theta_alpha_NM_hat[1:p]
  Direct_NM_hat<- theta_NM_hat
  Direct_NM_se<- sqrt(diag(Omega_NM_direct))[1:p]
  Direct_NM_cp<-abs(theta_NM_hat-direct0)< Direct_NM_se*qnorm(1-0.05/2)
  
  
  ###############Oracle
  Z_oracle_direct=Z[,which(c(zeta0)!=0)]
  d_oracle_direct=dim(Z_oracle_direct)[2]
  
  XMZ_oracle_direct=cbind(X,M,Z_oracle_direct)
  MZ_oracle_direct=cbind(M,Z_oracle_direct)
  
  J_oracle_direct= t(XMZ_oracle_direct)%*%XMZ_oracle_direct/N
  
  oracle_direct_hat=c(ginv(J_oracle_direct)%*%t(XMZ_oracle_direct)%*%Y/N)
  theta_oracle_hat=oracle_direct_hat[1:p]
  
  score2_direct<-0
  for (int in 1:N) {
    grad=XMZ_oracle_direct[int,]%*%t(XMZ_oracle_direct[int,])
    socre_direct=grad%*%oracle_direct_hat-XMZ_oracle_direct[int,]*Y[int]
    score2_direct=score2_direct+socre_direct%*%t(socre_direct)
  }
  score2_direct=score2_direct/(N^2)
  Omega_oracle_direct<-ginv(J_oracle_direct)%*%score2_direct%*%ginv(J_oracle_direct)
  
  Direct_oracle_hat=theta_oracle_hat
  Direct_oracle_se=c(sqrt(diag(Omega_oracle_direct)))[1:p]
  Direct_oracle_cp=abs(theta_oracle_hat-direct0)< Direct_oracle_se*qnorm(1-0.05/2)
  
  
  #################################
  #################################       Indirect
  beta_hat= gamma_hat-theta_hat
  
  V_1<-matrix(NA,nrow = N,ncol = p)
  for (int in 1:N) {
    V_1[int,]=ginv(J_total)%*%c( (W[int,]-t(H_total)%*%Z[int,])*as.numeric(Y[int]-t(W[int,])%*%gamma_hat-t(Z[int,])%*%zeta_total_init)+sigmau%*%gamma_hat)
  }
  
  V_2<-matrix(NA,nrow = N,ncol = p)
  Tmat<-cbind(diag(1,p,p),matrix(0,nrow =p ,ncol =q ))
  for (int in 1:N) {
    V_2[int,]=Tmat%*%ginv(J_direct)%*%c((WM[int,]-t(H_direct)%*%Z[int,])*as.numeric(Y[int]-t(WM[int,])%*%theta_alpha_hat-t(Z[int,])%*%zeta_direct_init )+ C%*%theta_alpha_hat)
  }
  
  Cov_V1V2<- cov(V_1,V_2)/N
  Cov_V2V1<- cov(V_2,V_1)/N
  Omega_indirect<-Omega_total+Tmat%*%Omega_direct%*%t(Tmat)-Cov_V1V2-Cov_V2V1
  
  Indirect_hat<- beta_hat
  Indirect_se<- sqrt(diag(Omega_indirect))
  Indirect_cp<-abs(beta_hat-indirect0)< Indirect_se*qnorm(1-0.05/2)
  
  ###Coco
  Indirect_coco_hat=Total_coco_hat-Direct_coco_hat
  Indirect_coco_se=c(rep(NA,p))
  Indirect_coco_cp=c(rep(NA,p))
  
  ####NM
  V_NM_1<-matrix(NA,nrow = N,ncol = p)
  for (int in 1:N) {
    V_NM_1[int,]=ginv(J_NM_total)%*%c( (W[int,]-t(H_total)%*%Z[int,])*as.numeric(Y[int]-t(W[int,])%*%gamma_NM_hat-t(Z[int,])%*%zeta_total_glm_init))
  }
  
  V_NM_2<-matrix(NA,nrow = N,ncol = p)
  for (int in 1:N) {
    V_NM_2[int,]= Tmat%*%ginv(J_NM_direct)%*%c((WM[int,]-t(H_direct)%*%Z[int,])*as.numeric(Y[int]-t(WM[int,])%*%theta_alpha_NM_hat-t(Z[int,])%*%zeta_direct_glm_init ))
  }
  
  Cov_NM_V1V2<- cov(V_NM_1,V_NM_2)/N
  Cov_NM_V2V1<- cov(V_NM_2,V_NM_1)/N
  Omega_NM_indirect<-Omega_NM_total+Tmat%*%Omega_NM_direct%*%t(Tmat)-Cov_NM_V1V2-Cov_NM_V2V1
  
  beta_NM_hat= gamma_NM_hat-theta_NM_hat
  
  Indirect_NM_hat<- beta_NM_hat
  Indirect_NM_se<- sqrt(diag(Omega_NM_indirect))
  Indirect_NM_cp<-abs(beta_NM_hat-indirect0)< Indirect_NM_se*qnorm(1-0.05/2)
  
  
  
  
  ################Oracle
  Tmat1<-cbind(diag(1,p,p),matrix(0,nrow =p ,ncol =(d_oracle_total)))
  Tmat2<-cbind(diag(1,p,p),matrix(0,nrow =p ,ncol =(q+d_oracle_direct)))
  
  V_oracle_1<-matrix(NA,nrow = N,ncol = p)
  for (int in 1:N) {
    V_oracle_1[int,]=Tmat1%*%ginv(J_oracle_total)%*%c((XZ_oracle_total[int,])*as.numeric(Y[int]-t(XZ_oracle_total[int,])%*%oracle_total_hat) )
  }
  
  V_oracle_2<-matrix(NA,nrow = N,ncol = p)
  for (int in 1:N) {
    V_oracle_2[int,]= Tmat2%*%ginv(J_oracle_direct)%*%c((XMZ_oracle_direct[int,])*as.numeric(Y[int]-t(XMZ_oracle_direct[int,])%*%oracle_direct_hat))
  }
  
  Cov_oracle_V1V2<- cov(V_oracle_1,V_oracle_2)/N
  Cov_oracle_V2V1<- cov(V_oracle_2,V_oracle_1)/N
  Omega_oracle_indirect<-Tmat1%*%Omega_oracle_total%*%t(Tmat1)+Tmat2%*%Omega_oracle_direct%*%t(Tmat2)-Cov_oracle_V1V2-Cov_oracle_V2V1
  
  beta_oracle_hat= gamma_oracle_hat-theta_oracle_hat
  
  Indirect_oracle_hat<- beta_oracle_hat
  Indirect_oracle_se<- sqrt(diag(Omega_oracle_indirect))
  Indirect_oracle_cp<-abs(beta_oracle_hat-indirect0)< Indirect_oracle_se*qnorm(1-0.05/2)
  
  
  
  AA<-matrix(NA,nrow =36,ncol = p)
  
  AA[1,]<-Total_hat;AA[2,]<-Total_se;AA[3,]<-Total_cp
  AA[4,]<-Total_NM_hat;AA[5,]<-Total_NM_se;AA[6,]<-Total_NM_cp
  AA[7,]<-Total_coco_hat;AA[8,]<-Total_coco_se;AA[9,]<-Total_coco_cp
  AA[10,]<-Total_oracle_hat;AA[11,]<-Total_oracle_se;AA[12,]<-Total_oracle_cp
  
  
  AA[13,]<-Direct_hat;AA[14,]<-Direct_se;AA[15,]<-Direct_cp
  AA[16,]<-Direct_NM_hat;AA[17,]<-Direct_NM_se;AA[18,]<-Direct_NM_cp
  AA[19,]<-Direct_coco_hat;AA[20,]<-Direct_coco_se;AA[21,]<-Direct_coco_cp
  AA[22,]<-Direct_oracle_hat;AA[23,]<-Direct_oracle_se;AA[24,]<-Direct_oracle_cp
  
  AA[25,]<-Indirect_hat;AA[26,]<-Indirect_se;AA[27,]<-Indirect_cp
  AA[28,]<-Indirect_NM_hat;AA[29,]<-Indirect_NM_se;AA[30,]<-Indirect_NM_cp
  AA[31,]<-Indirect_coco_hat;AA[32,]<-Indirect_coco_se;AA[33,]<-Indirect_coco_cp
  AA[34,]<-Indirect_oracle_hat;AA[35,]<-Indirect_oracle_se;AA[36,]<-Indirect_oracle_cp
  
  return(AA)
}

stopCluster(cl)


for(int in 1:nsim)
{
  Total_hat[int,]=ALLresult[1,,int];Total_se[int,]=ALLresult[2,,int];Total_cp[int,]=ALLresult[3,,int]
  Total_NM_hat[int,]=ALLresult[4,,int];Total_NM_se[int,]=ALLresult[5,,int];Total_NM_cp[int,]=ALLresult[6,,int]
  Total_coco_hat[int,]=ALLresult[7,,int];Total_coco_se[int,]=ALLresult[8,,int];Total_coco_cp[int,]=ALLresult[9,,int]
  Total_Oracle_hat[int,]=ALLresult[10,,int];Total_Oracle_se[int,]=ALLresult[11,,int];Total_Oracle_cp[int,]=ALLresult[12,,int]
  
  Direct_hat[int,]=ALLresult[13,,int];Direct_se[int,]=ALLresult[14,,int];Direct_cp[int,]=ALLresult[15,,int]
  Direct_NM_hat[int,]=ALLresult[16,,int];Direct_NM_se[int,]=ALLresult[17,,int];Direct_NM_cp[int,]=ALLresult[18,,int]
  Direct_coco_hat[int,]=ALLresult[19,,int];Direct_coco_se[int,]=ALLresult[20,,int];Direct_coco_cp[int,]=ALLresult[21,,int]
  Direct_Oracle_hat[int,]=ALLresult[22,,int];Direct_Oracle_se[int,]=ALLresult[23,,int];Direct_Oracle_cp[int,]=ALLresult[24,,int]
  
  Indirect_hat[int,]=ALLresult[25,,int];Indirect_se[int,]=ALLresult[26,,int];Indirect_cp[int,]=ALLresult[27,,int]
  Indirect_NM_hat[int,]=ALLresult[28,,int];Indirect_NM_se[int,]=ALLresult[29,,int];Indirect_NM_cp[int,]=ALLresult[30,,int]
  Indirect_coco_hat[int,]=ALLresult[31,,int];Indirect_coco_se[int,]=ALLresult[32,,int];Indirect_coco_cp[int,]=ALLresult[33,,int]
  Indirect_Oracle_hat[int,]=ALLresult[34,,int];Indirect_Oracle_se[int,]=ALLresult[35,,int];Indirect_Oracle_cp[int,]=ALLresult[36,,int]
}


Total0=matrix(rep(total0, nsim),nrow = nsim,byrow=T)
Direct0=matrix(rep(direct0, nsim),nrow = nsim,byrow=T)
Indirect0=matrix(rep(indirect0, nsim),nrow = nsim,byrow=T)


bias.total=apply(Total_hat-Total0,2,mean)
mse.total=apply( (Total_hat-Total0)^2,2,mean)
sd.total=apply(Total_hat,2,sd)
se.total=apply(Total_se,2,mean)
cp.total=apply(Total_cp,2,mean)
Total_DC <- rbind(bias.total,mse.total,sd.total,se.total,cp.total)

bias.total.NM=apply(Total_NM_hat-Total0,2,mean)
mse.total.NM=apply( (Total_NM_hat-Total0)^2,2,mean)
sd.total.NM=apply(Total_NM_hat,2,sd)
se.total.NM=apply(Total_NM_se,2,mean)
cp.total.NM=apply(Total_NM_cp,2,mean)
Total_NM <- rbind(bias.total.NM,mse.total.NM,sd.total.NM,se.total.NM,cp.total.NM)

bias.total.coco=apply(Total_coco_hat-Total0,2,mean)
mse.total.coco=apply((Total_coco_hat-Total0)^2,2,mean)
sd.total.coco=apply(Total_coco_hat,2,sd)
se.total.coco=apply(Total_coco_se,2,mean)
cp.total.coco=apply(Total_coco_cp,2,mean)
Total_coco <- rbind(bias.total.coco,mse.total.coco,sd.total.coco,se.total.coco,cp.total.coco)

bias.total.Oracle=apply(Total_Oracle_hat-Total0,2,mean)
mse.total.Oracle=apply((Total_Oracle_hat-Total0)^2,2,mean)
sd.total.Oracle=apply(Total_Oracle_hat,2,sd)
se.total.Oracle=apply(Total_Oracle_se,2,mean)
cp.total.Oracle=apply(Total_Oracle_cp,2,mean)
Total_Oracle <- rbind(bias.total.Oracle,mse.total.Oracle,sd.total.Oracle,se.total.Oracle,cp.total.Oracle)



bias.direct=apply(Direct_hat-Direct0,2,mean)
mse.direct=apply((Direct_hat-Direct0)^2,2,mean)
sd.direct=apply(Direct_hat,2,sd)
se.direct=apply(Direct_se,2,mean)
cp.direct=apply(Direct_cp,2,mean)
Direct_DC <- rbind(bias.direct,mse.direct,sd.direct,se.direct,cp.direct)

bias.direct.NM=apply(Direct_NM_hat-Direct0,2,mean)
mse.direct.NM=apply((Direct_NM_hat-Direct0)^2,2,mean)
sd.direct.NM=apply(Direct_NM_hat,2,sd)
se.direct.NM=apply(Direct_NM_se,2,mean)
cp.direct.NM=apply(Direct_NM_cp,2,mean)
Direct_NM <- rbind(bias.direct.NM,mse.direct.NM,sd.direct.NM,se.direct.NM,cp.direct.NM)

bias.direct.coco=apply(Direct_coco_hat-Direct0,2,mean)
mse.direct.coco=apply((Direct_coco_hat-Direct0)^2,2,mean)
sd.direct.coco=apply(Direct_coco_hat,2,sd)
se.direct.coco=apply(Direct_coco_se,2,mean)
cp.direct.coco=apply(Direct_coco_cp,2,mean)
Direct_coco <- rbind(bias.direct.coco,mse.direct.coco,sd.direct.coco,se.direct.coco,cp.direct.coco)

bias.direct.Oracle=apply(Direct_Oracle_hat-Direct0,2,mean)
mse.direct.Oracle=apply((Direct_Oracle_hat-Direct0)^2,2,mean)
sd.direct.Oracle=apply(Direct_Oracle_hat,2,sd)
se.direct.Oracle=apply(Direct_Oracle_se,2,mean)
cp.direct.Oracle=apply(Direct_Oracle_cp,2,mean)
Direct_Oracle <- rbind(bias.direct.Oracle,mse.direct.Oracle,sd.direct.Oracle,se.direct.Oracle,cp.direct.Oracle)


bias.indirect=apply(Indirect_hat-Indirect0,2,mean)
mse.indirect=apply((Indirect_hat-Indirect0)^2,2,mean)
sd.indirect=apply(Indirect_hat,2,sd)
se.indirect=apply(Indirect_se,2,mean)
cp.indirect=apply(Indirect_cp,2,mean)
Indirect_DC <- rbind(bias.indirect,mse.indirect,sd.indirect,se.indirect,cp.indirect)

bias.indirect.NM=apply(Indirect_NM_hat-Indirect0,2,mean)
mse.indirect.NM=apply((Indirect_NM_hat-Indirect0)^2,2,mean)
sd.indirect.NM=apply(Indirect_NM_hat,2,sd)
se.indirect.NM=apply(Indirect_NM_se,2,mean)
cp.indirect.NM=apply(Indirect_NM_cp,2,mean)
Indirect_NM <- rbind(bias.indirect.NM,mse.indirect.NM,sd.indirect.NM,se.indirect.NM,cp.indirect.NM)


bias.indirect.coco=apply(Indirect_coco_hat-Indirect0,2,mean)
mse.indirect.coco=apply((Indirect_coco_hat-Indirect0)^2,2,mean)
sd.indirect.coco=apply(Indirect_coco_hat,2,sd)
se.indirect.coco=apply(Indirect_coco_se,2,mean)
cp.indirect.coco=apply(Indirect_coco_cp,2,mean)
Indirect_coco <- rbind(bias.indirect.coco,mse.indirect.coco,sd.indirect.coco,se.indirect.coco,cp.indirect.coco)

bias.indirect.Oracle=apply(Indirect_Oracle_hat-Indirect0,2,mean)
mse.indirect.Oracle=apply((Indirect_Oracle_hat-Indirect0)^2,2,mean)
sd.indirect.Oracle=apply(Indirect_Oracle_hat,2,sd)
se.indirect.Oracle=apply(Indirect_Oracle_se,2,mean)
cp.indirect.Oracle=apply(Indirect_Oracle_cp,2,mean)
Indirect_Oracle <- rbind(bias.indirect.Oracle,mse.indirect.Oracle,sd.indirect.Oracle,se.indirect.Oracle,cp.indirect.Oracle)




# result_total<-as.matrix(cbind(apply(Total_DC,1,mean),
#                               apply(Total_NM,1,mean),
#                               apply(Total_coco,1,mean)))
# 
# 
# result_direct<-as.matrix(cbind(apply(Direct_DC,1,mean),
#                                apply(Direct_NM,1,mean),
#                                apply(Direct_coco,1,mean)))

result_total<-as.matrix(cbind( c(mean(Total_DC[1,]),sum(Total_DC[2,]),apply(Total_DC[3:5,],1,mean)),
                               c(mean(Total_NM[1,]),sum(Total_NM[2,]),apply(Total_NM[3:5,],1,mean)),
                               c(mean(Total_coco[1,]),sum(Total_coco[2,]),apply(Total_coco[3:5,],1,mean)),
                               c(mean(Total_Oracle[1,]),sum(Total_Oracle[2,]),apply(Total_Oracle[3:5,],1,mean))))

result_direct<-as.matrix(cbind( c(mean(Direct_DC[1,]),sum(Direct_DC[2,]),apply(Direct_DC[3:5,],1,mean)),
                                c(mean(Direct_NM[1,]),sum(Direct_NM[2,]),apply(Direct_NM[3:5,],1,mean)),
                                c(mean(Direct_coco[1,]),sum(Direct_coco[2,]),apply(Direct_coco[3:5,],1,mean)),
                                c(mean(Direct_Oracle[1,]),sum(Direct_Oracle[2,]),apply(Direct_Oracle[3:5,],1,mean))))

result_indirect<-as.matrix(cbind( c(mean(Indirect_DC[1,]),sum(Indirect_DC[2,]),apply(Indirect_DC[3:5,],1,mean)),
                                  c(mean(Indirect_NM[1,]),sum(Indirect_NM[2,]),apply(Indirect_NM[3:5,],1,mean)),
                                  c(mean(Indirect_coco[1,]),sum(Indirect_coco[2,]),apply(Indirect_coco[3:5,],1,mean)),
                                  c(mean(Indirect_Oracle[1,]),sum(Indirect_Oracle[2,]),apply(Indirect_Oracle[3:5,],1,mean))))



colnames(result_total)=c("Total:Double-debias","Decorrelated-only","CoCoLasso","Oracle")
rownames(result_total)=c("bias","mse","sd","se","CP")

colnames(result_direct)=c("Direcrt:Double-debias","Decorrelated-only","CoCoLasso","Oracle")
rownames(result_direct)=c("bias","mse","sd","se","CP")

colnames(result_indirect)=c("Indirecrt:Double-debias","Decorrelated-only","CoCoLasso","Oracle")
rownames(result_indirect)=c("bias","mse","sd","se","CP")


result_total
result_direct
result_indirect


save.image("Norm_pho01_theta-1.RData")



