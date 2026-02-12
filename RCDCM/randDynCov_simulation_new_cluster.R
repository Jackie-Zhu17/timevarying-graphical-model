# # Jie's paper time-varying
# ## example p = 15, n = 1001
# library(dplyr)
library(doParallel)
library(abind)
library(plyr)
# library(loggle)
# data(example)  ## load example dataset
# ## data matrix and true precision matrices
# X <- example$X
# Omega.true <- example$Omega.true
#load('C:/Users/ZHC/Desktop/Lin/pj_code/simulation/kernel/Data_15_0.25_0.1_0.3_5pd_500.rda')
load('../../../Data/p20_n150_T3_denoise_20e_15d_61210184.rda')
X <- y
Omega.true <- Omegas.true
#########################################################
## Our model
#' @param x data matrix of dimension \eqn{n} x \eqn{p}.
#' @param h Bandwidth of the kernel smooth function.(larger,cover more omega_k)
#' @param K Number of the knots.
#' @param lambda1 Non-negative scalar. Induces sparsity in dynamic precision matrix.
#' @param lambda2 Non-negative scalar. Induces similarity between dynamic precision matrix and kernel matrices.
#' @param n0 Number of points in each segmentation.
########################################################
# X <- result$X
# Omega.true <- result$Omega.true
source('./randDynCov_new_cluster.R')
source('./rdcmSummary_new_0.01.R')


x <- t(X)
ncore = 6

## set parameter
n = dim(x)[1]
p = dim(x)[2]
Gt.true = (abs(Omegas.true)>0.1)*1 - array(diag(1,p),c(p,p,n))
## Step1: fix bin size:n0
n0.cand <- c(2)
#n0.cand <- c(25)
## Step2: tune knots number:K
#K.cand <- c(10,20,40)
K.cand <- c(75)
## Step3: tune bandwidth:h
K_h.cand <- c()
for (K in K.cand){
  tau <- (n-1)%/%K
  # h.cand <- c(seq(round(3/8*tau), round(5/8*tau), by = round(1/16*tau)), 
  #             seq(round(6/8*tau), round(8/8*tau), by = round(1/8*tau)))
  h.cand <- c(seq(round(3/4*tau), round(3/4*tau), by = round(1/4*tau)))
  K_h.cand <- rbind(K_h.cand,expand.grid(K, h.cand))
}
colnames(K_h.cand) <- c('K', 'h')
## Step4: tune rho,lambda2

lams.cand <- c()
# for (lam2 in lam2.cand){
#   lam1.cand = (1+lam2)*rho.cand
#   lams.cand <- rbind(lams.cand,expand.grid(lam2, lam1.cand))
# }
# lams.cand <- cbind(lams.cand, lams.cand[,2]/(1+lams.cand[,1]))
# colnames(lams.cand) <- c('lam2','lam1', 'rho')

lams.cand <- rbind(lams.cand,expand.grid(500, unique(c(seq(6e-5,1e-4,length.out = 1),
                                                        seq(1e-4,5e-4,length.out = 3),
                                                        seq(5e-4,2e-3,length.out = 6)))))
lams.cand <- rbind(lams.cand,expand.grid(800, unique(c(seq(6e-5,1e-4,length.out = 1),
                                                        seq(1e-4,5e-4,length.out = 3),
                                                        seq(5e-4,1e-3,length.out = 6)))))
lams.cand <- rbind(lams.cand,expand.grid(1000, unique(c(seq(1e-5,6e-5,length.out = 1),
                                                        seq(6e-5,1e-4,length.out = 1),
                                                        seq(1e-4,2e-4,length.out = 2),
                                                        seq(2e-4,1e-3,length.out = 6)))))

colnames(lams.cand) <- c('lam2', 'rho')



tuning.cand <- merge(lams.cand, merge(K_h.cand, n0.cand, all = TRUE), all = TRUE)
tuning.cand = arrange(tuning.cand, lam2)
ntuning <- nrow(tuning.cand)
colnames(tuning.cand) <- c('lam2', 'rho', 'K', 'h', 'n0')
#Omega_t_list_est <- array(NA,c(p,p,T_count,ntuning))
#bic.rdc <- aic.rdc <- TPRt <- FPRt <- state <- array(NA,ntuning)


myCluster <- makeCluster(ncore, # number of cores to use
                         type = "PSOCK") # type of cluster
registerDoParallel(myCluster)
writeLines(c(""), "log2.txt")

final_result <- foreach(i = 1:ntuning, .combine = 'rbind', .packages=c("abind", 'plyr')) %dopar% {
  
  # regularizing parameters
  lam2 <- tuning.cand[i,1]
  rho <- tuning.cand[i,2]
  K <- tuning.cand[i,3]
  h <- tuning.cand[i,4]
  n0 <- tuning.cand[i,5]
  k_list = seq(2,150,2)
  G=25
  
  # estimation
  est <- randDynCov(x, h, K, max.iter = 8000, rho, lam2, n0, k_list = k_list, G = G, icore = i)
  
  Omega_t_list_curr <- est$Omega_t_list
  S = est$S
  state <- est$state
  T_count <- dim(Omega_t_list_curr)[3]
  t_list <- est$t_list
  count = est$count
  
  # summary result
  Gt.rdc.mid <- Omega_t_list_curr
  Gt.rdc.whole <- abind(rep(alply(Omega_t_list_curr,3),each=n0)[1:n],along=3)
  Gt.true.mid <- Gt.true[,,t_list]

  # TP_whole = sum((abs(Gt.rdc.whole)>0.001) + Gt.true == 2)/dim(Gt.rdc.whole)[3]
  # TN_whole = sum((abs(Gt.rdc.whole)>0.001) + Gt.true == 0)/dim(Gt.rdc.whole)[3]
  # FP_whole = (sum((abs(Gt.rdc.whole)>0.001) - Gt.true == 1)-p*n)/dim(Gt.rdc.whole)[3]
  # FN_whole = sum(Gt.true - (abs(Gt.rdc.whole)>0.001) == 1)/dim(Gt.rdc.whole)[3]
  # P_whole = sum(Gt.true)/dim(Gt.rdc.whole)[3]
  # N_whole = (sum(1-Gt.true)-p*n)/dim(Gt.rdc.whole)[3]
  
  Tr = 2
  rho.true <- c(
    rep(
      c(
        rep(0,3*Tr),
        (1-cos(seq(0,pi,length.out=6*Tr)))*0.5,
        rep(1,5*Tr),
        (1-cos(seq(pi,2*pi,length.out=9*Tr)))*0.5,
        rep(0,2*Tr)
        )
        ,3) 
  )



  TP_whole = sapply(1:dim(Gt.rdc.whole)[3],
                    function(i){sum((abs(Gt.rdc.whole[,,i])>0.01) + Gt.true[,,i] == 2)},
                    simplify = 'array')
  TN_whole = sapply(1:dim(Gt.rdc.whole)[3],
                    function(i){sum((abs(Gt.rdc.whole[,,i])>0.01) + Gt.true[,,i] == 0)},
                    simplify = 'array')
  FP_whole = sapply(1:dim(Gt.rdc.whole)[3],
                    function(i){(sum((abs(Gt.rdc.whole[,,i])>0.01) - Gt.true[,,i] == 1)-p)},
                    simplify = 'array')
  FN_whole = sapply(1:dim(Gt.rdc.whole)[3],
                    function(i){sum(Gt.true[,,i] - (abs(Gt.rdc.whole[,,i])>0.01) == 1)},
                    simplify = 'array')
  
  state1_list = which(rho.true==0)
  state2_list = which(rho.true==1)
  state3_list = which(rho.true!=0 & rho.true!=1)
  
  TPRt_whole = sum((abs(Gt.rdc.whole)>0.01) + Gt.true == 2)/sum(Gt.true)
  FPRt_whole = (sum((abs(Gt.rdc.whole)>0.01) - Gt.true == 1)-p*n)/(sum(1-Gt.true)-p*n)
  
  TPRt_s1 = sum((abs(Gt.rdc.whole[,,state1_list])>0.01) + Gt.true[,,state1_list] == 2)/sum(Gt.true[,,state1_list])
  FPRt_s1 = (sum((abs(Gt.rdc.whole[,,state1_list])>0.01) - Gt.true[,,state1_list] == 1)-p*length(state1_list))/(sum(1-Gt.true[,,state1_list])-p*length(state1_list))
  
  TPRt_s2 = sum((abs(Gt.rdc.whole[,,state2_list])>0.01) + Gt.true[,,state2_list] == 2)/sum(Gt.true[,,state2_list])
  FPRt_s2 = (sum((abs(Gt.rdc.whole[,,state2_list])>0.01) - Gt.true[,,state2_list] == 1)-p*length(state2_list))/(sum(1-Gt.true[,,state2_list])-p*length(state2_list))
  
  TPRt_s3 = sum((abs(Gt.rdc.whole[,,state3_list])>0.01) + Gt.true[,,state3_list] == 2)/sum(Gt.true[,,state3_list])
  FPRt_s3 = (sum((abs(Gt.rdc.whole[,,state3_list])>0.01) - Gt.true[,,state3_list] == 1)-p*length(state3_list))/(sum(1-Gt.true[,,state3_list])-p*length(state3_list))
  
  # TPRt_whole2 = sum((abs(Gt.rdc.whole)>0.005) + Gt.true == 2)/sum(Gt.true)
  # FPRt_whole2 = (sum((abs(Gt.rdc.whole)>0.005) - Gt.true == 1)-p*n)/(sum(1-Gt.true)-p*n)
  # TPRt_whole3 = sum((abs(Gt.rdc.whole)>0.01) + Gt.true == 2)/sum(Gt.true)
  # FPRt_whole3 = (sum((abs(Gt.rdc.whole)>0.01) - Gt.true == 1)-p*n)/(sum(1-Gt.true)-p*n)
  # TPRt_whole4 = sum((abs(Gt.rdc.whole)>0.05) + Gt.true == 2)/sum(Gt.true)
  # FPRt_whole4 = (sum((abs(Gt.rdc.whole)>0.05) - Gt.true == 1)-p*n)/(sum(1-Gt.true)-p*n)
  FDR_whole = mean(FP_whole/(FP_whole + TP_whole))
  F1_whole = mean(2*TP_whole/(2*TP_whole + FP_whole + FN_whole))
  MCC_whole = mean((TP_whole*TN_whole - FP_whole*FN_whole)/
    (sqrt((TP_whole+FP_whole)*(TP_whole+FN_whole))*sqrt((TN_whole+FP_whole)*(TN_whole+FN_whole))))
  
  # TPRt_mid <- sum((abs(Gt.rdc.mid)>0.001) + Gt.true.mid == 2)/sum(Gt.true.mid)
  # FPRt_mid <- (sum((abs(Gt.rdc.mid)>0.001) - Gt.true.mid == 1)-p*T_count)/(sum(1-Gt.true.mid)-p*T_count)

  aic_m = aic_cal_m(S,Omega_t_list_curr,n0,h)
  bic_m = bic_cal_m(S,Omega_t_list_curr,n0,h)
  nll = nll_cal(S,Omega_t_list_curr,n0)
  bic_penalty = bic_penalty_cal(S,Omega_t_list_curr,n0,h)
  aic_penalty = aic_penalty_cal(S,Omega_t_list_curr,n0,h)
  
  sink("log2.txt", append=TRUE)
  cat(paste('round', i, 
            ' FPR_whole:', round(FPRt_whole,3), ' TPR_whole:', round(TPRt_whole,3),
            ' FDR', round(FDR_whole,3), ' F1:', round(F1_whole, 3), ' MCC_whole:', round(MCC_whole, 3),
            ' aic_m:', round(aic_m,3), ' bic_m:', round(bic_m, 3),
            ' Count:', count,
            '. \n', sep=''))
  sink()
  return(c(FPRt_whole, TPRt_whole,
           FPRt_s1, TPRt_s1, FPRt_s2, TPRt_s2, FPRt_s3, TPRt_s3, 
           FDR_whole, F1_whole, MCC_whole,
           aic_m, bic_m, nll, aic_penalty, bic_penalty,
           state, count))
}  # end of loop for all lambdas

stopCluster(myCluster)

colnames(final_result) <- c('FPR_whole', 'TPR_whole',
                            'FPRt_s1', 'TPRt_s1', 'FPRt_s2', 'TPRt_s2', 'FPRt_s3', 'TPRt_s3',
                            'FDR', 'F1', 'MCC',
                            'aic_m', 'bic_m', 'nll', 'aic_penalty', 'bic_penalty',
                            'state', 'count')
result <- cbind(tuning.cand, final_result)


write.csv(result, './final_result_p20_n150_T3_denoise_20e_15d_61210184_0.01.csv', row.names = FALSE)
