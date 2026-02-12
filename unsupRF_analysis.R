library(doParallel)
library(abind)
library(plyr)
library(glassoFast)

load('../Data/p20_n150_T5_denoise_20e_15d_641064_denoise.rda')
X <- y
Omega.true <- Omegas.true

x <- t(X)

## set parameter
n = dim(x)[1]
p = dim(x)[2]
Gt.true = (abs(Omegas.true)>0.1)*1 - array(diag(1,p),c(p,p,n))
## Step1: fix bin size:n0
n0 = 2
## Step2: tune knots number:K
K = 30


# segmentation
T1 <- n - n %% n0
Time_series_array <- sapply(1:(T1/n0), function(t) {x[seq(n0*t-n0+1,n0*t),]}, simplify = 'array')
t_list <- seq(n0%/%2+1,T1,by=n0)
T_count <- length(t_list)

S <- sapply(alply(Time_series_array,3),
            function(Tt) {t(Tt) %*% Tt/n0},
            simplify = 'array')

# knots location(equally distributed)
## ensure knots location doesn't exceed t location
k_list <- seq(min(t_list), max(t_list), by = (max(t_list)-min(t_list))%/%(K-1))

S_k = array(NA, dim=c(p,p,K))
t_k_mat = matrix(0, nrow=150, ncol=30)
for (i in 1:n){
  dist_min_idx = which.min(abs(i-k_list))
  t_k_mat[i,dist_min_idx] = 1
}
for (k in 1:K){
  bin_k_idx = which(t_k_mat[,k]==1)
  bin_k_x = x[bin_k_idx,]
  #S_k[,,k] = t(bin_k_x) %*% bin_k_x/(length(bin_k_idx)-1)
  S_k[,,k] = cov(bin_k_x)
}



Omega_k_list = sapply(alply(S_k,3), function(x1) solve(x1+diag(1,p)*0.01), simplify = 'array')
Omega_t_list = sapply(alply(S,3), function(x1) solve(x1+diag(1,p)*0.01), simplify = 'array')




for (k in 1:K){
  Omega_k_list[,,k] = glassoFast(S_k[,,k], 0.01)$wi
}



Omega_k_lower_list = sapply(alply(Omega_k_list,3), 
                            function(x1) {
                              x1[upper.tri(x1)] = 0
                              return(x1[lower.tri(x1)])
                            },
                            simplify = 'array')
Omega_k_lower_1 = Omega_k_lower_list[,1]
Omega_k_lower_2 = Omega_k_lower_list[,2]


library(randomForestSRC)
tmp = sidClustering(t(Omega_k_lower_list),k=3)
tmp$clustering
