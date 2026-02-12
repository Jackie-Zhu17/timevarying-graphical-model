library('BDgraph')
library('igraph')


# p=20
p = 20; Tr=2
G1 <- diag(0,20)
G1[1,c(3,8)] <- 1
G1[2,c(7,13,17)] = 1
G1[3,c(5,16)] <- 1
G1[4,c(11,15)] <- 1
G1[6,c(7,11,15,16)] = 1
G1[7,c(9,13,17)] <- 1
G1[11,c(14,16,19)] = 1
G1[13,c(17,20)] <- 1
g1 = graph.adjacency(G1,mode="undirected")
tkplot(g1, layout=layout.kamada.kawai,vertex.label=rep('',p),vertex.size=5,
       vertex.color="gray80", canvas.width=650, canvas.height=600 )

# 10 edges changed
G2 <- diag(0,20)
G2[1,c(3,7)] <- 1
G2[2,c(7,13,19)] = 1
G2[3,c(5,10)] <- 1
G2[4,c(11,16)] <- 1
G2[6,c(7,10,15,19)] = 1
G2[7,c(9,13,18)] <- 1
G2[11,c(13,16,20)] = 1
G2[13,c(17,19)] <- 1
g2 = graph.adjacency(G2,mode="undirected")
tkplot(g2, layout=layout.kamada.kawai,vertex.label=rep('',p),vertex.size=5,
       vertex.color="gray80", canvas.width=650, canvas.height=600 )

# 15 edges changed
G2 <- diag(0,20)
G2[1,c(3,7)] <- 1
G2[2,c(7,14,19)] = 1
G2[3,c(6,10)] <- 1
G2[4,c(11,16)] <- 1
G2[6,c(8,10,15,19)] = 1
G2[7,c(9,14,18)] <- 1
G2[11,c(13,16,20)] = 1
G2[13,c(18,19)] <- 1
g2 = graph.adjacency(G2,mode="undirected")
tkplot(g2, layout=layout.kamada.kawai,vertex.label=rep('',p),vertex.size=5,
       vertex.color="gray80", canvas.width=650, canvas.height=600 )









set.seed(5)
temp <- diag(rnorm(p)*0.001+0.5) + G1*matrix(runif(p*p,0.5,1)*sample(c(-1,1),p*p,replace=TRUE),p,p)
temp2 <- temp + t(temp) + diag(rowSums(G1+t(G1))/2.5)
any(eigen(temp2,only.values=T)$values <= 0)
Omega1.true <- (diag(diag(temp2)^-0.5) %*% temp2 %*% diag(diag(temp2)^-0.5))*2



set.seed(24)
temp <- diag(rnorm(p)*0.001+0.5) + G2*matrix(runif(p*p,0.5,1)*sample(c(-1,1),p*p,replace=TRUE),p,p)
temp2 <- temp + t(temp) + diag(rowSums(G2+t(G2))/2.5)
any(eigen(temp2,only.values=T)$values <= 0)
Omega2.true <- (diag(diag(temp2)^-0.5) %*% temp2 %*% diag(diag(temp2)^-0.5))*2


# # frequency 30
# C=5
rho.true <- c(
  rep(
    c(
      rep(0,3*Tr),
      (1-cos(seq(0,pi,length.out=2*Tr)))*0.5,
      rep(1,5*Tr),
      (1-cos(seq(pi,2*pi,length.out=3*Tr)))*0.5,
      rep(0,2*Tr)
    )
    ,5)
)

# # C=10
# rho.true <- c(
#   rep(
#     c(
#       rep(0,3*Tr),
#       (1-cos(seq(0,pi,length.out=2*Tr)))*0.5,
#       rep(1,5*Tr),
#       (1-cos(seq(pi,2*pi,length.out=3*Tr)))*0.5,
#       rep(0,2*Tr)
#     )
#     ,10)
# )



# frequency 50
# C=3
# rho.true <- c(
#   rep(
#     c(
#       rep(0,3*Tr),
#       (1-cos(seq(0,pi,length.out=6*Tr)))*0.5,
#       rep(1,5*Tr),
#       (1-cos(seq(pi,2*pi,length.out=9*Tr)))*0.5,
#       rep(0,2*Tr)
#     )
#     ,3)
# )

## C=6
# rho.true <- c(
#   rep(
#     c(
#       rep(0,3*Tr),
#       (1-cos(seq(0,pi,length.out=6*Tr)))*0.5,
#       rep(1,5*Tr),
#       (1-cos(seq(pi,2*pi,length.out=9*Tr)))*0.5,
#       rep(0,2*Tr)
#     )
#     ,6)
# )

rho.true <- round(rho.true,4)
plot(x=seq(1:length(rho.true)), y=rho.true)


# plot(x=seq(1:30), y=rho.true[1:30])
# plot(x=seq(1:50), y=rho.true[1:50])

Sigma1.true <- solve(Omega1.true)
Sigma2.true <- solve(Omega2.true)

Omegas.true <- array(NA,c(p,p,length(rho.true)))

for(t in 1:length(rho.true)) {
  Omegas.true[,,t] <- (1-rho.true[t])*Omega1.true + rho.true[t]*Omega2.true
  Omegas.true[,,t] <- round(Omegas.true[,,t],4)
}


p <- dim(Omegas.true)[1]; T <- dim(Omegas.true)[3]
y <- matrix(NA,p,T)
for(t in 1:T) y[,t] <- rnorm(p) %*% chol(solve(Omegas.true[,,t]))
plot(x = seq(1:length(rho.true)), y = y[8,], type = 'l')
save(y, Omegas.true, file='data/p20_n150_T5_denoise_20e_15d_641064_denoise.rda')



