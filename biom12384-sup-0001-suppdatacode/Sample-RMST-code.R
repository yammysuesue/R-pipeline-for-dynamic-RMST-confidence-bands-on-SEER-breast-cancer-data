# Sample Code for RMST curve

source("FUN-RMST-code.R")

library(survival)


D <- na.omit(pbc[,c("time","status","trt")])

D[,1] <- D[,1]/365.25
D[,2] <- 1*(D[,2]==2)
D[,3] <- 2-D[,3]

Ptime  <- D[,1]
Pcens  <- D[,2]
Ptrt   <- D[,3]


min(max(Ptime[Ptrt==0]),max(Ptime[Ptrt==1]))
max(min(Ptime[Ptrt==0&Pcens==1]), min(Ptime[Ptrt==1&Pcens==1]))
summary(survfit(Surv(Ptime,Pcens)~Ptrt))


# lower and upper bound of the time interval for constructing confidence bands
tL <- 0.2
tU <- 12



FUN.RMST.CB(D, tL=tL, tU=tU)















##

