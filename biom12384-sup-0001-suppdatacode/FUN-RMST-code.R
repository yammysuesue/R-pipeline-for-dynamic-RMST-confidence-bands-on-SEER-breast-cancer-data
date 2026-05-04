
# firt column of data is event time, second column is censoring indicator, third column is treatment indicator
# points is time points to calculate risk difference
# (t0,t1) is time interval for integrated risk difference

FUN.IRD <- function(data,t0,t1,B=100,Umatrix11=NULL,Umatrix22=NULL)
{

D <- data

set.seed(66)


Ptime  <- D[,1]
Pcens  <- D[,2]
Ptrt   <- D[,3]


# sample size for the two groups
n11 <- sum(Ptrt==0)
n22 <- sum(Ptrt==1)
n <- n11+n22


#--- time to event
U11 <- Ptime[Ptrt==0]
U22 <- Ptime[Ptrt==1]

#--- censoring (1:event)
dt11 <- Pcens[Ptrt==0]
dt22 <- Pcens[Ptrt==1]




W11 <- rep(0,B)
W22 <- rep(0,B)
W11H <- rep(0,B)
W22H <- rep(0,B)




# all distinct failure times
tau11 <- sort(U11[dt11==1])
K11 <- length(tau11)

# number of at risks and deaths
Y11 <- rep(-1,K11)
d11 <- rep(-1,K11)


idx11L <- max((tau11<=t0)*(1:K11))
idx11U <- max((tau11<=t1)*(1:K11))


# number of death and at risk at each observed failure time
for (k in 1:K11){
  Y11[k] <- sum(U11>=tau11[k])
  d11[k] <- sum(tau11==tau11[k])
}

# KM estimate
checktie11 <- rep(-1,K11)
checktie11[1] <- 1
checktie11[-1] <- diff(Y11)!=0
S11 <- cumprod(1-d11*checktie11/Y11)



if (is.null(Umatrix11)) {Umatrix11 <- rnorm(idx11U*B)}


# generate resample for integration over [t0,t1] with uniform weight
W11 <- rep(0,B); hhat11t0 <- t1-t0
hhat11 <- rep(-1,K11)

if (idx11U>0){
  hhat11 <- rev(cumsum(rev(diff(c(tau11[1:idx11U],t1))*S11[1:idx11U])))
  if (idx11L==0) {hhat11t0 <- hhat11[idx11L+1]+1*(tau11[idx11L+1]-t0)}
  if (idx11L>0) {hhat11t0 <- hhat11[idx11L]-S11[idx11L]*(t0-tau11[idx11L])}
  W11 <- matrix(Umatrix11[1:(idx11U*B)],nrow=B)%*%(pmin(hhat11[1:idx11U],hhat11t0)/Y11[1:idx11U])
}

var11 <- sum(d11[1:idx11U]*(pmin(hhat11[1:idx11U],hhat11t0)/Y11[1:idx11U])^2)







# all distinct failure times
tau22 <- sort(U22[dt22==1])
K22 <- length(tau22)

# number of at risks and deaths
Y22 <- rep(-1,K22)
d22 <- rep(-1,K22)


idx22L <- max((tau22<=t0)*(1:K22))
idx22U <- max((tau22<=t1)*(1:K22))


# number of death and at risk at each observed failure time
for (k in 1:K22){
  Y22[k] <- sum(U22>=tau22[k])
  d22[k] <- sum(tau22==tau22[k])
}

# KM estimate
checktie22 <- rep(-1,K22)
checktie22[1] <- 1
checktie22[-1] <- diff(Y22)!=0
S22 <- cumprod(1-d22*checktie22/Y22)




if (is.null(Umatrix22)) {Umatrix22 <- rnorm(idx22U*B)}


# generate resample for integration over [t0,t1] with uniform weight
W22 <- rep(0,B); hhat22t0 <- t1-t0
hhat22 <- rep(-1,K22)

if (idx22U>0){
  hhat22 <- rev(cumsum(rev(diff(c(tau22[1:idx22U],t1))*S22[1:idx22U])))
  if (idx22L==0) {hhat22t0 <- hhat22[idx22L+1]+1*(tau22[idx22L+1]-t0)}
  if (idx22L>0) {hhat22t0 <- hhat22[idx22L]-S22[idx22L]*(t0-tau22[idx22L])}
  W22 <- matrix(Umatrix22[1:(idx22U*B)],nrow=B)%*%(pmin(hhat22[1:idx22U],hhat22t0)/Y22[1:idx22U])
}

var22 <- sum(d22[1:idx22U]*(pmin(hhat22[1:idx22U],hhat22t0)/Y22[1:idx22U])^2)



WW <- (hhat22t0-hhat11t0)/(t1-t0)


return(cbind(c(WW*(t1-t0),W22-W11), c(hhat11t0,W11), c(hhat22t0,W22)))

}








FUN.RMST.CB <- function(data,tL,tU)
{
Ptime  <- data[,1]
Pcens  <- data[,2]
Ptrt   <- data[,3]



####################################################################################


allt0 <- unique(sort(Ptime))

B <- 1000

set.seed(888)

Umatrix11 <- rnorm(sum(Pcens[Ptrt==0])*B)
Umatrix22 <- rnorm(sum(Pcens[Ptrt==1])*B)


dRMST <- matrix(-1,B+1,length(allt0))
RMST11 <- matrix(-1,B+1,length(allt0))
RMST22 <- matrix(-1,B+1,length(allt0))

for(i in 1:length(allt0))
{
tmp <- FUN.IRD(data=D,t0=0,t1=allt0[i],B=B,Umatrix11=Umatrix11,Umatrix22=Umatrix22)
dRMST[,i] <- tmp[,1]
RMST11[,i] <- tmp[,2]
RMST22[,i] <- tmp[,3]
}





idx = which(allt0>=tL & allt0<=tU)


par(mfrow=c(1,2))


qq=apply(t(abs(RMST22[-1,idx]))/sqrt(diag(var(RMST22[-1,idx]))),2,max,na.rm=T)
q95=quantile(qq,0.95)


# Confidence band for the RMTL curve for group 1
plot(allt0,allt0-RMST22[1,],ylim=c(0,6),type="n",lwd=2,xlab="Follow-up time",ylab="RMTL")
polygon(c(allt0[idx],rev(allt0[idx])),c(allt0[idx],rev(allt0[idx]))-c(RMST22[1,idx]-q95*sqrt(diag(var(RMST22[-1,idx]))),rev(RMST22[1,idx]+q95*sqrt(diag(var(RMST22[-1,idx]))))),
  col="grey",border=FALSE)
lines(allt0,allt0-RMST22[1,],lwd=2,lty=1)
lines(allt0[idx],allt0[idx]-(RMST22[1,idx]-1.96*sqrt(diag(var(RMST22[-1,idx])))),lwd=2,lty=2)
lines(allt0[idx],allt0[idx]-(RMST22[1,idx]+1.96*sqrt(diag(var(RMST22[-1,idx])))),lwd=2,lty=2)
abline(h=0,lwd=2,lty=3)
#dev.off()




# Confidence band for the difference in RMST curves
qq=apply(t(abs(dRMST[-1,idx]))/sqrt(diag(var(dRMST[-1,idx]))),2,max)
q95=quantile(qq,0.95)

plot(allt0,dRMST[1,],ylim=c(-2,2),type="n",lwd=2,xlab="Follow-up time",ylab="Difference in RMST")
polygon(c(allt0[idx],rev(allt0[idx])),c(dRMST[1,idx]-q95*sqrt(diag(var(dRMST[-1,idx]))),rev(dRMST[1,idx]+q95*sqrt(diag(var(dRMST[-1,idx]))))),
  col="grey",border=FALSE)
lines(allt0,dRMST[1,],lwd=2,lty=1)
lines(allt0[idx],dRMST[1,idx]-1.96*sqrt(diag(var(dRMST[-1,idx]))),lwd=2,lty=2)
lines(allt0[idx],dRMST[1,idx]+1.96*sqrt(diag(var(dRMST[-1,idx]))),lwd=2,lty=2)
abline(h=0,lwd=2,lty=3)
#dev.off()

}




