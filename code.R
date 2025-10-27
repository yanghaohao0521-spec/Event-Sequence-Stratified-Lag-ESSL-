rm(list=ls())

library(dlnm)
library(splines)
library(tsModel)
library(dplyr)
library(mgcv)
library(nlme)
library(ggplot2)
library(reshape2)
library(gnm)
library(corrplot) 
library(psych)
#Data Preparation
setwd("/Users/Desktop")
alldata <- read.csv("data.csv",header = T,sep = ",")
alldata$date <- as.Date(alldata$date)
alldata <- subset(alldata, month %in% c("1", "2", "3","11", "12"))

#Normality Test and Time Series Plot
#QQ plot test of death distribution
qqnorm(alldata$death, main ="QQ for Crabs")
qqline(alldata$death)

#Draw a time trend graph
dat <- melt(alldata,id=c("date","time"),measure.vars
            = (c("Total","Mean.temperature","PM2.5")),
            variable.name = "measure",value.name)

p <- ggplot(dat, aes(x =date, y = value,color="red"))+
  geom_line(aes(group=measure,col=measure),size=0.3)+
  scale_x_date(date_labels = "%Y",date_breaks = "1 year")+
  facet_grid(measure~.,scales = "free")+
  xlab("Year")+
  ylab("Value")+
  theme_bw()+
  theme( axis.title=element_text(size=10,face="plain",color="black"),
         axis.text = element_text(size=10,face="plain",color="black"),
         legend.background = element_blank())
p+theme(legend.position = "none")

#Correlation Analysis 

#SELECT COLUMNS
data1 <- subset(alldata,select=c(PM2.5,PM10,SO2,O3,NO2,CO,Mean.temperature,RH))

#RENAME COLUMNS
colnames(data1) = c("PM2.5","PM10","SO2","O3","NO2","CO","Mean.temperature","RH")

#CACULATE PEARSON CORRELATION COEFFICIENTS
M<- cor(data1, use="pairwise.complete.obs", method="spearman")
#TEST FOR CORRELATION BETWEEN SAMPLES
P<- round(as.matrix(corr.test(data1, use="pairwise.complete.obs",method = "spearman")$p),3)

##DRAW AND SAVE THE CORRELATION PLOT
png(file = "correlationplot.png", width = 3000, height = 3000, res = 300)
corrplot(M, p.mat = P, method = "circle", type = "lower",
         sig.level = c(.001, .01, .05),  tl.pos="lt", tl.col="black", tl.cex=2,  tl.offset=0.2,cl.pos="r",
         insig = "label_sig", pch.cex = 2, pch.col="red",cl.cex = 2)
corrplot(M,  type="upper", method="number",
         col="coral4",  tl.pos="n", cl.pos="n", number.cex = 1.0, add=T,diag=F)
dev.off()

#Creating a time stratification factor
alldata$year <- as.factor(format(alldata$date,format="%Y")) 
alldata$month <- as.factor(months(alldata$date)) 
alldata$dow <- as.factor(weekdays(alldata$date)) 
alldata$stratum <- with(alldata, factor(paste(year,month,dow,sep="-")))


#Establishing cross-basis functions (DLNM)
cb.CS <- crossbasis(alldata$CS_2.5_4,
                    lag=14,
                    argvar=list(fun="lin"),
                    arglag=list(fun="ns",df=3))

#Fitting a case-crossover model (Poisson + gnm)
model <- gnm(alldata$Total~ cb.CS+ns(RH,3)+ns(O3,3)
             +ns(PM2.5,3)+ns(SO2,3)+ns(time,4),
             family=poisson(),eliminate=factor(stratum),data=alldata)

#AIC
AIC<--2*sum(dpois(model$y,model$fitted.value,log=TRUE))+
  2*summary(model)$df[3]*summary(model)$dispersion
AIC

#Hysteresis Effect Prediction and Plotting
pred.CS <- crosspred(cb.CS,model,cen=0,by=1,at=1,cumul=TRUE)
plot(pred.CS,"slices" ,var=1,col=2,cex.axis=1.0,xlab="Lag days",ylab="RR with 95%CI",
     main="Total",cex.main=1.0,type="p",pch=18,ci="bars")

#95%CI
layout(matrix(1:2, nrow=1, byrow=T))
plot(pred.CS,"slices" ,var=1,col=2,cex.axis=1.0,xlab="Lag days",ylab="RR with 95%CI",
     main="Total",cex.main=1.0,type="p",pch=18,ci="bars")
plot(pred.CS,"slices" ,var=1,col=2,cum=T,cex.axis=1.0,xlab="Lag days",ylab="Cumulative RR",
     main="Total",cex.main=1.0,type="p",pch=18,ci="bars")

#(lag014CRR)
R1 <- round(cbind(pred.CS$allRRfit,pred.CS$allRRlow,pred.CS$allRRhigh)
            [c(as.character(1)),],digits=3)
R1

#RR
RR <- pred.CS$matRRfit["1",]
RR_low <- pred.CS$matRRlow["1",]
RR_high <- pred.CS$matRRhigh["1",]
outcomeRR <-  cbind(RR,RR_low,RR_high)  
write.csv(outcomeRR, file = "CS-ALL-RR.csv")

RR <- pred.CS$cumRRfit["1",]
RR_low <- pred.CS$cumRRlow["1",]
RR_high <- pred.CS$cumRRhigh["1",]
outcomeRR <-  cbind(RR,RR_low,RR_high)  
write.csv(outcomeRR, file = "CS-ALL-CRR.csv")

matRR <- as.data.frame(pred.CS$matRRfit)
matRR$TEMP<-rownames(matRR)
matRR_data <- melt(matRR,id="TEMP")
colnames(matRR_data)<-c("TEMP","Lag","RR")
matRRlow <- as.data.frame(pred.CS$matRRlow)
matRRlow$TEMP<-rownames(matRRlow)
matRRlow_data <- melt(matRRlow,id="TEMP")
colnames(matRRlow_data)<-c("TEMP","Lag","RRlow")
matRRhigh <- as.data.frame(pred.CS$matRRhigh)
matRRhigh$TEMP<-rownames(matRRhigh)
matRRhigh_data <- melt(matRRhigh,id="TEMP")
colnames(matRRhigh_data)<-c("TEMP","Lag","RRhigh")
mat_data<-cbind(matRR_data,matRRlow_data$RRlow,matRRhigh_data$RRhigh)
colnames(mat_data)[4:5]<-c("low","high")
write.csv(mat_data,"mat_data_TEMP.csv")

cumRR <- as.data.frame(pred.CS$cumRRfit)
cumRR$TEMP<-rownames(cumRR)
cumRR_data <- melt(cumRR,id="TEMP")
colnames(cumRR_data)<-c("TEMP","Lag","RR")
cumRRlow <- as.data.frame(pred.CS$cumRRlow)
cumRRlow$TEMP<-rownames(cumRRlow)
cumRRlow_data <- melt(cumRRlow,id="TEMP")
colnames(cumRRlow_data)<-c("TEMP","Lag","RRlow")
cumRRhigh <- as.data.frame(pred.CS$cumRRhigh)
cumRRhigh$TEMP<-rownames(cumRRhigh)
cumRRhigh_data <- melt(cumRRhigh,id="TEMP")
colnames(cumRRhigh_data)<-c("TEMP","Lag","RRhigh")
cum_data<-cbind(cumRR_data,cumRRlow_data$RRlow,cumRRhigh_data$RRhigh)
colnames(cum_data)[4:5]<-c("low","high")
write.csv(cum_data,"cum_data_TEMP.csv")

#Joint events: PM2.5 + CS
arglag <- list(fun="ns",df=3)
cb.HWD <- crossbasis(alldata$CS_10_2_PM2.5_37.5,
                     lag=14,
                     argvar=list(fun="lin"),
                     arglag=arglag)

model <- gnm(alldata$Total~ cb.HWD+ns(RH,3)+ns(O3,3)+ns(SO2,3)+ns(time,4),
 family=poisson(),eliminate=factor(stratum),data=alldata)


pred.HWD1 <- crosspred(cb.HWD,model,cen=1,by=1,cumul=TRUE)


###ceshi ,ci.arg=list(density=0)
plot(pred.HWD1,"slices" ,var=2,lty=1,cumul=TRUE,col="#0072B2",lwd=2.0,cex.axis=1.0,xlab="Lag days",ylab="Cumulative Relative Risk",
     main="PM2.5+CS in different types",cex.main=1.5,
     ci="area",ci.arg=list(col=adjustcolor("#0072B2",alpha.f=0.2)),ylim=c(0.98,1.4))
lines(pred.HWD1,var=3,col="#00A087FF",lty=1,cumul=TRUE,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#00A087FF", alpha.f=0.2)))
lines(pred.HWD1,var=4,col="#E64B35E5",lty=1,cumul=TRUE,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#E64B35E5", alpha.f=0.2)))
#mtext("woman",cex=1,col="red")
legend("top",legend=(c("CS occurring alone","PM2.5 occurring alone","PM2.5+CS"))
       ,col=c("#0072B2","#00A087FF","#E64B35E5"),lty=1,cex = 1.3,
       bty="n",x.intersp = 0.6,y.intersp = 0.7,lwd=2.5)

plot(pred.HWD1,"slices" ,var=2,lty=1,col="#0072B2",lwd=2.0,cex.axis=1.0,xlab="Lag days",ylab="Relative Risk",
     main="PM2.5+CS in different types",cex.main=1.5,
     ci="area",ci.arg=list(col=adjustcolor("#0072B2",alpha.f=0.2)),ylim=c(0.98,1.07))
lines(pred.HWD1,var=3,col="#00A087FF",lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#00A087FF", alpha.f=0.2)))
lines(pred.HWD1,var=4,col="#E64B35E5",lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#E64B35E5", alpha.f=0.2)))
#mtext("<60",cex=1,col="red")
legend("top",legend=(c("CS occurring alone","PM2.5 occurring alone","PM2.5+CS"))
       ,col=c("#0072B2","#00A087FF","#E64B35E5"),lty=1,cex = 1.3,
       bty="n",x.intersp = 0.6,y.intersp = 0.7,lwd=2.5)


###RR
RR <- pred.HWD1$matRRfit["2",]
RR_low <- pred.HWD1$matRRlow["2",]
RR_high <- pred.HWD1$matRRhigh["2",]
outcomeRR <-  cbind(RR,RR_low,RR_high)   
write.csv(outcomeRR, file = "-2-RR.csv")


###CRR
CRR <- pred.HWD1$cumRRfit["2",]
CRR_low <- pred.HWD1$cumRRlow["2",]
CRR_high <- pred.HWD1$cumRRhigh["2",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)   
write.csv(outcomeCRR, file = "-2-CRR.csv")

###RR
RR <- pred.HWD1$matRRfit["3",]
RR_low <- pred.HWD1$matRRlow["3",]
RR_high <- pred.HWD1$matRRhigh["3",]
outcomeRR <-  cbind(RR,RR_low,RR_high)   
write.csv(outcomeRR, file = "-3-RR.csv")


###CRR
CRR <- pred.HWD1$cumRRfit["3",]
CRR_low <- pred.HWD1$cumRRlow["3",]
CRR_high <- pred.HWD1$cumRRhigh["3",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)   
write.csv(outcomeCRR, file = "-3-CRR.csv")

RR <- pred.HWD1$matRRfit["4",]
RR_low <- pred.HWD1$matRRlow["4",]
RR_high <- pred.HWD1$matRRhigh["4",]
outcomeRR <-  cbind(RR,RR_low,RR_high)   
write.csv(outcomeRR, file = "-4-RR.csv")

###CRR
CRR <- pred.HWD1$cumRRfit["4",]
CRR_low <- pred.HWD1$cumRRlow["4",]
CRR_high <- pred.HWD1$cumRRhigh["4",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)   
write.csv(outcomeCRR, file = "-4-CRR.csv")



#Sequence analysis (PM2.5-CS, CS-PM2.5)
#PM2.5-CS
arglag <- list(fun="ns",df=3)
cb.HWD <- crossbasis(alldata$PM2.5_CS_2.5_4_lag49,
                     lag=14,
                     argvar=list(fun="lin"),
                     arglag=arglag)

model <- gnm(alldata$Total~ cb.HWD+ns(RH,3)+ns(O3,3)+ns(SO2,3)+ns(time,4),
             family=poisson(),eliminate=factor(stratum),data=alldata)

pred.HWD1 <- crosspred(cb.HWD,model,cen=0,by=1,cumul=TRUE)
plot(pred.HWD1,"slices" ,var=1,lty=1,col="#0072B2",cum=T,lwd=2.0,cex.axis=1.0,xlab="Lag days",ylab="Cumulative Relative Risk",
     main="PM2.5-CS in different interval times",cex.main=1.5,
     ci="area",ci.arg=list(col=adjustcolor("#0072B2",alpha.f=0.2)),ylim=c(0.98,1.7))
lines(pred.HWD1,var=2,col="#00A087FF",cum=T,lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#00A087FF", alpha.f=0.2)))
lines(pred.HWD1,var=3,col="#E64B35E5",cum=T,lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#E64B35E5", alpha.f=0.2)))
#mtext("Male",cex=1,col="red")
legend("top",legend=(c("0-4days","5-9days","10-14days"))
       ,col=c("#0072B2","#00A087FF","#E64B35E5"),lty=1,cex = 1.3,
       bty="n",x.intersp = 0.6,y.intersp = 0.7,lwd=2.5)

###ceshi ,ci.arg=list(density=0)
plot(pred.HWD1,"slices" ,var=1,lty=1,col="#0072B2",lwd=2.0,cex.axis=1.0,xlab="Lag days",ylab="Relative Risk",
     main="PM2.5-CS in different interval times",cex.main=1.5,
     ci="area",ci.arg=list(col=adjustcolor("#0072B2",alpha.f=0.2)),ylim=c(0.97,1.07))
lines(pred.HWD1,var=2,col="#00A087FF",lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#00A087FF", alpha.f=0.2)))
lines(pred.HWD1,var=3,col="#E64B35E5",lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#E64B35E5", alpha.f=0.2)))
#mtext("≥65",cex=1,col="red")
legend("top",legend=(c("0-4days","5-9days","10-14days"))
       ,col=c("#0072B2","#00A087FF","#E64B35E5"),lty=1,cex = 1.3,
       bty="n",x.intersp = 0.6,y.intersp = 0.7,lwd=2.5)

###ceshi ,ci.arg=list(density=0)

###RR
RR <- pred.HWD1$matRRfit["1",]
RR_low <- pred.HWD1$matRRlow["1",]
RR_high <- pred.HWD1$matRRhigh["1",]
outcomeRR <-  cbind(RR,RR_low,RR_high) 
write.csv(outcomeRR, file = "pm-1-RR.csv")

###CRR
CRR <- pred.HWD1$cumRRfit["1",]
CRR_low <- pred.HWD1$cumRRlow["1",]
CRR_high <- pred.HWD1$cumRRhigh["1",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)   
write.csv(outcomeCRR, file = "pm-1-CRR.csv")

###RR
RR <- pred.HWD1$matRRfit["2",]
RR_low <- pred.HWD1$matRRlow["2",]
RR_high <- pred.HWD1$matRRhigh["2",]
outcomeRR <-  cbind(RR,RR_low,RR_high)  
write.csv(outcomeRR, file = "pm-2-RR.csv")


###CRR
CRR <- pred.HWD1$cumRRfit["2",]
CRR_low <- pred.HWD1$cumRRlow["2",]
CRR_high <- pred.HWD1$cumRRhigh["2",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)  
write.csv(outcomeCRR, file = "pm-2-CRR.csv")

###RR
RR <- pred.HWD1$matRRfit["3",]
RR_low <- pred.HWD1$matRRlow["3",]
RR_high <- pred.HWD1$matRRhigh["3",]
outcomeRR <-  cbind(RR,RR_low,RR_high)  
write.csv(outcomeRR, file = "pm-3-RR.csv")


###CRR
CRR <- pred.HWD1$cumRRfit["3",]
CRR_low <- pred.HWD1$cumRRlow["3",]
CRR_high <- pred.HWD1$cumRRhigh["3",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)   
write.csv(outcomeCRR, file = "pm-3-CRR.csv")


#cs-pm2.5
arglag <- list(fun="ns",df=3)
cb.HWD <- crossbasis(alldata$CS_2.5_4_PM2.5_lag49,
                     lag=14,
                     argvar=list(fun="lin"),
                     arglag=arglag)

model <- gnm(alldata$Total~ cb.HWD+ns(RH,3)+ns(O3,3)+ns(SO2,3)+ns(time,4),
             family=poisson(),eliminate=factor(stratum),data=alldata)


pred.HWD1 <- crosspred(cb.HWD,model,cen=0,by=1,cumul=TRUE)
plot(pred.HWD1,"slices" ,var=1,lty=1,col="#0072B2",cum=T,lwd=2.0,cex.axis=1.0,xlab="Lag days",ylab="Cumulative Relative Risk",
     main="CS-PM2.5 in different interval times",cex.main=1.5,
     ci="area",ci.arg=list(col=adjustcolor("#0072B2",alpha.f=0.2)),ylim=c(0.83,1.3))
lines(pred.HWD1,var=2,col="#00A087FF",cum=T,lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#00A087FF", alpha.f=0.2)))
lines(pred.HWD1,var=3,col="#E64B35E5",cum=T,lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#E64B35E5", alpha.f=0.2)))
#mtext("Male",cex=1,col="red")
legend("top",legend=(c("0-4days","5-9days","10-14days"))
       ,col=c("#0072B2","#00A087FF","#E64B35E5"),lty=1,cex = 1.3,
       bty="n",x.intersp = 0.6,y.intersp = 0.7,lwd=2.5)

###ceshi ,ci.arg=list(density=0)
plot(pred.HWD1,"slices" ,var=1,lty=1,col="#0072B2",lwd=2.0,cex.axis=1.0,xlab="Lag days",ylab="Relative Risk",
     main="CS-PM2.5 in different interval times",cex.main=1.5,
     ci="area",ci.arg=list(col=adjustcolor("#0072B2",alpha.f=0.2)),ylim=c(0.97,1.07))
lines(pred.HWD1,var=2,col="#00A087FF",lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#00A087FF", alpha.f=0.2)))
lines(pred.HWD1,var=3,col="#E64B35E5",lty=1,lwd=2.0,
      ci="area",ci.arg=list(col=adjustcolor("#E64B35E5", alpha.f=0.2)))
#mtext("≥65",cex=1,col="red")
legend("top",legend=(c("0-4days","5-9days","10-14days"))
       ,col=c("#0072B2","#00A087FF","#E64B35E5"),lty=1,cex = 1.3,
       bty="n",x.intersp = 0.6,y.intersp = 0.7,lwd=2.5)

###ceshi ,ci.arg=list(density=0)

###RR
RR <- pred.HWD1$matRRfit["1",]
RR_low <- pred.HWD1$matRRlow["1",]
RR_high <- pred.HWD1$matRRhigh["1",]
outcomeRR <-  cbind(RR,RR_low,RR_high)  
write.csv(outcomeRR, file = "pm-1-RR.csv")

###CRR
CRR <- pred.HWD1$cumRRfit["1",]
CRR_low <- pred.HWD1$cumRRlow["1",]
CRR_high <- pred.HWD1$cumRRhigh["1",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)  
write.csv(outcomeCRR, file = "pm-1-CRR.csv")

###RR
RR <- pred.HWD1$matRRfit["2",]
RR_low <- pred.HWD1$matRRlow["2",]
RR_high <- pred.HWD1$matRRhigh["2",]
outcomeRR <-  cbind(RR,RR_low,RR_high)  
write.csv(outcomeRR, file = "pm-2-RR.csv")


###CRR
CRR <- pred.HWD1$cumRRfit["2",]
CRR_low <- pred.HWD1$cumRRlow["2",]
CRR_high <- pred.HWD1$cumRRhigh["2",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)  
write.csv(outcomeCRR, file = "pm-2-CRR.csv")

###RR
RR <- pred.HWD1$matRRfit["3",]
RR_low <- pred.HWD1$matRRlow["3",]
RR_high <- pred.HWD1$matRRhigh["3",]
outcomeRR <-  cbind(RR,RR_low,RR_high) 
write.csv(outcomeRR, file = "pm-3-RR.csv")


###CRR
CRR <- pred.HWD1$cumRRfit["3",]
CRR_low <- pred.HWD1$cumRRlow["3",]
CRR_high <- pred.HWD1$cumRRhigh["3",]
outcomeCRR <- cbind(CRR,CRR_low,CRR_high)  
write.csv(outcomeCRR, file = "pm-3-CRR.csv")



