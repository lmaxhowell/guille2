library(ggplot2)
load("model.sim.RData")
load("real.data.funcs.RData")
load("df.models.RData")
Time <- 16
states <- c("N","B1","LB","L_B","LB_","L_B_","S")

tls <- sapply(1:nrow(df.models),function(i) theta.length(i))

ggplot(df.mle,aes(par,mle)) + geom_boxplot() + facet_wrap(~model.code) + geom_point(aes(par,true),col="darkorange")
for(i in 1:nrow(df.models)){
  df.restricted <- df.mle[df.mle$model.code==i,]
  df.restricted <- df.restricted[df.restricted$convergence==0,]
  npars <- nrow(df.restricted)/(89*2)
  df.true <- df.restricted[1:npars,c(1,3)]
  p <- ggplot(df.restricted,aes(par,mle)) + geom_boxplot() + geom_point(data=df.true,aes(par,true),col="darkorange")
  ggsave(paste0("plots/ms.sim",i,".png"),p,height = 17,width = 30,units ="cm")
  if((i%%10)==0){
    print(i)
  }
}
actual.rmse <- function(df){
  pars <- unique(df$par)
  vec <- sapply(1:length(pars),function(x){
    df2 <- df[df$par==pars[x],]
    rmse <- sqrt(sum((df2[,2]-df2[,3])^2)/(2*89))
    return(rmse)
  })
  return(vec)
}
df.prep <- function(i){
  df.restricted <- df.mle[df.mle$model.code==i,]
  df.restricted <- df.restricted[df.restricted$convergence==0,]
  return(df.restricted)
}

RMSE <- function(i){
  df <- df.prep(i)
  rtnv <- actual.rmse(df)
  return(rtnv)
}

# sapply(1:nrow(df.models),RMSE)
df.rmse <- data.frame("par"=unlist(lapply(1:nrow(df.models),function(i){
                                                            df <- df.mle[df.mle$model.code==i,]
                                                            npars <- nrow(df)/(89*2)
                                                            return(df[1:npars,1])
                                                            })),
                      "RMSE"=unlist(lapply(1:nrow(df.models),RMSE)),
                      "model.code"=rep(1:nrow(df.models),tls))
df.rmse <- cbind(df.rmse,"AveRMSE"=rep(sapply(1:nrow(df.models),function(x) {
                                                                    df <- df.rmse[df.rmse$model.code==x,]
                                                                    return(sum(df[,2])/nrow(df))
                                                                    }),tls))
ggplot(df.rmse,aes(model.code,AveRMSE)) + geom_col()

par.group <- function(vec){
  group <- rep("p",length(vec))
  pars <- c("phi","delta","kappa","rho","gamma")
  ind <- lapply(pars,function(x) grep(x,vec))
  for(i in 1:length(pars)){
    group[ind[[i]]] <- pars[i]
  }
  return(group)
}
df.mle <- cbind(df.mle,"par.group"=par.group(df.mle$par))
df.rmse <- cbind(df.rmse,"par.group"=par.group(df.rmse$par))

nphis <- sapply(1:nrow(df.models),function(i){
            length(grep("phi",df.mle[df.mle$model.code==i,1]))/(2*89)
          })
nphis>2 # is phi state dependant?
df.rmse <- cbind(df.rmse,"phi.sdep"=rep(nphis>2,tls))

df.rmse2 <- data.frame("model.code"=1:nrow(df.models),
                       "AveRMSE"=sapply(1:nrow(df.models),function(x) {
                                                                    df <- df.rmse[df.rmse$model.code==x,]
                                                                    return(sum(df[,2])/nrow(df))
                                                                    }),
                       "phi.sdep"=nphis>2,
                       "npars"=tls)
ggplot(df.rmse2,aes(model.code,AveRMSE,fill=phi.sdep)) + geom_col()
ggplot(df.rmse2,aes(model.code,AveRMSE,fill=npars)) + geom_col()
ggplot(df.rmse2,aes(AveRMSE,npars,col=phi.sdep)) + geom_point()

View(df.mle[df.mle$model.code==which.max(df.rmse2$AveRMSE),])

boundry <- function(i){
  df <- df.mle[df.mle$model.code==i,]
  isb <- (df$mle<=0.025) | (df$mle>=0.975)
  return(isb)
}

df.mle <- cbind(df.mle, "boundry"=(df.mle$mle<=0.025) | (df.mle$mle>=0.975))
df.mle <- cbind(df.mle, "npars"=rep(tls,tls*2*89))
df.mle <- cbind(df.mle, "phi.sdep"=rep(nphis>2,tls*2*89))

ggplot(df.mle[df.mle$boundry & df.mle$convergence==0,],aes(model.code,fill=as.factor(npars))) + geom_bar()
ggplot(df.mle[df.mle$boundry & df.mle$convergence==0,],aes(model.code,fill=phi.sdep)) + geom_bar()

sel <- df.rmse2$model.code[df.rmse2$AveRMSE<0.2]

ggplot(df.mle[df.mle$boundry & df.mle$convergence==0 & df.mle$model.code %in% sel,],aes(par,mle,fill=as.factor(npars))) + geom_boxplot() + facet_wrap(~model.code) + geom_point(aes(par,true),col="darkorange")
ggplot(df.mle[df.mle$boundry & df.mle$convergence==0 & df.mle$model.code %in% sel,],aes(par,mle,fill=phi.sdep)) + geom_boxplot() + facet_wrap(~model.code) + geom_point(aes(par,true),col="darkorange")

df.est <- data.frame("model.code"=1:nrow(df.models),
                     "est"=sapply(1:nrow(df.models),function(x) sum(df.mle[df.mle$model.code==x,]$estimatable))/(2*89*tls),
                     "phi.sdep"=nphis>2,
                     "npars"=tls)

ggplot(df.est,aes(model.code,est)) + geom_col()
ggplot(df.est,aes(model.code,est,fill=phi.sdep)) + geom_col()
ggplot(df.est,aes(model.code,est,fill=npars)) + geom_col()

df.mle.sim <- df.mle
load("ms.RData")
df.models <- cbind(df.models,"estimatable"=df.est$est>0.75)
df.aic <- cbind(df.aic,"ave"=df.est$est,"estimatable"=df.models$estimatable)
