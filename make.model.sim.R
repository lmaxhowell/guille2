l <- as.numeric(commandArgs(trailingOnly=TRUE)[1]) #needed to queue jobs on storm

if(l==1){
  load("gf.storm.RData")
  library(parallel)
  
  Time <- ncol(ch)-1
  mv <- suff.stat(ch)
  states <- c("N","B1","LB","L_B","LB_","L_B_","S")
  
  load("real.data.funcs.RData")
  load("df.models.RData")
  
  tls <- sapply(1:nrow(df.models),function(i) theta.length(i))
  
  cores <- 89
  n <- 2*cores
  set.seed(846541147)
  seeds <- sample(1:.Machine$integer.max,n)
  
  dat.sim.wrap2 <- function(theta,i,seed){
    # theta is the vector of parameters
    # mv is the data
    # i is a number corresponding to the row of the model df
    # rho is always the same
    
    # phi
    mcs <- df.models[i,]
    num.s <- unname(unlist(mcs[2]))
    num.a <- unname(unlist(mcs[3]))
    mrp <- model.retrieve.phi(num.s,num.a,theta) # model retrieve phi
    phi <- mrp$phi
    theta <- theta[-(1:(mrp$theta.cut))]
    # View(phi[,,1])
    # View(phi[,,2])
    # View(phi[,,3])
    
    # delta
    mro <- model.retrieve.other(df.models[i,]$delta,1) # model retrieve other
    if(mro$len==1){
      theta.del <- theta[1:mro$len]
    }else{
      theta.del <- c(-Inf,theta[1:mro$len])
    }
    del <- untrans(logistic(theta.del),mro$struc$age,mro$struc$time,mro$struc$state)
    theta <- theta[-(1:mro$len)]
    # View(del[,,1])
    
    # kappa
    mro <- model.retrieve.other(df.models[i,]$kappa,2) # model retrieve other
    if(mro$len==1){
      theta.kap <- theta[(1:mro$len)]
    }else{
      theta.kap <- c(-Inf,theta[(1:mro$len)],-Inf)
    }
    kap <- untrans(logistic(theta.kap),mro$struc$age,mro$struc$time,mro$struc$state)
    theta <- theta[-(1:mro$len)]
    # View(kap[,,1])
    
    
    # rho
    rho <- rho.trans(logistic(theta[1:3]))
    theta <- theta[-(1:3)]
    # View(rho[1,,])
    
    # gamma
    mro <- model.retrieve.other(df.models[i,]$gamma,1) # model retrieve other
    if(mro$len==1){
      theta.gam <- theta[(1:mro$len)]
    }else{
      theta.gam <- c(-Inf,theta[(1:mro$len)])
    }
    gam <- untrans(logistic(theta.gam),mro$struc$age,mro$struc$time,mro$struc$state)
    theta <- theta[-(1:mro$len)]
    # View(gam[,,1])
    
    if(length(theta)!=1){
      stop("theta the wrong length")
    }
    # p
    p  <- untrans(logistic(c(theta[1],Inf,-Inf)),list(1:Time),list(1:(Time)),list(1,2:6,length(states)))
    # View(p[,,1])
    
    psi <- make.psi(del,kap,rho,gam)
    
    dat <- dat.simulate2(phi,psi,p,ni2[1:15],ni.s,seed)
    
    return(dat)
  }
  
  ni.s <- list()
  for(i in 1:length(ni2[1:15])){
    ni.s[[i]] <- rep("N",length(ni2[[i]]))
  }
  
  tls <- sapply(1:nrow(df.models),function(i) theta.length(i))
  
  theta <- lapply(1:nrow(df.models),function(i) logit(runif(tls[i],0.05,0.95)))
  dat <- lapply(1:nrow(df.models),function(i) mclapply(seeds,function(x) dat.sim.wrap2(theta[[i]],i,x),mc.cores=cores))
  print("data generated")
  mv <- lapply(1:nrow(df.models),function(i) mclapply(1:n,function(x) suff.stat(dat[[i]][[x]]),mc.cores=cores))
  print("sufficient statistics calculated")
  
  op <- lapply(1:nrow(df.models),function(i){
    mclapply(1:n,function(x){
      starter <- theta[[i]]
      opp <- optim(starter,
                   ll.m,
                   mv=mv[[i]][[x]],
                   i=i,
                   control=list(maxit=10000,fnscale=-1),
                   hessian=TRUE
      )
      print(paste0("i=",i,", x=",x))
      return(c(opp,list("true"=starter)))
    },mc.cores=cores)
  })
  
  print("optimisation complete")
  
  save(op,file="model.sim.big.RData")
  
  dummy.op <- function(i){
    rtnobj <- list("par"=rep(NA,tls[i]),
                   "value"=NA,
                   "counts"=NA,
                   "convergence"=NA,
                   "hessian"=array(NA,dim=c(tls[i],tls[i])),
                   "message"=NULL)
    return(rtnobj)
  }
  op2 <- lapply(1:nrow(df.models),function(i){
            lapply(1:n,function(x){
               if(length(op[[i]][[x]])<5){
                 return(dummy.op(i))
               }else{
                 return(op[[i]][[x]])
               }
            })
         })
  
  
  par.name.fun <- function(i){
    if(df.models$phi.state[i]=="c" && df.models$phi.age[i]=="c"){
      phi.name <- c("phi")
    }else if(df.models$phi.state[i]=="c" && df.models$phi.age[i]!="c"){
      phi.name <- paste0("phi",as.numeric(df.models$phi.age[i]):(as.numeric(df.models$phi.age[i])+1))
    }else if(df.models$phi.age[i]=="0"){
      phi.name <- paste0("phi",states)
      # }else if(df.models$phi.state[i]!="c"){
    }else{
      sd <- strsplit(df.models$phi.state[i],"")[[1]]
      phi.name <- c()
      if(length(sd)==1){
        if(sd=="1"){
          phi.name <- c(phi.name,paste0("phi",df.models$phi.age[i],states[1]),paste0("phi",as.numeric(df.models$phi.age[i])+1,states[1]))
          phi.name <- c(phi.name,paste0("phi",states[2:length(states)]))
        }else{
          phi.name <- c(phi.name,paste0("phi",states[1]))
          phi.name <- c(phi.name,paste0("phi",df.models$phi.age[i],states[2]),paste0("phi",as.numeric(df.models$phi.age[i])+1,states[2]))
          phi.name <- c(phi.name,paste0("phi",states[3:length(states)]))
        }
      }else if(length(sd)==2){
        phi.name <- c(phi.name,paste0("phi",df.models$phi.age[i],states[1]),paste0("phi",as.numeric(df.models$phi.age[i])+1,states[1]))
        phi.name <- c(phi.name,paste0("phi",df.models$phi.age[i],states[2]),paste0("phi",as.numeric(df.models$phi.age[i])+1,states[2]))
        phi.name <- c(phi.name,paste0("phi",states[3:length(states)]))
      }
    }
    otherparams <- c("delta","kappa","gamma")
    removal.factor <- list(2:length(states),2:(length(states)-1),2:length(states))
    for(x in 4:6){
      if(df.models[i,x]=="c"){
        assign(paste0(otherparams[x-3],".name"),otherparams[x-3])
      }else if(df.models[i,x]=="d"){
        assign(paste0(otherparams[x-3],".name"),paste0(otherparams[x-3],states[removal.factor[[x-3]]]))
      }
    }
    rho.name <- paste0("rho",c(23,4,5))
    p.name <- "p"
    
    return(c(phi.name,delta.name,kappa.name,rho.name,gamma.name,p.name))
  }
  
  hess.fun <- function(hessian){
    # if(((det(-hessian)<0.001) & (det(-hessian)>-0.001)) | (sum(is.na(hessian))>0)){
    if(rcond(-hessian)< .Machine$double.eps){
      return(rep(NA,dim(hessian)[1]))
    }else{
      return(diag(solve(-hessian)))
    }
  }
  
  par.names <- lapply(1:nrow(df.models),function(i) par.name.fun(i) )
  
  df.mle <- data.frame("par"=unlist(sapply(par.names,rep,n)),
                       "mle"=unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:n,function(x) logistic(op2[[i]][[x]]$par))))),
                       "true"=unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:n,function(x) logistic(op2[[i]][[x]]$true))))),
                       "value"=rep(unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:n,function(x) op2[[i]][[x]]$value)))),rep(tls,each=n)),
                       "convergence"=rep(unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:n,function(x) op2[[i]][[x]]$convergence)))),rep(tls,each=n)),
                       "var"=unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:n,function(x) hess.fun(op2[[i]][[x]]$hessian))))),
                       "model.code"=rep(df.models$model.code,tls*n),
                       "hess"=unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:n,function(x) hess.fun(op2[[i]][[x]]$hessian))))),
                       "rep"=unlist(lapply(1:nrow(df.models),function(i) rep(1:n,each=tls[i]))),
                       "aic"=rep(unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:n,function(x) 2*tls[i] - 2*op2[[i]][[x]]$value)))),rep(tls,each=n)),
                       "estimatable"=unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:n,function(x){ 
                                                 if(sum(is.na(hess.fun(op2[[i]][[x]]$hessian)))==tls[i]){
                                                   return(rep(FALSE,tls[i]))
                                                 }else{
                                                   return(rep(TRUE,tls[i]))
                                                 }})))))
  
  save(df.mle,file="model.sim.RData")
  save(df.mle,op,file="model.sim.big.RData")
}