l <- as.numeric(commandArgs(trailingOnly=TRUE)[1]) #needed to queue jobs on storm

if(l==1){
  library(parallel)
  cores <- 89
  load("gf.storm.RData")
  load("real.data.funcs.RData")
  load("df.models.RData")
  Time <- ncol(ch)-1
  states <- c("N","B1","LB","L_B","LB_","L_B_","S")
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
  
  tls <- sapply(1:nrow(df.models),function(i) theta.length(i))
  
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
  
  par.names <- lapply(1:nrow(df.models),function(i) par.name.fun(i) )
  
  ll.pl <- function(theta,mv,i,val,n){
    if(n>tls[i]){
      stop("n is bigger than theta")
    }
    theta.full <- append(theta,val,n-1)
    ll <- ll.m(theta.full,mv,i)
    return(ll)
  }
  
  ni.s <- list()
  for(i in 1:length(ni2[1:15])){
    ni.s[[i]] <- rep("N",length(ni2[[i]]))
  }
  
  theta <- lapply(1:nrow(df.models),function(i) logit(runif(tls[i],0.05,0.95)))
  dat <- mclapply(1:nrow(df.models),function(i) dat.sim.wrap2(theta[[i]],i,864076824),mc.cores=cores)
  
  pl.len <- 11 # 11 or 13 probably
  pl <- logit(seq(0.05,0.95,length.out=pl.len))
  nphis <- sapply(1:nrow(df.models),function(x) length(grep("phi",par.names[[x]])))
  
  # op is a list of nrow(df.models), which is a list of nphis[i], which is a list of pl.len which is a list of 5 (from optim)
  op <- mclapply(1:nrow(df.models),function(i){
                                  mv <- suff.stat(dat[[i]])
                                  opp <- lapply(1:nphis[i],function(y){
                                          theta.short <- theta[[i]][-y]
                                          oppp <- lapply(1:pl.len,function(x){
                                                    opppp <- optim(theta.short,
                                                                  ll.pl,
                                                                  mv=mv,
                                                                  i=i,
                                                                  val=pl[x],
                                                                  n=y,
                                                                  control=list(maxit=10000,fnscale=-1))
                                                    return(opppp)
                                                  })
                                          return(oppp)
                                        })
                                  return(opp)
                                },mc.cores=cores)
  save(op,file="pl.big.RData")
  
  df.pl <- lapply(1:nrow(df.models),function(i){
                                  df <- lapply(1:nphis[i],function(y){
                                          theta.short <- theta[[i]][-y]
                                          dff <- data.frame("par"=par.names[[i]][y],
                                                            "pl"=logistic(pl),
                                                            "value"=sapply(1:pl.len,function(x) op[[i]][[y]][[x]]$value),
                                                            "convergence"=sapply(1:pl.len,function(x) op[[i]][[y]][[x]]$convergence),
                                                            "model.code"=rep(i,pl.len))
                                          return(dff)
                                        })
                                  return(do.call(rbind,df))
                                })
  df.pl <- do.call(rbind,df.pl)
  
  save(df.pl,file="pl.RData")
  save(df.pl,op,file="pl.big.RData")
}