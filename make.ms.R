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
  
  set.seed(846541147)
  seeds <- sample(1:.Machine$integer.max,10)
  cores <- 89
  
  model.check <- data.frame("model.code"=1:nrow(df.models),
                            "ll0"=sapply(1:nrow(df.models),function(i)ll.m(logit(runif(theta.length(i),0.1,0.9)),mv,i)))
  
  if(sum(is.infinite(model.check$ll0))>0){
    print(which(is.infinite(model.check$ll0)))
  }else{
    print("model check passed")
  }
  
  op <- mclapply(1:nrow(df.models),function(i){
    lapply(seeds,function(x){
      set.seed(x)
      starter <- logit(runif(tls[i]))
      opp <- optim(starter,
                   ll.m,
                   mv=mv,
                   i=i,
                   control=list(maxit=10000,fnscale=-1),
                   hessian=TRUE
                   )
      return(c(opp,list("start"=starter)))
    })
  },mc.cores=cores)
  
  save(op,file="ms.big.RData")
  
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
            lapply(1:length(seeds),function(x){
               if(length(op[[i]][[x]])<5){
                 return(dummy.op(i))
               }else{
                 return(op[[i]][[x]])
               }
            })
         })
  
  selm <- function(i){
    reps <- op2[[i]]
    vals <- sapply(1:length(seeds),function(x) reps[[x]]$value)
    cons <- sapply(1:length(seeds),function(x) reps[[x]]$convergence)
    wc <- which(cons==0)
    
    mins <- wc[which.max(vals[wc])]
    return(mins)
  }
  
  selector <- function(i){
    reps <- op2[[i]]
    mins <- selm(i)

    if(length(mins)==0){
      return(dummy.op(i))
    }else{
      return(reps[[mins]])
    }
  }
  
  sel.mins <- lapply(1:nrow(df.models),selm)
  selected <- lapply(1:nrow(df.models),selector)
  
  sel.vec <- unlist(lapply(1:nrow(df.models),function(i){ 
    unlist(lapply(1:length(seeds),function(x){
      if(x==sel.mins[i]){
        ro <- rep(TRUE,tls[i])
      }else{
        ro <- rep(FALSE,tls[i])
      }
      return(ro)
    }))
    }))
  
  aic.sel <- sapply(1:nrow(df.models),function(x) 2*tls[x] - 2*selected[[x]]$value)
  con.sel <- sapply(1:nrow(df.models),function(x) selected[[x]]$convergence)
  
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
  
  hess.fun <- function(hessian){
    if((det(-hessian)<0.001) | (sum(is.na(hessian))>0)){
      return(rep(NA,dim(hessian)[1]))
    }else{
      return(diag(solve(-hessian)))
    }
  }
  
  df.mle <- data.frame("par"=unlist(par.names),
                       "mle"=unlist(lapply(1:nrow(df.models),function(i) logistic(selected[[i]]$par))),
                       "aic"=rep(aic.sel,tls),
                       "value"=rep(sapply(1:nrow(df.models),function(x) selected[[x]]$value),tls),
                       "var"=unlist(lapply(1:nrow(df.models),function(i) hess.fun(selected[[i]]$hessian))),
                       "convergence"=rep(unlist(lapply(1:nrow(df.models),function(i) selected[[i]]$convergence)),tls),
                       "model.code"=rep(df.models$model.code,tls))
  
  df.full <- data.frame("par"=unlist(sapply(par.names,rep,length(seeds))),
                        "mle"=unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:length(seeds),function(x) logistic(op2[[i]][[x]]$par))))),
                        "aic"=rep(unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:length(seeds),function(x) 2*tls[i] - 2*op2[[i]][[x]]$value)))),rep(tls,each=length(seeds))),
                        "value"=rep(unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:length(seeds),function(x) op2[[i]][[x]]$value)))),rep(tls,each=length(seeds))),
                        "var"=unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:length(seeds),function(x) hess.fun(op2[[i]][[x]]$hessian))))),
                        "convergence"=rep(unlist(lapply(1:nrow(df.models),function(i) unlist(lapply(1:length(seeds),function(x) op2[[i]][[x]]$convergence)))),rep(tls,each=length(seeds))),
                        "model.code"=rep(df.models$model.code,tls*length(seeds)),
                        "rep"=unlist(lapply(1:nrow(df.models),function(i)rep(1:length(seeds),each=tls[i]))),
                        "selected"=sel.vec)
  
  df.aic <- data.frame("model.code"=1:nrow(df.models),
                       "aic"=aic.sel,
                       "convergence"=con.sel)
  
  save(df.mle,df.full,df.aic,df.models,file="ms.RData")
  save(df.mle,df.full,df.aic,df.models,op,file="ms.big.RData")
}