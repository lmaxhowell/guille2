rho.trans <- function(rho.input){
  rho <- array(0,dim=c(Time-1,Time,length(states)))
  # rho[,1,] <- 0 # sets as default anyway # age 0
  rho[,2:3,] <- rho.input[1] # age one and two
  rho[,4,] <- rho.input[2] # age 3
  rho[,5:Time,] <- rho.input[3] # age 4+
  return(rho)
}

phi.trans <- function(phi.input,age.split,sd){
  # phi input is vector of parameters to be distributed
  # age.split is the age at which the two age classes should be split if there are two age classes
  # sd is a vector to decide if there should be age dependence in N or B1 or both
  # it should be either 1,2,or 1:2 to correspond with this
  if(age.split==0){ # only state dependence
    if(length(phi.input)!=length(states)){
      print(paste("input length:",length(phi.input)))
      print(paste("correct length:",length(states)))
      stop("wrong number of parameters for phi")
    }
    phi <- untrans(phi.input,list(1:Time),list(1:(Time-1)),as.list(1:length(states)))
  }else if(age.split>0){ # state and age dependence
    if(length(sd)==1){
      if(length(phi.input)!=(length(states)+1)){
        print(paste("input length:",length(phi.input)))
        print(paste("correct length:",(length(states)+1)))
        stop("wrong number of parameters for phi")
      }
      if(sd==1){
        phi.vec <- unlist(lapply(1:length(phi.input),function(x) if(x %in% 1:2){phi.input[x]}else{ rep(phi.input[x],2)}))
      }
      else if(sd==2){
        phi.vec <- unlist(lapply(1:length(phi.input),function(x) if(x %in% 2:3){phi.input[x]}else{ rep(phi.input[x],2)}))
        # print(phi.vec)
      }
    }else if(length(sd)==2){
      if(length(phi.input)!=(length(states)+2)){
        print(paste("input length:",length(phi.input)))
        print(paste("correct length:",(length(states)+2)))
        stop("wrong number of parameters for phi")
      }
      phi.vec <- unlist(lapply(1:length(phi.input),function(x) if(x %in% 1:4){
        phi.input[x]
      }else{ 
        rep(phi.input[x],2)
      }
      ))
    }
    phi <- untrans(phi.vec,list(1:age.split,(age.split+1):Time),list(1:(Time-1)),as.list(1:length(states)))
  }
  return(phi)
}

model.retrieve.phi <- function(num.s,num.a,theta){
  if(num.s=="c" && num.a=="c"){
    phi <- untrans(logistic(theta[1]),list(1:Time),list(1:(Time-1)),list(1:length(states)))
    theta.cut <- 1
  }else if(num.s=="c" && num.a %in% as.character(0:(Time-1))){
    phi <- untrans(logistic(theta[1:2]),list(1:as.numeric(num.a),(as.numeric(num.a)+1):Time),list(1:(Time-1)),list(1:length(states)))
    theta.cut <- 2
  }else if(num.s!="c" && num.a %in% as.character(0:(Time-1))){
    age.split <- as.numeric(num.a)
    sd <- NA
    if(age.split==0){
      theta.cut <- length(states)
    }else{
      sd <- as.numeric(strsplit(num.s,"")[[1]]) # so if num.s is 1 or 2 is returns that vector, and if it is 12 is becomes c(1,2)
      theta.cut <- length(states) + length(sd)
    }
    
    phi <- phi.trans(logistic(theta[1:theta.cut]),age.split,sd)
    
  }
  return(list("phi"=phi,"theta.cut"=theta.cut))
}

model.retrieve.other <- function(num,removal.factor){
  # num is the code for a given parameter
  # removal.factor is whether theres restrictions on state dependence for that parameter
  if(num %in% c("c")){
    struc <- list("age"=list(1:Time),"time"=list(1:(Time-1)),"state"=list(1:length(states)))
    len <- 1
  }else if(num %in% c("d")){
    struc <- list("age"=list(1:Time),"time"=list(1:(Time-1)),"state"=as.list(1:length(states)))
    len <- length(states)-removal.factor
    # }else if(is.numeric(num)){
    #   struc <- list(1:num,(num+1):Time)
    #   len <- length(2)
  }
  return(list("struc"=struc,"len"=len))
}

ll.m <- function(theta,mv,i){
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
  
  ll <- sl(phi,psi,p,mv)
  return(ll)
}

theta.length <- function(i){
  if(df.models$phi.state[i]=="c" && df.models$phi.age[i]=="c"){
    theta.phi.len <- 1
  }else if(df.models$phi.state[i]=="c" && df.models$phi.age[i]!="c"){
    theta.phi.len <- 2
  }else if(df.models$phi.age[i]=="0"){
    theta.phi.len <- length(states)
  }else{
    theta.phi.len <- length(states)+length(strsplit(df.models$phi.state[i],"")[[1]])
  }
  if(sum(df.models[i,4:7]=="c")==4){
    theta.other.len <- 4 # four constant parameters
  }else if(sum(df.models[i,4:7]=="c")==3){
    wr <- which(df.models[i,4:7]=="d") # which one is state dependant?
    removal.factor <- c(1,2,1)[wr] # delta=1,kapp=2,gamma=1
    theta.other.len <- length(states) - removal.factor + 3 # three constant parameters and one state dependent
  }
  len <- theta.phi.len + theta.other.len + 3 # plus three for rho
  return(len)
}

save(rho.trans,phi.trans,model.retrieve.phi,model.retrieve.other,ll.m,theta.length,file="real.data.funcs.RData")