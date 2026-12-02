Time <- 16
states <- c("N","B1","LB","L_B","LB_","L_B_","S")

age.range <- 1:7

replen <- 4*length(age.range)+2
df.models <- data.frame("model.code"=1,
                        "phi.state"=rep(c("c","d",rep("c",length(age.range)),rep("1",length(age.range)),rep("2",length(age.range)),rep("12",length(age.range))),4), # repeat four times for all parameters to be state dependent one at a time
                        "phi.age"=rep(c("c","0",rep(age.range,4)),4),
                        "delta"=c(rep("c",1*replen),rep("d",1*replen),rep("c",2*replen)),
                        "kappa"=c(rep("c",2*replen),rep("d",1*replen),rep("c",1*replen)),
                        "gamma"=c(rep("c",3*replen),rep("d",1*replen)),
                        "p"=c(rep("c",4*replen))) # p cannot be state dependent (it already is)
# replen <- 3*length(age.range)+2
# df.models <- data.frame("model.code"=1,
#                         "phi.state"=rep(c("c","d",rep("1",length(age.range)),rep("2",length(age.range)),rep("12",length(age.range))),4), # repeat four times for all parameters to be state dependent one at a time
#                         "phi.age"=rep(c("c","0",rep(age.range,3)),4),
#                         "delta"=c(rep("c",1*replen),rep("d",1*replen),rep("c",2*replen)),
#                         "kappa"=c(rep("c",2*replen),rep("d",1*replen),rep("c",1*replen)),
#                         "gamma"=c(rep("c",3*replen),rep("d",1*replen)),
#                         "p"=c(rep("c",4*replen))) # p cannot be state dependent (it already is)
# replen <- 3*length(0:7)+1
# df.models <- data.frame("model.code"=1,
#                         "phi.state"=rep(c("c",rep("1",length(0:7)),rep("2",length(0:7)),rep("12",length(0:7))),4), # repeat four times for all parameters to be state dependent one at a time
#                         "phi.age"=rep(c("c",rep(0:7,3)),4),
#                         "delta"=c(rep("c",1*replen),rep("d",1*replen),rep("c",2*replen)),
#                         "kappa"=c(rep("c",2*replen),rep("d",1*replen),rep("c",1*replen)),
#                         "gamma"=c(rep("c",3*replen),rep("d",1*replen)),
#                         "p"=c(rep("c",4*replen))) # p cannot be state dependent (it already is)
df.models$model.code <- 1:nrow(df.models)

save(df.models,file="df.models.RData")