# Here I'll run through how I prepare my R scripts to run on the command line (either locally or on super computer)

## Get age-structure abundance data. 
For LC samples, we estimated the age-structure in the model. For Mannis Br and Winding stair, we have Lengths and widths. 
100 mm or less = YOY
101m - 170mm = juvenile; 1-2 year; split this number in half and assign to age 1 and age 2
171mm or more = adult; age 3 

## R scripts

First I need to the source pop AF and the 3way function sourced in. Below is my example from LC 23 years post stocking. 

```
setwd("/pickett_shared/projects/brooktrout/LC_Msats/R_scripts")
library(parallel) # this tells the super computer to use all the cores I tell it to, without waiting for one simulation to finish. It makes these simulations faster
## Simulations of LH model to compare observed and expected ancestry proprotions

#23 years post stocking

## move packages to directory on sphinx and change pathway here
source("/pickett_shared/projects/brooktrout/LC_Msats/R_scripts/BT_LifeHistory.R")

source ("/pickett_shared/projects/brooktrout/LC_Msats/R_scripts/threeway2.R")

#bring in data
CC.AF<-readRDS ("/pickett_shared/projects/brooktrout/LC_Msats/R_scripts/CC_AF.RData")

GC.AF<- readRDS ("/pickett_shared/projects/brooktrout/LC_Msats/R_scripts/GC_AF.RData")

IC.AF<- readRDS ("/pickett_shared/projects/brooktrout/LC_Msats/R_scripts/IC_AF.RData")

Pf<- read.table("/pickett_shared/projects/brooktrout/LC_Msats/R_scripts/Pf.txt")

#need to make diploid fish of each age class from each source for input into fake LC

#replicates
reps<- 1000
years<-23
Iems<- numeric()
Pems<- numeric()
store_data <- data.frame(Reps = seq(1:reps),Iems =NA, Pems = NA)
write.table(store_data[1,][-1,], file="../Outputs/LHsim1000_23_centaur_out.txt", append = F)

All_sims_func<-function(b) {
  
#Cosby creek: 111 total fish input
#by age class
cc0<- make.dips(CC.AF, 50)
cc1<- make.dips(CC.AF, 25)
cc2<- make.dips(CC.AF,20)
cc3<- make.dips(CC.AF, 16)

#GB: 106 fish
#by agne class
gc0<- make.dips(GC.AF, 50)
gc1<- make.dips(GC.AF, 25)
gc2<- make.dips(GC.AF, 20)
gc3<- make.dips(GC.AF, 106-50-25-20)

#IC: 103
#by age class

ic0<-make.dips (IC.AF, 50)
ic1<-make.dips (IC.AF, 25)
ic2<-make.dips (IC.AF, 20)
ic3<-make.dips (IC.AF, 8)

#fake leconte
lc0<- c(cc0, gc0, ic0)
lc1<- c(cc1, gc1, ic1)
lc2<- c(cc2, gc2, ic2)
lc3<- c(cc3, gc3, ic3)

#use fake leconte population as input for simulation
#used default survival, recruit, amax, ymax


LHrun<- lifeHistory1(lc0, lc1, lc2, lc3, years=23)

#this results in fake leconte population with different age classes
#how many of each age class?

#now take a fake sample of 60 fish randomly across age class

xx<- unlist (LHrun, recursive= FALSE)
length (xx)

#but first make matrix instead of list bc that is what we want for 3way

lc.f<- matrix(unlist(xx), nrow=length(xx), byrow=TRUE)

#now sample

lc.f.sam<- lc.f[sample(nrow(lc.f), size=60, replace=FALSE),]

#convert to structure format
allele1<- lc.f.sam[, seq(from=1, to=ncol(lc.f.sam), by=2)] #odd columns

allele2<- lc.f.sam[, seq(from=2, to=ncol(lc.f.sam), by=2)]
#even columns

#interweave allele 1 and allele2

Genos<-rbind(allele1[1,], allele2[1,])
for(i in 2:nrow(allele1)) {
  Genos<- rbind(Genos, allele1[i,], allele2[i,])
}

#estimate ancestry of fake lc sample fish
sim3w<-threeway(Genos, Pf)
head(sim3w)
#now calculate evenness from ancestry

Pm<- colMeans(sim3w[,7:9]) #average representation of three sources throughout our sample 

#population evenness
PE.20<-(1/sum(Pm^2)-1)/(3-1)

#individual evenness
Ie.20<- (1/rowSums(sim3w[,7:9]^2)-1)/(3-1)
length((Ie.20))

#now want means
Iem<- mean(Ie.20)
#print(Iem)
store_data$Iems[b] <- Iem
store_data$Pems[b] <-PE.20 
#Iems[b]<-Iem
#Pems[b]<-PE.20
#print(PE.20)
#print(store_data[1,])

write.table(store_data[b,], file="../Outputs/LHsim1000_23_centaur_out.txt", append= T, col.names = F)
print(paste("b:", b, ' / ', reps),
      quote = FALSE)


return(b)
}

test <- mclapply(X=1:reps, FUN =All_sims_func, mc.cores =  25)
#write.table(test, file="../Outputs/LHsim100_23_test2_out.txt", append=TRUE)
```

make sure to save the updated HIest package and load in the correct one for running simulations with only 2 sources. 
make sure to change the years, sample size, and object names to fit the restoration site you are simulating
