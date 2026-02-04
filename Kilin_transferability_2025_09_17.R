# Simulation example for Ki-lin, assessing transferability or fundamental niche accuracy
library(raster)
library(terra)
library(maps)
library(adehabitatHS)
library(geosphere)
library(dplyr)

env = rast("~/Desktop/Projects/SDM1/ClimateData/CHELSA/CHELSA_bio1_1981-2010_V.2.1.tif")
cloudcover = rast("~/Desktop/Projects/SDM1/ClimateData/CloudCover/MODCF_meanannual.tif")
china <- vect(x = "~/Desktop/hypervolume_SDM/china/CHN_adm0.shp")
china_province = vect(x = "~/Desktop/hypervolume_SDM/ChinaProvince/ChinaProvince.shp")
xizang = subset(china_province, china_province$Name == "西藏")
heilongjiang = subset(china_province, china_province$Name == "黑龙江")

# xizang
cloudcover_xizang = terra::mask(cloudcover,xizang)
cloudcover_xizang = crop(cloudcover_xizang,extent(c(78,100,26,37)))
env_xizang = terra::mask(env,xizang)
env_xizang = crop(env_xizang,extent(c(78,100,26,37)))

env_xizang_5km = focal(env_xizang,w=matrix(1, 19, 19), mean,na.rm=T)
env_xizang_5km = mask(env_xizang_5km,mask = cloudcover_xizang)
names(env_xizang_5km)[1] <- "temp"


env_xizang_5km$x = crds(env_xizang_5km,na.rm=F)[,'x']
env_xizang_5km$y = crds(env_xizang_5km,na.rm=F)[,'y']

env_xizang_5km$cloud.cover = values(cloudcover_xizang)
env_xizang_5km$cloud.cover = env_xizang_5km$cloud.cover/as.numeric(global(env_xizang_5km$cloud.cover,function(x) sum(x,na.rm=T)))


kilin.mean = 0
kilin.sd = 2
a = -1/(2*(kilin.sd)^2)
b = -kilin.mean*2*a
kilin_suitability = app(env_xizang_5km,fun=function(x) exp(a*x[1]^2+b*x[1]))
kilin_suitability = kilin_suitability/as.numeric(global(kilin_suitability,function(x) sum(x,na.rm=T)))


kilin_suitability_dispersal = kilin_suitability*(env_xizang_5km$cloud.cover)^10
kilin_suitability_dispersal = kilin_suitability_dispersal/as.numeric(global(kilin_suitability_dispersal,function(x) sum(x,na.rm=T)))
plot(kilin_suitability)
plot(kilin_suitability_dispersal)
kilin_suitability_values = values(kilin_suitability)

kilin_coordinates = cbind(suitability = kilin_suitability_values,crds(kilin_suitability,na.rm=F))
colnames(kilin_coordinates)[1] <- "suitability"
kilin_coordinates = kilin_coordinates[!is.na(kilin_coordinates[,"suitability"]),]

kilin_suitability_dispersal_values = values(kilin_suitability_dispersal)
kilin_coordinates_dispersal = cbind(suitability = kilin_suitability_dispersal_values,crds(kilin_suitability,na.rm=F))
colnames(kilin_coordinates_dispersal)[1] <- "suitability"
kilin_coordinates_dispersal = kilin_coordinates_dispersal[!is.na(kilin_coordinates_dispersal[,"suitability"]),]


n.pres = 250
n.abs = 10000
set.seed(1)
kilin.sample = sample(1:nrow(kilin_coordinates),size=n.pres*2,prob = kilin_coordinates[,"suitability"]/sum(kilin_coordinates[,"suitability"]),replace = T)
kilin.dispersal.sample = sample(1:nrow(kilin_coordinates),size=n.pres*2,prob = kilin_coordinates_dispersal[,"suitability"]/sum(kilin_coordinates_dispersal[,"suitability"]),replace = T)

# heilongjiang
cloudcover_heilongjiang = terra::mask(cloudcover,heilongjiang)
cloudcover_heilongjiang = crop(cloudcover_heilongjiang,extent(c(121,136,43,54)))
env_heilongjiang = terra::mask(env,heilongjiang)
env_heilongjiang = crop(env_heilongjiang,extent(c(121,136,43,54)))

env_heilongjiang_5km = focal(env_heilongjiang,w=matrix(1, 19, 19), mean,na.rm=T)
env_heilongjiang_5km = mask(env_heilongjiang_5km,mask = cloudcover_heilongjiang)
names(env_heilongjiang_5km)[1] <- "temp"

env_heilongjiang_5km$x = crds(env_heilongjiang_5km,na.rm=F)[,'x']
env_heilongjiang_5km$y = crds(env_heilongjiang_5km,na.rm=F)[,'y']

env_heilongjiang_5km$cloud.cover = values(cloudcover_heilongjiang)
env_heilongjiang_5km$cloud.cover = env_heilongjiang_5km$cloud.cover/as.numeric(global(env_heilongjiang_5km$cloud.cover,function(x) sum(x,na.rm=T)))


kilin_suitability_heilongjiang = app(env_heilongjiang_5km,fun=function(x) exp(a*x[1]^2+b*x[1]))
kilin_suitability_heilongjiang = kilin_suitability_heilongjiang/as.numeric(global(kilin_suitability_heilongjiang,function(x) sum(x,na.rm=T)))

kilin_suitability_dispersal_heilongjiang = kilin_suitability_heilongjiang*(env_heilongjiang_5km$cloud.cover)^10
kilin_suitability_dispersal_heilongjiang = kilin_suitability_dispersal_heilongjiang/as.numeric(global(kilin_suitability_dispersal_heilongjiang,function(x) sum(x,na.rm=T)))
plot(kilin_suitability_heilongjiang)
plot(kilin_suitability_dispersal_heilongjiang)
kilin_suitability_heilongjiang_values = values(kilin_suitability_heilongjiang)

kilin_coordinates_heilongjiang = cbind(suitability = kilin_suitability_heilongjiang_values,crds(kilin_suitability_heilongjiang,na.rm=F))
colnames(kilin_coordinates_heilongjiang)[1] <- "suitability"
kilin_coordinates_heilongjiang = kilin_coordinates_heilongjiang[!is.na(kilin_coordinates_heilongjiang[,"suitability"]),]

kilin_suitability_dispersal_heilongjiang_values = values(kilin_suitability_dispersal_heilongjiang)
kilin_coordinates_dispersal_heilongjiang = cbind(suitability = kilin_suitability_dispersal_heilongjiang_values,crds(kilin_suitability_heilongjiang,na.rm=F))
colnames(kilin_coordinates_dispersal_heilongjiang)[1] <- "suitability"
kilin_coordinates_dispersal_heilongjiang = kilin_coordinates_dispersal_heilongjiang[!is.na(kilin_coordinates_dispersal_heilongjiang[,"suitability"]),]

n.pres = 250
n.abs = 10000
set.seed(123)
kilin.sample.heilongjiang = sample(1:nrow(kilin_coordinates_heilongjiang),size=n.pres*2,prob = kilin_coordinates_heilongjiang[,"suitability"]/sum(kilin_coordinates_heilongjiang[,"suitability"]),replace = T)
kilin.dispersal.sample.heilongjiang = sample(1:nrow(kilin_coordinates_heilongjiang),size=n.pres*2,prob = kilin_coordinates_dispersal_heilongjiang[,"suitability"]/sum(kilin_coordinates_dispersal_heilongjiang[,"suitability"]),replace = T)


# plot the distribution of kilin
pdf("kilin_distribution_2025_09_18.pdf",width=6,height = 6)
par(mar=c(1,1,3,1))
plot(env_xizang_5km[[1]],col = topo.colors(20),axes=F,box=F,plg = list(x = "bottom", title = "",size = c(0.5,1.5),tic ="out"))
points(kilin_coordinates[kilin.sample[1:200],2:3],pch=16)
points(kilin_coordinates[kilin.dispersal.sample[1:200],2:3],pch=16,col=2)
dev.off()

pdf("kilin_distribution_heilongjiang_2025_09_18.pdf",width=6,height = 6)
par(mar=c(1,1,3,1))
plot(env_heilongjiang_5km[[1]],col = topo.colors(20),axes=F,box=F,plg = list(x = "bottom", title = "",size = c(0.6,1.8),tic ="out"))
points(kilin_coordinates_heilongjiang[kilin.sample.heilongjiang[1:100],2:3],pch=16)
points(kilin_coordinates_heilongjiang[kilin.dispersal.sample.heilongjiang[1:100],2:3],pch=16,col=2)
dev.off()

hist(extract(env_heilongjiang_5km[[1]],kilin_coordinates_heilongjiang[kilin.sample.heilongjiang,2:3]) %>% unlist,xlim=c(-16,10),ylim = c(0,1),probability=T)
lines(density(extract(env_heilongjiang_5km[[1]],kilin_coordinates_heilongjiang[kilin.sample.heilongjiang,2:3])%>% unlist))

lines(density(extract(env_heilongjiang_5km[[1]],kilin_coordinates_heilongjiang[kilin.dispersal.sample.heilongjiang,2:3])%>% unlist),col=2)

summary(extract(env_xizang_5km[[1]],kilin_coordinates[kilin.sample,2:3])%>% unlist)
summary(extract(env_xizang_5km[[1]],kilin_coordinates[kilin.dispersal.sample,2:3])%>% unlist)


hist(values(env_xizang_5km[[1]]),freq = F,ylim=c(0,0.3),breaks=100)
hist(values(env_heilongjiang_5km[[1]]),add=T,col=2,freq = F)

## training data and testing data for xizang
pres = cbind(occ=1,
             temp=extract(env_xizang_5km[[1]],kilin_coordinates[kilin.sample,2:3]),
             kilin_coordinates[kilin.sample,2:3])

pres_dispersal = cbind(occ=1,
                       temp=extract(env_xizang_5km[[1]],kilin_coordinates[kilin.dispersal.sample,2:3]),
                       kilin_coordinates[kilin.dispersal.sample,2:3])
background.sample = sample(1:nrow(kilin_coordinates),n.abs*2,replace=T)
background = cbind(occ=0, 
                   temp=extract(env_xizang_5km[[1]],kilin_coordinates[background.sample,2:3]),
                   kilin_coordinates[background.sample,2:3])
training = as.data.frame(rbind(pres[1:n.pres,],background[1:n.abs,]))
training$occ = as.integer(training$occ)
training_dispersal = as.data.frame(rbind(pres_dispersal[1:n.pres,],background[1:n.abs,]))
training_dispersal$occ = as.integer(training_dispersal$occ)

testing = as.data.frame(rbind(pres[-c(1:n.pres),],background[-c(1:n.abs),]))
testing_dispersal = as.data.frame(rbind(pres_dispersal[-c(1:n.pres),],background[-c(1:n.abs),]))

temp_range = terra::minmax(env_xizang_5km[[1]])
temp_range = c(-20,8)
predict_data = data.frame(temp = seq(from = temp_range[1],to = temp_range[2],length.out=100))

## training data and testing data for heilongjiang
pres_heilongjiang = cbind(occ=1,
             temp=extract(env_heilongjiang_5km[[1]],kilin_coordinates_heilongjiang[kilin.sample.heilongjiang,2:3]),
             kilin_coordinates_heilongjiang[kilin.sample.heilongjiang,2:3])

pres_dispersal_heilongjiang = cbind(occ=1,
                       temp=extract(env_heilongjiang_5km[[1]],kilin_coordinates_heilongjiang[kilin.dispersal.sample.heilongjiang,2:3]),
                       kilin_coordinates_heilongjiang[kilin.dispersal.sample.heilongjiang,2:3])

background.sample.heilongjiang = sample(1:nrow(kilin_coordinates_heilongjiang),n.abs*2,replace=T)
background.heilongjiang = cbind(occ=0, 
                   temp=extract(env_heilongjiang_5km[[1]],kilin_coordinates_heilongjiang[background.sample.heilongjiang,2:3]),
                   kilin_coordinates_heilongjiang[background.sample.heilongjiang,2:3])

testing_heilongjiang = as.data.frame(rbind(pres_heilongjiang[-c(1:n.pres),],background.heilongjiang[-c(1:n.abs),]))
testing_dispersal_heilongjiang = as.data.frame(rbind(pres_dispersal_heilongjiang[-c(1:n.pres),],background.heilongjiang[-c(1:n.abs),]))


##################################

###### MaxEnt ######
## Fit MaxEnt with GLM
### Fit models with Xizang data ###
temp_range = terra::minmax(env_xizang_5km[[1]])
temp_range = c(-20,8)
predict_data = data.frame(temp = seq(from = temp_range[1],to = temp_range[2],length.out=100))


training$weight = 1e-6
training_dispersal$weight = 1e-6

# number of non-NA cells
nc = sum(!is.na(values(env_xizang_5km[[1]])))
#nc = cellStats(!is.na(env_xizang_5km), sum)
training$weight[training$occ == 0] = nc / sum(training$occ == 0)
training_dispersal$weight[training_dispersal$occ == 0] = nc / sum(training_dispersal$occ == 0)
best.var = "temp"
## Set up models
formulas = paste(
  "occ/weight ~",
  paste0(best.var, collapse = '+'),'+',
  paste0('I(', best.var, '^2)', collapse = '+')
)

mods = glm(
  as.formula(formulas),
  family = poisson(link = log),
  #family = binomial(),
  data = training,
  weights = weight)
mods = step(mods)
glm_response = predict(mods,predict_data,type='response')
glm_response = glm_response/sum(glm_response)

mods_dispersal = glm(
  as.formula(formulas),
  family = poisson(link = log),
  data = training_dispersal,
  weights = weight)
mods_dispersal = step(mods_dispersal)
glm_dispersal_response = predict(mods_dispersal,predict_data,type='response')
glm_dispersal_response = glm_dispersal_response/sum(glm_dispersal_response)

testing_dispersal$MaxEnt.est = predict(mods_dispersal,data.frame(temp=testing_dispersal[,"temp"]),type='response')
auc_xizang_dispersal = ModelMetrics::auc(testing_dispersal$occ,testing_dispersal$MaxEnt.est)

testing$MaxEnt.est = predict(mods,data.frame(temp=testing[,"temp"]),type='response')
auc_xizang = ModelMetrics::auc(testing$occ,testing$MaxEnt.est)

## project prediction to heilongjiang ##
predict_data_heilongjiang = data.frame(values(env_heilongjiang_5km[[1]], na.rm=T))

glm_dispersal_heilongjiang = predict(mods_dispersal,predict_data_heilongjiang,type = 'response')
glm_dispersal_heilongjiang = glm_dispersal_heilongjiang/sum(glm_dispersal_heilongjiang)

testing_dispersal_heilongjiang$suit = predict(mods_dispersal,testing_dispersal_heilongjiang,type = 'response')
auc_heilongjiang_dispersal = ModelMetrics::auc(testing_dispersal_heilongjiang$occ,testing_dispersal_heilongjiang$suit)

glm_heilongjiang = predict(mods,predict_data_heilongjiang,type = 'response')
glm_heilongjiang = glm_heilongjiang/sum(glm_heilongjiang)

testing_heilongjiang$suit = predict(mods,testing_heilongjiang,type = 'response')
auc_heilongjiang = ModelMetrics::auc(testing_heilongjiang$occ,testing_heilongjiang$suit)

n.sim = 1000
set.seed(123)
auc_heilongjiang_dispersal_sim = NULL
auc_heilongjiang_sim = NULL
for (i in 1:n.sim) {
  print(i)
  pres_heilongjiang_dispersal_sim = cbind.data.frame(suit = sample(glm_dispersal_heilongjiang,size = n.pres,prob = glm_dispersal_heilongjiang,replace = T),occ = 1)
  pres_heilongjiang_sim = cbind.data.frame(suit = sample(glm_heilongjiang,size = n.pres,prob = glm_heilongjiang,replace = T),occ = 1)
  
  abs_heilongjiang_dispersal_sim = cbind.data.frame(suit = sample(glm_dispersal_heilongjiang,size = n.abs,replace = T),occ = 0)
  abs_heilongjiang_sim = cbind.data.frame(suit = sample(glm_heilongjiang,size = n.abs,replace = T),occ = 0)
  
  testing_dispersal_heilongjiang_sim = rbind(pres_heilongjiang_dispersal_sim,abs_heilongjiang_dispersal_sim)
  auc_heilongjiang_dispersal_sim[i] = ModelMetrics::auc(testing_dispersal_heilongjiang_sim$occ,testing_dispersal_heilongjiang_sim$suit)
  
  testing_heilongjiang_sim = rbind(pres_heilongjiang_sim,abs_heilongjiang_sim)
  auc_heilongjiang_sim[i] = ModelMetrics::auc(testing_heilongjiang_sim$occ,testing_heilongjiang_sim$suit)
}

pdf("kilin_simulated_auc_dispersal_heilongjiang_2025_09_18.pdf",height = 4,width = 4)
hist(auc_heilongjiang_dispersal_sim,breaks=25,xlim = c(range(auc_heilongjiang_dispersal_sim,0.75)),main = "",xlab = "", ylab="",freq=T)
abline(v=median(auc_heilongjiang_dispersal_sim), col = "grey", lwd = 2,lty="dashed")
abline(v = auc_heilongjiang_dispersal,col = 2,lwd = 2)
dev.off()

pdf("kilin_simulated_auc_heilongjiang_2025_09_18.pdf",height = 4,width = 4)
hist(auc_heilongjiang_sim,breaks=25,xlim = c(range(auc_heilongjiang_sim,0.75)),main = "",xlab = "", ylab="",freq=T)
abline(v=median(auc_heilongjiang_sim), col = "grey", lwd = 2,lty="dashed")
abline(v = auc_heilongjiang,col = 2,lwd = 2)
dev.off()

## Kolmogorov–Smirnov test for predicted occurrence ##
sample_index = sample(1:length(glm_dispersal_heilongjiang),size = 250,prob = glm_dispersal_heilongjiang,replace = T)
temp_heilongjiang_dispersal_sim = predict_data_heilongjiang[sample_index,]
ks.test(temp_heilongjiang_dispersal_sim,testing_dispersal_heilongjiang[1:n.pres,"temp"])
dpdf("kilin_simulated_kstest_dispersal_heilongjiang_2025_09_18.pdf",height = 4,width = 4)
plot(density(temp_heilongjiang_dispersal_sim),ylim=c(0,0.4),ylab="",xlab="",axes=F,main="",lwd=2,lty="dashed",col="steelblue1")
axis(1);axis(2)
lines(density(testing_dispersal_heilongjiang[1:n.pres,"temp"]),col="steelblue1",lwd=2)
dev.off()

sample_index = sample(1:length(glm_heilongjiang),size = 250,prob = glm_heilongjiang,replace = T)
temp_heilongjiang_sim = predict_data_heilongjiang[sample_index,]
ks.test(temp_heilongjiang_sim,testing_heilongjiang[1:n.pres,"temp"])
pdf("kilin_simulated_kstest_heilongjiang_2025_09_18.pdf",height = 4,width = 4)
plot(density(temp_heilongjiang_sim),ylim=c(0,0.4),ylab="",xlab="",axes=F,main="",lwd=2,lty="dashed",col="steelblue1")
axis(1);axis(2)
lines(density(testing_heilongjiang[1:n.pres,"temp"]),col="steelblue1",lwd=2)
legend("topleft",c("",""),lwd=2,col="steelblue1",lty=c("solid","dashed"),bty="n")
dev.off()

# true niche, environmental availability of xizang and heilobngjiang
temp_xizang = density(values(env_xizang_5km$temp,na.rm=T))
temp_heilongjiang = density(values(env_heilongjiang_5km$temp,na.rm=T))
kilin_niche = dnorm(temp_xizang$x,mean=kilin.mean,sd=kilin.sd)
kilin_glm = predict(mods,data=data.frame(temp = temp_xizang$x),type='response')
#kilin_niche = kilin_niche/sum(kilin_niche)

plot(temp_xizang,ylim=c(0,max(temp_xizang$y,temp_heilongjiang$y)))
lines(temp_heilongjiang,ylim=c(0,max(temp_xizang$y,temp_heilongjiang$y)),col="grey")
lines(kilin_niche~temp_xizang$x,type ='l',col=2)

par(mfrow=c(2,2),mar=c(2,2,2,4))
plot(kilin_niche~predict_data[,"temp"],col=1,type ='l')
