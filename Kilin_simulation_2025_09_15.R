# Simulation example for Ki-lin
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

cloudcover = terra::mask(cloudcover,xizang)
cloudcover = crop(cloudcover,extent(c(78,100,26,37)))


env_xizang = terra::mask(env,xizang)
env_xizang = crop(env_xizang,extent(c(78,100,26,37)))

env_xizang_5km = focal(env_xizang,w=matrix(1, 19, 19), mean,na.rm=T)
env_xizang_5km = mask(env_xizang_5km,mask = cloudcover)
names(env_xizang_5km)[1] <- "temp"


env_xizang_5km$x = crds(env_xizang_5km,na.rm=F)[,'x']
env_xizang_5km$y = crds(env_xizang_5km,na.rm=F)[,'y']

env_xizang_5km$cloud.cover = values(cloudcover)
env_xizang_5km$cloud.cover = env_xizang_5km$cloud.cover/as.numeric(global(env_xizang_5km$cloud.cover,function(x) sum(x,na.rm=T)))


#kilin.mean = -10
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

# plot the distribution of kilin
pdf("kilin_distribution_2025_09_18.pdf",width=6,height = 6)
par(mar=c(1,1,3,1))
plot(env_xizang_5km[[1]],col = topo.colors(20),axes=F,box=F,plg = list(x = "bottom", title = "",size = c(0.5,1.5),tic ="out"))
points(kilin_coordinates[kilin.sample[1:200],2:3],pch=16)
points(kilin_coordinates[kilin.dispersal.sample[1:200],2:3],pch=16,col=2)
dev.off()

hist(extract(env_xizang_5km[[1]],kilin_coordinates[kilin.sample,2:3]) %>% unlist,xlim=c(-16,10),ylim = c(0,0.3),probability=T)
lines(density(extract(env_xizang_5km[[1]],kilin_coordinates[kilin.sample,2:3])%>% unlist))

lines(density(extract(env_xizang_5km[[1]],kilin_coordinates[kilin.dispersal.sample,2:3])%>% unlist),col=2)

summary(extract(env_xizang_5km[[1]],kilin_coordinates[kilin.sample,2:3])%>% unlist)
summary(extract(env_xizang_5km[[1]],kilin_coordinates[kilin.dispersal.sample,2:3])%>% unlist)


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
## Example data ##
#install.packages("disdat")
# loading the data package 
library(disdat)
library(caret) 
library(precrec)
library(ranger)
library(mgcv)


###### Shallow RandomForest ######
# fitting shallow RF with ranger
rf_shallow = ranger(formula = occ ~ temp, 
                         data = training, 
                         num.trees = 2000, 
                         probability = TRUE, # fit a probability forest 
                         splitrule = "hellinger", max.depth = 4, # fit shallow trees
                         num.threads = 6) # number of CPU cores to run
rf_response = predict(rf_shallow, data = predict_data, type = "response", quantiles = c(0.5))$predictions[,1]
rf_response = rf_response/sum(rf_response)

rf_shallow_dispersal = ranger(formula = occ ~ temp, 
                    data = training_dispersal, 
                    num.trees = 2000, 
                    probability = TRUE, # fit a probability forest 
                    splitrule = "hellinger", max.depth = 4, # fit shallow trees
                    num.threads = 6) # number of CPU cores to run
rf_response_dispersal = predict(rf_shallow_dispersal, data = predict_data, type = "response", quantiles = c(0.5))$predictions[,1]
rf_response_dispersal = rf_response_dispersal/sum(rf_response_dispersal)
##################################

###### MaxEnt ######
## Fit MaxEnt with GLM
### Fit models ###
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
glm_response = predict(mods,predict_data,type='response')
glm_response = glm_response/sum(glm_response)

mods_dispersal = glm(
  as.formula(formulas),
  family = poisson(link = log),
  data = training_dispersal,
  weights = weight)
glm_dispersal_response = predict(mods_dispersal,predict_data,type='response')
glm_dispersal_response = glm_dispersal_response/sum(glm_dispersal_response)

# true niches
kilin_niche = dnorm(predict_data[,"temp"],mean=kilin.mean,sd=kilin.sd)
kilin_niche = kilin_niche/sum(kilin_niche)
### Mahalanobis model ###
Maha_response = dnorm(predict_data[,"temp"],mean=mean(training[training$occ==1,"temp"]),sd=sd(training[training$occ==1,"temp"]))
Maha_response = Maha_response/sum(Maha_response)
Maha_response_dispersal = dnorm(predict_data[,"temp"],mean=mean(training_dispersal[training_dispersal$occ==1,"temp"]),sd=sd(training_dispersal[training_dispersal$occ==1,"temp"]))
Maha_response_dispersal = Maha_response_dispersal/sum(Maha_response_dispersal)

### MVNH (Gaussian descriminant analysis) ###
MVNH_response = dnorm(predict_data[,"temp"],mean=mean(training[training$occ==1,"temp"]),sd=sd(training[training$occ==1,"temp"]))/dnorm(predict_data[,"temp"],mean=mean(training[training$occ==0,"temp"]),sd=sd(training[training$occ==0,"temp"]))
MVNH_response = MVNH_response/sum(MVNH_response)
MVNH_response_dispersal = dnorm(predict_data[,"temp"],mean=mean(training_dispersal[training_dispersal$occ==1,"temp"]),sd=sd(training_dispersal[training_dispersal$occ==1,"temp"]))/dnorm(predict_data[,"temp"],mean=mean(training_dispersal[training_dispersal$occ==0,"temp"]),sd=sd(training_dispersal[training_dispersal$occ==0,"temp"]))
MVNH_response_dispersal = MVNH_response_dispersal/sum(MVNH_response_dispersal)

### Kernel density estimator ###
background_response = density(training[training$occ==0,"temp"],from=temp_range[1],to=temp_range[2],n=100,bw='SJ')$y
kde_response = density(training[training$occ==1,"temp"],from=temp_range[1],to=temp_range[2],n=100,bw='SJ')$y
kde_response = kde_response/sum(kde_response)
kde_response_dispersal = density(training_dispersal[training_dispersal$occ==1,"temp"],from=temp_range[1],to=temp_range[2],n=100,bw='SJ')$y
kde_response_dispersal = kde_response_dispersal/sum(kde_response_dispersal)

### Ratio of kernel density estimator ###
kde_response_bg = kde_response/background_response
kde_response_bg = kde_response_bg/sum(kde_response_bg)
kde_response_bg_dispersal = kde_response_dispersal/background_response
kde_response_bg_dispersal = kde_response_bg_dispersal/sum(kde_response_bg_dispersal)

###########################
### no dispersal ###
background_est = density(training[training$occ==0,"temp"],from=temp_range[1],to=temp_range[2],n=100,bw='SJ')
kde_est = density(training[training$occ==1,"temp"],from=temp_range[1],to=temp_range[2],n=100,bw='SJ')
testing$kde.est = as.numeric(sapply(testing$temp,function(x){
  z = kde_est$y[sum(x>=kde_est$x)]
  return(z)
}))
testing$background.est = as.numeric(sapply(testing$temp,function(x){
  z = background_est$y[sum(x>=background_est$x)]
  return(z)
}))
testing$Maha.est = dnorm(testing[,"temp"],mean=mean(training[training$occ==1,"temp"]),sd=sd(training[training$occ==1,"temp"]))
testing$MVNH.est = dnorm(testing[,"temp"],mean=mean(training[training$occ==1,"temp"]),sd=sd(training[training$occ==1,"temp"]))/dnorm(testing[,"temp"],mean=mean(training[training$occ==0,"temp"]),sd=sd(training[training$occ==0,"temp"]))
testing$MaxEnt.est = predict(mods,data.frame(temp=testing[,"temp"]),type='response')
testing$RF.est = predict(rf_shallow, data = data.frame(temp=testing[,"temp"]), type = "response", quantiles = c(0.5))$predictions[,1]

pdf("kilin_SDM_2025_09_18.pdf",width=7,height = 7)            
par(mfrow=c(2,2),mar=c(4,2,2,2))
cols = rainbow(6)
cols[c(2,4)] = c("orange","cyan2")
plot(kilin_niche~predict_data[,"temp"],col=1,type='l',ylim=c(0,0.1),xlab="",ylab="",axes=F,lwd=2,xlim = c(-15,10))
axis(2);axis(1)
legend("topleft",c("True niche","MaxEnt","Mahalanobis","MVNH(GDA)","KDE","KDE.Ratio",'RF'),col=c(1,cols),lwd=2,bty = "n")
lines(glm_response~predict_data[,"temp"],col=cols[1],lwd=2)
lines(Maha_response~predict_data[,"temp"],col=cols[2],lwd=2)
lines(MVNH_response~predict_data[,"temp"],col=cols[3],lwd=2)
lines(kde_response~predict_data[,"temp"],col=cols[4],lwd=2)
lines(kde_response_bg~predict_data[,"temp"],col=cols[5],lwd=2)
lines(rf_response~predict_data[,"temp"],col=cols[6],lwd=2)


est.auc = c(ModelMetrics::auc(testing$occ,testing$MaxEnt.est),
            ModelMetrics::auc(testing$occ,c(testing$Maha.est)),
            ModelMetrics::auc(testing$occ,testing$MVNH.est),
            ModelMetrics::auc(testing$occ,c(testing$kde.est)),
            ModelMetrics::auc(testing$occ,c(testing$kde.est/testing$background.est)),
            ModelMetrics::auc(testing$occ,c(testing$RF.est)))
overlap = c(sum(apply(cbind(kilin_niche,glm_response), 1, min)),
            sum(apply(cbind(kilin_niche,Maha_response), 1, min)),
            sum(apply(cbind(kilin_niche,MVNH_response), 1, min)),
            sum(apply(cbind(kilin_niche,kde_response), 1, min)),
            sum(apply(cbind(kilin_niche,kde_response_bg), 1, min)),
            sum(apply(cbind(kilin_niche,rf_response), 1, min)))
plot(est.auc~overlap,col=cols,pch=16,cex=2,ylab="",xlab="",axes=F,ylim=c(0.78,0.82),xlim=c(0.75,1))
axis(2);axis(1)
cor.test(est.auc, overlap, method = "spearman")
r = cor.test(est.auc, overlap, method = "spearman")
text(col=1,x=0.95,y=0.785,bquote(italic(r) == .(format(r["estimate"], digits = 2))))
###########################

###########################
### with dispersal ###
background_est = density(training_dispersal[training_dispersal$occ==0,"temp"],from=temp_range[1],to=temp_range[2],n=1000)
kde_est = density(training_dispersal[training_dispersal$occ==1,"temp"],from=temp_range[1],to=temp_range[2],n=1000)
testing_dispersal$kde.est = as.numeric(sapply(testing_dispersal$temp,function(x){
  z = kde_est$y[sum(x>=kde_est$x)]
  return(z)
}))
testing_dispersal$background.est = as.numeric(sapply(testing_dispersal$temp,function(x){
  z = background_est$y[sum(x>=background_est$x)]
  return(z)
}))
testing_dispersal$Maha.est = dnorm(testing_dispersal[,"temp"],mean=mean(training_dispersal[training_dispersal$occ==1,"temp"]),sd=sd(training_dispersal[training_dispersal$occ==1,"temp"]))
testing_dispersal$MVNH.est = dnorm(testing_dispersal[,"temp"],mean=mean(training_dispersal[training_dispersal$occ==1,"temp"]),sd=sd(training_dispersal[training_dispersal$occ==1,"temp"]))/dnorm(testing_dispersal[,"temp"],mean=mean(training_dispersal[training_dispersal$occ==0,"temp"]),sd=sd(training_dispersal[training_dispersal$occ==0,"temp"]))
testing_dispersal$MaxEnt.est = predict(mods_dispersal,data.frame(temp=testing_dispersal[,"temp"]),type='response')
testing_dispersal$RF.est = predict(rf_shallow_dispersal, data = data.frame(temp=testing_dispersal[,"temp"]), type = "response", quantiles = c(0.5))$predictions[,1]

est.auc = c(ModelMetrics::auc(testing_dispersal$occ,testing_dispersal$MaxEnt.est),
            ModelMetrics::auc(testing_dispersal$occ,c(testing_dispersal$Maha.est)),
            ModelMetrics::auc(testing_dispersal$occ,testing_dispersal$MVNH.est),
            ModelMetrics::auc(testing_dispersal$occ,c(testing_dispersal$kde.est)),
            ModelMetrics::auc(testing_dispersal$occ,c(testing_dispersal$kde.est/testing_dispersal$background.est)),
            ModelMetrics::auc(testing_dispersal$occ,c(testing_dispersal$RF.est)))
overlap = c(sum(apply(cbind(kilin_niche,glm_dispersal_response), 1, min)),
            sum(apply(cbind(kilin_niche,Maha_response_dispersal), 1, min)),
            sum(apply(cbind(kilin_niche,MVNH_response_dispersal), 1, min)),
            sum(apply(cbind(kilin_niche,kde_response_dispersal), 1, min)),
            sum(apply(cbind(kilin_niche,kde_response_bg_dispersal), 1, min)),
            sum(apply(cbind(kilin_niche,rf_response_dispersal), 1, min)))
plot(kilin_niche~predict_data[,"temp"],col=1,type='l',ylim=c(0,0.1),xlab="",ylab="",axes=F,lwd=2,xlim=c(-15,10))
axis(2);axis(1)
lines(glm_dispersal_response~predict_data[,"temp"],col=cols[1],lwd=2)
lines(Maha_response_dispersal~predict_data[,"temp"],col=cols[2],lwd=2)
lines(MVNH_response_dispersal~predict_data[,"temp"],col=cols[3],lwd=2)
lines(kde_response_dispersal~predict_data[,"temp"],col=cols[4],lwd=2)
lines(kde_response_bg_dispersal~predict_data[,"temp"],col=cols[5],lwd=2)
lines(rf_response_dispersal~predict_data[,"temp"],col=cols[6],lwd=2)

plot(est.auc~overlap,col=cols,pch=16,ylab="",xlab="",axes=F,cex=2,ylim=c(0.8,0.85),xlim=c(0.7,1))
axis(2);axis(1)
r = cor.test(est.auc, overlap, method = "spearman")
text(col=1,x=0.95,y=0.84,bquote(italic(r) == .(format(r["estimate"], digits = 2))))

dev.off()
###########################


