# simulate the relationship between niche/environmental availability overlap, auc, and the fundamental niche breadth
# vary niche breadth
set.seed(1)
fn_nb = seq(from = 0.1,to=10,by = 0.1)
kilin_stat_nb = NULL

for (i in 1:length(fn_nb)) {
  fn_mean = 10
  fn_sd = fn_nb[i]
  ea_mean = 10
  ea_sd = 1
  temp_value = seq(from = 0, to = 21, by = 0.01)
  
  kilin_fundamental_niche = dnorm(temp_value,mean = fn_mean, sd = fn_sd)
  kilin_fundamental_niche = kilin_fundamental_niche/sum(kilin_fundamental_niche)
  
  kilin_environmental_availability = dnorm(temp_value, mean = ea_mean, sd = ea_sd)
  kilin_environmental_availability = kilin_environmental_availability/sum(kilin_environmental_availability)
  
  
  kilin_realized_distribution = kilin_environmental_availability*kilin_fundamental_niche
  kilin_realized_distribution = kilin_realized_distribution/sum(kilin_realized_distribution)
  
  # plot(kilin_realized_distribution~temp_value, type = 'l', col = "deep sky blue")
  # lines(kilin_fundamental_niche~temp_value,type = 'l',col="maroon")
  # lines(kilin_environmental_availability~temp_value,type = 'l',col="grey")
  
  n_pres = 100000
  n_abs = 100000
  pres = cbind.data.frame(temp = sample(temp_value, size = n_pres, prob = kilin_realized_distribution, replace = T),
                          occ = 1)
  abs = cbind.data.frame(temp = sample(temp_value, size = n_pres, prob = kilin_environmental_availability, replace = T),
                         occ = 0)
  test_data = rbind(pres,abs)
  test_data$suit = dnorm(test_data$temp, mean = fn_mean, sd = fn_sd)
  
  kilin_overlap = sum(apply(cbind(kilin_realized_distribution,kilin_environmental_availability), 1, min))
  kilin_auc = ModelMetrics::auc(test_data$occ,test_data$suit)
  
  kilin_stat_nb = rbind(kilin_stat_nb,c(kilin_overlap,kilin_auc,fn_sd))
}
colnames(kilin_stat_nb) = c("overlap","auc","fn_sd")


# vary niche center
fn_nc = seq(from = 5,to=10,length.out = 100)
kilin_stat_nc = NULL

for (i in 1:length(fn_nc)) {
  fn_mean = fn_nc[i]
  fn_sd = 1
  ea_mean = 10
  ea_sd = 1
  temp_value = seq(from = 0, to = 21, by = 0.01)
  
  kilin_fundamental_niche = dnorm(temp_value,mean = fn_mean, sd = fn_sd)
  kilin_fundamental_niche = kilin_fundamental_niche/sum(kilin_fundamental_niche)
  
  kilin_environmental_availability = dnorm(temp_value, mean = ea_mean, sd = ea_sd)
  kilin_environmental_availability = kilin_environmental_availability/sum(kilin_environmental_availability)
  
  
  kilin_realized_distribution = kilin_environmental_availability*kilin_fundamental_niche
  kilin_realized_distribution = kilin_realized_distribution/sum(kilin_realized_distribution)
  
  # plot(kilin_realized_distribution~temp_value, type = 'l', col = "deep sky blue")
  # lines(kilin_fundamental_niche~temp_value,type = 'l',col="maroon")
  # lines(kilin_environmental_availability~temp_value,type = 'l',col="grey")
  
  n_pres = 100000
  n_abs = 100000
  pres = cbind.data.frame(temp = sample(temp_value, size = n_pres, prob = kilin_realized_distribution, replace = T),
                          occ = 1)
  abs = cbind.data.frame(temp = sample(temp_value, size = n_pres, prob = kilin_environmental_availability, replace = T),
                         occ = 0)
  test_data = rbind(pres,abs)
  test_data$suit = dnorm(test_data$temp, mean = fn_mean, sd = fn_sd)
  
  kilin_overlap = sum(apply(cbind(kilin_realized_distribution,kilin_environmental_availability), 1, min))
  kilin_auc = ModelMetrics::auc(test_data$occ,test_data$suit)
  
  kilin_stat_nc = rbind(kilin_stat_nc,c(kilin_overlap,kilin_auc,fn_sd,fn_mean))
}
colnames(kilin_stat_nc) = c("overlap","auc","fn_sd","fn_mean")

pdf("kilin_overlap_auc_2025_09_16.pdf",width = 7, height = 6)
par(mfrow=c(2,2),mar=c(2,2,2,4))
plot(kilin_stat_nb[,"overlap"],kilin_stat_nb[,"auc"],pch=1,xlab="",ylab="")
points(kilin_stat_nb[c(1,100),"overlap"],kilin_stat_nb[c(1,100),"auc"],pch = 16,col="light blue")
plot(kilin_stat_nb[,"fn_sd"],kilin_stat_nb[,"auc"],pch=1,xlab="",ylab="")
points(kilin_stat_nb[c(1,100),"fn_sd"],kilin_stat_nb[c(1,100),"auc"],pch = 16,col="light blue")

plot(kilin_stat_nc[,"overlap"],kilin_stat_nc[,"auc"],pch=1,xlab="",ylab="")
points(kilin_stat_nc[c(1,100),"overlap"],kilin_stat_nc[c(1,100),"auc"],pch = 16,col="light blue")
plot(kilin_stat_nc[,"fn_mean"],kilin_stat_nc[,"auc"],pch=1,xlab="",ylab="")
points(kilin_stat_nc[c(1,100),"fn_mean"],kilin_stat_nc[c(1,100),"auc"],pch = 16,col="light blue")
dev.off()

# vary both
fn_nc = seq(from = 5,to=10,length.out = 100)
fn_nb = seq(from = 0.1,to=10,length.out = 100)
kilin_stat = NULL

for (i in 1:length(fn_nc)) {
  for (j in 1:length(fn_nb)) {
  fn_mean = fn_nc[i]
  fn_sd = fn_nb[j]
  ea_mean = 10
  ea_sd = 1
  temp_value = seq(from = 0, to = 21, by = 0.01)
  
  kilin_fundamental_niche = dnorm(temp_value,mean = fn_mean, sd = fn_sd)
  kilin_fundamental_niche = kilin_fundamental_niche/sum(kilin_fundamental_niche)
  
  kilin_environmental_availability = dnorm(temp_value, mean = ea_mean, sd = ea_sd)
  kilin_environmental_availability = kilin_environmental_availability/sum(kilin_environmental_availability)
  
  
  kilin_realized_distribution = kilin_environmental_availability*kilin_fundamental_niche
  kilin_realized_distribution = kilin_realized_distribution/sum(kilin_realized_distribution)
  
  # plot(kilin_realized_distribution~temp_value, type = 'l', col = "deep sky blue")
  # lines(kilin_fundamental_niche~temp_value,type = 'l',col="maroon")
  # lines(kilin_environmental_availability~temp_value,type = 'l',col="grey")
  
  n_pres = 100000
  n_abs = 100000
  pres = cbind.data.frame(temp = sample(temp_value, size = n_pres, prob = kilin_realized_distribution, replace = T),
                          occ = 1)
  abs = cbind.data.frame(temp = sample(temp_value, size = n_pres, prob = kilin_environmental_availability, replace = T),
                         occ = 0)
  test_data = rbind(pres,abs)
  test_data$suit = dnorm(test_data$temp, mean = fn_mean, sd = fn_sd)
  
  kilin_overlap = sum(apply(cbind(kilin_realized_distribution,kilin_environmental_availability), 1, min))
  kilin_auc = ModelMetrics::auc(test_data$occ,test_data$suit)
  
  kilin_stat = rbind(kilin_stat,c(kilin_overlap,kilin_auc,fn_sd,fn_mean))
  }
}
colnames(kilin_stat) = c("overlap","auc","fn_sd","fn_mean")

dcols = densCols(kilin_stat[,"auc"],kilin_stat[,"overlap"],colramp = colorRampPalette(c(rainbow(9)[c(7,6,5,3)],"gold","gold2","orange1","orange2","red1","red2","red3","red4"),bias=1))
plot(kilin_stat[,"overlap"],kilin_stat[,"auc"],col = dcols,pch = 16)
dcols = densCols(kilin_stat[,"auc"],kilin_stat[,"fn_sd"],colramp = colorRampPalette(c(rainbow(9)[c(7,6,5,3)],"gold","gold2","orange1","orange2","red1","red2","red3","red4"),bias=1))
plot(kilin_stat[,"fn_sd"],kilin_stat[,"auc"],col = dcols,pch = 16)
dcols = densCols(kilin_stat[,"auc"],(10-kilin_stat[,"fn_mean"]),colramp = colorRampPalette(c(rainbow(9)[c(7,6,5,3)],"gold","gold2","orange1","orange2","red1","red2","red3","red4"),bias=1))
plot((10-kilin_stat[,"fn_mean"]),kilin_stat[,"auc"],col = dcols,pch = 16)
