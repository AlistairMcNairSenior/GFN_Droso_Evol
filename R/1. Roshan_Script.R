

# CLean up the environemnt
rm(list=ls())

# Set the WD
directory<-"/Users/alistairsenior/OneDrive - The University of Sydney (Staff)/Roshan Fly/2023/Analyses"
setwd(directory)

# Load relevant packages
library(mgcv)
library(gridExtra)
library(doSNOW)
library(ggplot2)
source("R/0. Header_Functions.R")

# Changing the settings of one of the packages (not sure which one), but this is an essential step
options(na.action = NULL)

#################################################################
######### READ IN THE DATA AND WORK OUT THE TREATMENTS ##########
#################################################################

# Read in the data
data<-read.csv("data/Roshan_Fly.csv", stringsAsFactors=T)
head(data)
data$success<-data$survival..to.pupation..number.
data$block<-as.factor(data$block..replicate.)
data$failure<-40 - data$success

# Need to add in the content of the diet
diets<-read.csv("data/Roshan_Diet.csv")
data$P_g<-diets$P_g[match(data$diet, diets$Diet)]
data$C_g<-diets$C_g[match(data$diet, diets$Diet)]
head(data)

# Set gamma for the smooth
gamma<-log(nrow(data)/2) / 2

# Calculate the PC content of the selected and control dietary regimes
control_CP<-c(30 + 60 + 0.8*50 + 0.24*12.5, 0.07*50 + 0.435*12.5)
selected_CP<-c(7.5 + 15 + 0.8*12.5 + 0.24*3.15, 0.07*12.5 + 0.435*3.15)

################################################################
###################### Pupation Success ########################
################################################################

# From now on lets go with analyses using re to correct for line and block
GAM<-gam(cbind(success, failure) ~ s(P_g, C_g, k=15, by=Regime) + Regime + s(Line, bs="re") + s(block, bs="re"), data=data, family="binomial", gamma=gamma)

GLMM<-gam(cbind(success, failure) ~ P_g * C_g * Regime + s(Line, bs="re") + s(block, bs="re"), data=data, family="binomial", gamma=gamma)

GLMM2<-gam(cbind(success, failure) ~ P_g * C_g * Regime + I(P_g^2) + I(C_g^2) + I(P_g^2):Regime + I(C_g^2):Regime + s(Line, bs="re") + s(block, bs="re"), data=data, family="binomial", gamma=gamma)

GLMMR<-gam(cbind(success, failure) ~ P_g * C_g + I(P_g^2) + I(C_g^2) + I(P_g^2) + I(C_g^2) + s(Line, bs="re") + s(block, bs="re"), data=data, family="binomial", gamma=gamma)
summary(GLMMR)

AIC(GAM, GLMM, GLMM2)

summary(GLMM)
summary(GLMM2)

# Check it out
gam.check(GAM)
# Maybe a bit of heteroscedasticity - hard with proprotions close to 1

# Get the model summary
summary(GAM)

# Lets make two surfaces for pupation success
control_pup<-ggSurface_2d(GAM=GAM, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Control"), exclude=c("s(Line)", "s(block)"), subtitle="E. Control Pupation Success", surf_min=0.84, surf_max=0.92, x.limits=c(0, 200), y.limits=c(0, 200))
selected_pup<-ggSurface_2d(GAM=GAM, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Selected"), exclude=c("s(Line)", "s(block)"), subtitle="F. Selected Pupation Success", surf_min=0.84, surf_max=0.92, x.limits=c(0, 200), y.limits=c(0, 200))

# We want to include surfaces for the difference, so lets refit the GAM 10,000 simulated times

# # I am going to run over 4 clusters
# cl<-makeCluster(4, outfile="")
# registerDoSNOW(cl)

# # run function for each part across the four cores
# results<-foreach(p = 1:4) %dopar% {
	
	# # Load mgcv within loop
	# library(mgcv)
	# source("R/0. Header_Functions.R")
	
	# # 2500 per replicate
	# for(i in 1:2500){
		
		# # Create a copy of the data
		# data_i<-data
		
		# # Get an ith simulation
		# sim<-simulate(GAM)[[1]]
		
		# # Add back in
		# data_i$success<-sim[,1]
		# data_i$failure<-sim[,2]
		
		# # Refit the gam and save
		# gam_i<-gam(cbind(success, failure) ~ s(P_g, C_g, k=15, by=Regime) + Regime + s(Line, bs="re") + s(block, bs="re"), data=data_i, family="binomial", gamma=gamma)	
		
		# # Use the ggSurface function to get the predictions for control and selected
		# control_pred<-ggSurface_2d(GAM=gam_i, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Control"), exclude=c("s(Line)", "s(block)"), make_plot=FALSE, res=201)
		# selected_pred<-ggSurface_2d(GAM=gam_i, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Selected"), exclude=c("s(Line)", "s(block)"), make_plot=FALSE, res=201)
		
		# # Save the difference
		# if(i == 1){
			# d<-control_pred$fit - selected_pred$fit
			# simulated_result<-cbind(control_pred[,c(1,2)], d)
		# }else{
			# d<-control_pred$fit - selected_pred$fit
			# simulated_result<-cbind(simulated_result, d)
		# }
		
		# # Clean house
		# rm(control_pred)
		# rm(selected_pred)
		# rm(d)
		# rm(data_i)
		# rm(gam_i)
		
	# }
	
	# # Spit out the results
	# return(simulated_result)
# }

# # Unpack
# results<-cbind(results[[1]], results[[2]][,-c(1,2)], results[[3]][,-c(1,2)], results[[4]][,-c(1,2)])
# # Save and reload - slow to get these data
# save(results, file="R/pupation_sim.Rdata")
load("R/pupation_sim.Rdata")

# Get the CIs as found by simulation
sim_diff<-data.frame(P_g=results[,1], C_g=results[,2], 
	mean_d=apply(results[,-c(1,2)], 1, mean), 
	l_95=apply(results[,-c(1,2)], 1, quantile, 0.025),
	u_95=apply(results[,-c(1,2)], 1, quantile, 0.975),
	l_99=apply(results[,-c(1,2)], 1, quantile, 0.005),
	u_99=apply(results[,-c(1,2)], 1, quantile, 0.995),
	l_99.9=apply(results[,-c(1,2)], 1, quantile, 0.0005),
	u_99.9=apply(results[,-c(1,2)], 1, quantile, 0.9995))

# Now test where its significant
sim_diff$signif<-factor("0", levels=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"))
sim_diff$signif[which(sim_diff$l_95 < 0 & sim_diff$u_95 < 0)]<-"-95% CI"
sim_diff$signif[which(sim_diff$l_95 > 0 & sim_diff$u_95 > 0)]<-"+95% CI"
sim_diff$signif[which(sim_diff$l_99 < 0 & sim_diff$u_99 < 0)]<-"-99% CI"
sim_diff$signif[which(sim_diff$l_99 > 0 & sim_diff$u_99 > 0)]<-"+99% CI"
sim_diff$signif[which(sim_diff$l_99.9 < 0 & sim_diff$u_99.9 < 0)]<-"-99.9% CI"
sim_diff$signif[which(sim_diff$l_99.9 > 0 & sim_diff$u_99.9 > 0)]<-"+99.9% CI"


# Plot the significance surface
sig_plot<-ggplot(sim_diff, aes(x=P_g, y=C_g, fill=signif, col=signif)) +
	geom_tile() + labs(x="Protein (g)", y="Carbohydrate (g)", subtitle="G. Control - Selected Pupation Success") + 
	theme_bw() + theme(legend.position=c(0.78, 0.73), text=element_text(size=15), axis.text=element_text(size=15)) +
	ylim(0, 200) + xlim(0, 200) +
	scale_fill_manual(name="Significance",
					   breaks=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"),
					   values=c("-99.9% CI"="navyblue", "-99% CI"="deepskyblue4", "-95% CI"="deepskyblue", "0"="grey", "+95% CI"="indianred1", "+99% CI"="red", "+99.9% CI"="darkred"), drop=FALSE) +
	scale_color_manual(name="Significance",
					   breaks=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"),
					   values=c("-99.9% CI"="navyblue", "-99% CI"="deepskyblue4", "-95% CI"="deepskyblue", "0"="grey", "+95% CI"="indianred1", "+99% CI"="red", "+99.9% CI"="darkred"), drop=FALSE)


# Interrogation of some surfaces suggests that perhaps response to P is main difference - make some 1D plots holding carb constant
data_plot<-data.frame(C_g=75, P_g=c(seq(15, 110, length=100), seq(15, 110, length=100)), Regime=sort(rep(c("Control", "Selected"), 100)))
fit<-predict(GAM, newdata=data_plot, exclude=c("s(Line)", "s(block)"), newdata.guaranteed=T, se.fit=T, type="response")
data_plot$fit<-fit$fit
data_plot$se.fit<-fit$se.fit
data_plot$lower<-data_plot$fit - data_plot$se.fit
data_plot$upper<-data_plot$fit + data_plot$se.fit

Lines<-ggplot(data_plot, aes(x=P_g, y=fit, colour=Regime)) + 
		geom_ribbon(aes(ymin=lower, ymax=upper, colour=Regime, fill=Regime), alpha=0.3) + 
		geom_line(lwd=1.25) + theme_bw() + theme(legend.position = c(0.2, 0.85), text=element_text(size=15), axis.text=element_text(size=15)) +
		labs(y="Pupation Success", x="Protein Content (g)", subtitle="H. Carbohydrate Content: 75g") + ylim(0.825, 0.95)

# Layout
pdf("plots/Pupation.pdf", height=5, width=20)


grid.arrange(control_pup+geom_hline(yintercept=75, lty=2, lwd=1.25)+annotate("point", y=control_CP[1], x=control_CP[2], size=2),
			 selected_pup+ geom_hline(yintercept=75, lty=2, lwd=1.25)+annotate("point", y=selected_CP[1], x=selected_CP[2], size=2, colour="red"),
			 sig_plot,
			 Lines,
						layout_matrix=rbind(c(1,2,3,4)))
						
dev.off()

# Save the GAM
write.GAM(GAM, csv.file="tables/Pupation_GAM.csv")

################################################################
###################### Dev. Rate ###############################
################################################################

# From now on lets go with analyses using re to correct for line and block
GAM<-gam(larval.developmental.rate ~ s(P_g, C_g, k=15, by=Regime) + Regime + s(Line, bs="re") + s(block, bs="re"), data=data, gamma=gamma)

GLMM<-gam(larval.developmental.rate ~ P_g * C_g * Regime + s(Line, bs="re") + s(block, bs="re"), data=data, gamma=gamma)

GLMM2<-gam(larval.developmental.rate ~ P_g * C_g * Regime + I(P_g^2) + I(C_g^2) + I(P_g^2):Regime + I(C_g^2):Regime + s(Line, bs="re") + s(block, bs="re"), data=data, gamma=gamma)

GLMMR<-gam(larval.developmental.rate ~ P_g * C_g + I(P_g^2) + I(C_g^2) + I(P_g^2) + I(C_g^2) + s(Line, bs="re") + s(block, bs="re"), data=data, gamma=gamma)

summary(GLMMR)

AIC(GAM, GLMM, GLMM2)

gam.check(GLMM)
gam.check(GLMM2)

# Check it out
gam.check(GAM)
# Maybe a bit of heteroscedasticity

# Get the model summary
summary(GAM)

# Lets make two surfaces for Dev rate
control_rate<-ggSurface_2d(GAM=GAM, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Control"), exclude=c("s(Line)", "s(block)"), subtitle="I. Control Dev. Rate", surf_min=0.0225, surf_max=0.072, x.limits=c(0, 200), y.limits=c(0, 200))
selected_rate<-ggSurface_2d(GAM=GAM, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Selected"), exclude=c("s(Line)", "s(block)"), subtitle="J. Selected Dev. Rate", surf_min=0.0225, surf_max=0.072, x.limits=c(0, 200), y.limits=c(0, 200))

# # I am going to run over 4 clusters
# cl<-makeCluster(4, outfile="")
# registerDoSNOW(cl)

# # run function for each part across the four cores
# results<-foreach(p = 1:4) %dopar% {
	
	# # Load mgcv within loop
	# library(mgcv)
	# source("R/0. Header_Functions.R")
	
	# # 2500 per replicate
	# for(i in 1:2500){
		
		# # Create a copy of the data
		# data_i<-data
		
		# # Get an ith simulation
		# sim<-simulate(GAM)[[1]]
		
		# # Add back in
		# data_i$larval.developmental.rate<-sim
		
		# # Refit the gam and save
		# gam_i<-gam(larval.developmental.rate ~ s(P_g, C_g, k=15, by=Regime) + Regime + s(Line, bs="re") + s(block, bs="re"), data=data_i, gamma=gamma)
		
		# # Use the ggSurface function to get the predictions for control and selected
		# control_pred<-ggSurface_2d(GAM=gam_i, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Control"), exclude=c("s(Line)", "s(block)"), make_plot=FALSE, res=201)
		# selected_pred<-ggSurface_2d(GAM=gam_i, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Selected"), exclude=c("s(Line)", "s(block)"), make_plot=FALSE, res=201)
		
		# # Save the difference
		# if(i == 1){
			# d<-control_pred$fit - selected_pred$fit
			# simulated_result<-cbind(control_pred[,c(1,2)], d)
		# }else{
			# d<-control_pred$fit - selected_pred$fit
			# simulated_result<-cbind(simulated_result, d)
		# }
		
		# # Clean house
		# rm(control_pred)
		# rm(selected_pred)
		# rm(d)
		# rm(data_i)
		# rm(gam_i)
		
	# }
	
	# # Spit out the results
	# return(simulated_result)
# }

# # Unpack
# results<-cbind(results[[1]], results[[2]][,-c(1,2)], results[[3]][,-c(1,2)], results[[4]][,-c(1,2)])
# # Save and reload - slow to get these data
# save(results, file="R/rate_sim.Rdata")
load("R/rate_sim.Rdata")

# Get the CIs as found by simulation
sim_diff<-data.frame(P_g=results[,1], C_g=results[,2], 
	mean_d=apply(results[,-c(1,2)], 1, mean), 
	l_95=apply(results[,-c(1,2)], 1, quantile, 0.025),
	u_95=apply(results[,-c(1,2)], 1, quantile, 0.975),
	l_99=apply(results[,-c(1,2)], 1, quantile, 0.005),
	u_99=apply(results[,-c(1,2)], 1, quantile, 0.995),
	l_99.9=apply(results[,-c(1,2)], 1, quantile, 0.0005),
	u_99.9=apply(results[,-c(1,2)], 1, quantile, 0.9995))

# Now test where its significant
sim_diff$signif<-factor("0", levels=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"))
sim_diff$signif[which(sim_diff$l_95 < 0 & sim_diff$u_95 < 0)]<-"-95% CI"
sim_diff$signif[which(sim_diff$l_95 > 0 & sim_diff$u_95 > 0)]<-"+95% CI"
sim_diff$signif[which(sim_diff$l_99 < 0 & sim_diff$u_99 < 0)]<-"-99% CI"
sim_diff$signif[which(sim_diff$l_99 > 0 & sim_diff$u_99 > 0)]<-"+99% CI"
sim_diff$signif[which(sim_diff$l_99.9 < 0 & sim_diff$u_99.9 < 0)]<-"-99.9% CI"
sim_diff$signif[which(sim_diff$l_99.9 > 0 & sim_diff$u_99.9 > 0)]<-"+99.9% CI"

# Plot the significance surface
sig_plot<-ggplot(sim_diff, aes(x=P_g, y=C_g, fill=signif, col=signif)) +
	geom_tile() + labs(x="Protein (g)", y="Carbohydrate (g)", subtitle="K. Control - Selected Dev. Rate") + 
	theme_bw() + theme(legend.position=c(0.78, 0.73), text=element_text(size=15), axis.text=element_text(size=15)) +
	ylim(0, 200) + xlim(0, 200) +
	scale_fill_manual(name="Significance",
					   breaks=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"),
					   values=c("-99.9% CI"="navyblue", "-99% CI"="deepskyblue4", "-95% CI"="deepskyblue", "0"="grey", "+95% CI"="indianred1", "+99% CI"="red", "+99.9% CI"="darkred"), drop=FALSE) +
	scale_color_manual(name="Significance",
					   breaks=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"),
					   values=c("-99.9% CI"="navyblue", "-99% CI"="deepskyblue4", "-95% CI"="deepskyblue", "0"="grey", "+95% CI"="indianred1", "+99% CI"="red", "+99.9% CI"="darkred"), drop=FALSE)

# Interrogation of the surfaces suggests that perhaps response to P is main difference - make some 1D plots holding carb constant
data_plot<-data.frame(C_g=75, P_g=c(seq(15, 110, length=100), seq(15, 110, length=100)), Regime=sort(rep(c("Control", "Selected"), 100)))
fit<-predict(GAM, newdata=data_plot, exclude=c("s(Line)", "s(block)"), newdata.guaranteed=T, se.fit=T)
data_plot$fit<-fit$fit
data_plot$se.fit<-fit$se.fit
data_plot$lower<-data_plot$fit - data_plot$se.fit
data_plot$upper<-data_plot$fit + data_plot$se.fit

Lines<-ggplot(data_plot, aes(x=P_g, y=fit, colour=Regime)) + 
		geom_ribbon(aes(ymin=lower, ymax=upper, colour=Regime, fill=Regime), alpha=0.3) + 
		geom_line(lwd=1.25) + theme_bw() + theme(legend.position = c(0.8, 0.2), text=element_text(size=15), axis.text=element_text(size=15)) +
		labs(y="Developmental Rate", x="Protein Content (g)", subtitle="L. Carbohydrate Content: 75g") 


# Layout
pdf("plots/Rate.pdf", height=5, width=20)


grid.arrange(control_rate + geom_hline(yintercept=75, lty=2, lwd=1.25)+annotate("point", y=control_CP[1], x=control_CP[2], size=2),
			 selected_rate + geom_hline(yintercept=75, lty=2, lwd=1.25)+annotate("point", y=selected_CP[1], x=selected_CP[2], size=2, colour="red"),
			 			sig_plot,
						Lines,
						layout_matrix=rbind(c(1,2,3,4)))
dev.off()


# Save the GAM
write.GAM(GAM, csv.file="tables/Rate_GAM.csv")

################################################################
########################### MASS ###############################
################################################################

# From now on lets go with analyses using re to correct for line and block
GAM<-gam(bodyweight ~ s(P_g, C_g, k=15, by=Regime) + Regime + s(Line, bs="re") + s(block, bs="re"), data=data, gamma=gamma)

GLMM<-gam(bodyweight ~ P_g * C_g * Regime + s(Line, bs="re") + s(block, bs="re"), data=data, gamma=gamma)

GLMM2<-gam(bodyweight ~ P_g * C_g * Regime + I(P_g^2) * I(C_g^2) + I(P_g^2):Regime + I(C_g^2):Regime + s(Line, bs="re") + s(block, bs="re"), data=data, gamma=gamma)

GLMMR<-gam(bodyweight ~ P_g * C_g + I(P_g^2) * I(C_g^2) + I(P_g^2) + I(C_g^2) + s(Line, bs="re") + s(block, bs="re"), data=data, gamma=gamma)

summary(GLMMR)

AIC(GAM, GLMM, GLMM2)

gam.check(GLMM)
gam.check(GLMM2)

summary(GLMM)
summary(GLMM2)

# Check it out
gam.check(GAM)
# Mostly good I would say

# Get the model summary
summary(GAM)

# Lets make two surfaces for pupation success
control_mass<-ggSurface_2d(GAM=GAM, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Control"), exclude=c("s(Line)", "s(block)"), subtitle="A. Control Body Mass (mg)", surf_min=0.24, surf_max=0.47, x.limits=c(0, 200), y.limits=c(0, 200))
selected_mass<-ggSurface_2d(GAM=GAM, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Selected"), exclude=c("s(Line)", "s(block)"), subtitle="B. Selected Body Mass (mg)", surf_min=0.24, surf_max=0.47, x.limits=c(0, 200), y.limits=c(0, 200))

# # I am going to run over 4 clusters
# cl<-makeCluster(4, outfile="")
# registerDoSNOW(cl)

# # run function for each part across the four cores
# results<-foreach(p = 1:4) %dopar% {
	
	# # Load mgcv within loop
	# library(mgcv)
	# source("R/0. Header_Functions.R")
	
	# # 2500 per replicate
	# for(i in 1:2500){
		
		# # Create a copy of the data
		# data_i<-data
		
		# # Get an ith simulation
		# sim<-simulate(GAM)[[1]]
		
		# # Add back in
		# data_i$bodyweight<-sim
		
		# # Refit the gam and save
		# gam_i<-gam(bodyweight ~ s(P_g, C_g, k=15, by=Regime) + Regime + s(Line, bs="re") + s(block, bs="re"), data=data_i, gamma=gamma)
		
		# # Use the ggSurface function to get the predictions for control and selected
		# control_pred<-ggSurface_2d(GAM=gam_i, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Control"), exclude=c("s(Line)", "s(block)"), make_plot=FALSE, res=201)
		# selected_pred<-ggSurface_2d(GAM=gam_i, data=data, XY=c("P_g", "C_g"), labels=c("Protein (g)", "Carbohydrate (g)"), predict_val=data.frame(Regime="Selected"), exclude=c("s(Line)", "s(block)"), make_plot=FALSE, res=201)
		
		# # Save the difference
		# if(i == 1){
			# d<-control_pred$fit - selected_pred$fit
			# simulated_result<-cbind(control_pred[,c(1,2)], d)
		# }else{
			# d<-control_pred$fit - selected_pred$fit
			# simulated_result<-cbind(simulated_result, d)
		# }
		
		# # Clean house
		# rm(control_pred)
		# rm(selected_pred)
		# rm(d)
		# rm(data_i)
		# rm(gam_i)
		
	# }
	
	# # Spit out the results
	# return(simulated_result)
# }

# # Unpack
# results<-cbind(results[[1]], results[[2]][,-c(1,2)], results[[3]][,-c(1,2)], results[[4]][,-c(1,2)])
# # Save and reload - slow to get these data
# save(results, file="R/mass_sim.Rdata")
load("R/mass_sim.Rdata")

# Get the CIs as found by simulation
sim_diff<-data.frame(P_g=results[,1], C_g=results[,2], 
	mean_d=apply(results[,-c(1,2)], 1, mean), 
	l_95=apply(results[,-c(1,2)], 1, quantile, 0.025),
	u_95=apply(results[,-c(1,2)], 1, quantile, 0.975),
	l_99=apply(results[,-c(1,2)], 1, quantile, 0.005),
	u_99=apply(results[,-c(1,2)], 1, quantile, 0.995),
	l_99.9=apply(results[,-c(1,2)], 1, quantile, 0.0005),
	u_99.9=apply(results[,-c(1,2)], 1, quantile, 0.9995))

# Now test where its significant
sim_diff$signif<-factor("0", levels=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"))
sim_diff$signif[which(sim_diff$l_95 < 0 & sim_diff$u_95 < 0)]<-"-95% CI"
sim_diff$signif[which(sim_diff$l_95 > 0 & sim_diff$u_95 > 0)]<-"+95% CI"
sim_diff$signif[which(sim_diff$l_99 < 0 & sim_diff$u_99 < 0)]<-"-99% CI"
sim_diff$signif[which(sim_diff$l_99 > 0 & sim_diff$u_99 > 0)]<-"+99% CI"
sim_diff$signif[which(sim_diff$l_99.9 < 0 & sim_diff$u_99.9 < 0)]<-"-99.9% CI"
sim_diff$signif[which(sim_diff$l_99.9 > 0 & sim_diff$u_99.9 > 0)]<-"+99.9% CI"

# Plot the significance surface
sig_plot<-ggplot(sim_diff, aes(x=P_g, y=C_g, fill=signif, col=signif)) +
	geom_tile() + labs(x="Protein (g)", y="Carbohydrate (g)", subtitle="C. Control - Selected Body Mass") + 
	theme_bw() + theme(legend.position=c(0.78, 0.73), text=element_text(size=15), axis.text=element_text(size=15)) +
	ylim(0, 200) + xlim(0, 200) +
	scale_fill_manual(name="Significance",
					   breaks=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"),
					   values=c("-99.9% CI"="navyblue", "-99% CI"="deepskyblue4", "-95% CI"="deepskyblue", "0"="grey", "+95% CI"="indianred1", "+99% CI"="red", "+99.9% CI"="darkred"), drop=FALSE) +
	scale_color_manual(name="Significance",
					   breaks=c("-99.9% CI", "-99% CI", "-95% CI", "0", "+95% CI", "+99% CI", "+99.9% CI"),
					   values=c("-99.9% CI"="navyblue", "-99% CI"="deepskyblue4", "-95% CI"="deepskyblue", "0"="grey", "+95% CI"="indianred1", "+99% CI"="red", "+99.9% CI"="darkred"), drop=FALSE)


# Interrogation of the surfaces suggests that perhaps response to P is main difference - make some 1D plots holding carb constant
data_plot<-data.frame(C_g=75, P_g=c(seq(15, 110, length=100), seq(15, 110, length=100)), Regime=sort(rep(c("Control", "Selected"), 100)))
fit<-predict(GAM, newdata=data_plot, exclude=c("s(Line)", "s(block)"), newdata.guaranteed=T, se.fit=T)
data_plot$fit<-fit$fit
data_plot$se.fit<-fit$se.fit
data_plot$lower<-data_plot$fit - data_plot$se.fit
data_plot$upper<-data_plot$fit + data_plot$se.fit

Lines<-ggplot(data_plot, aes(x=P_g, y=fit, colour=Regime)) + 
		geom_ribbon(aes(ymin=lower, ymax=upper, colour=Regime, fill=Regime), alpha=0.3) + 
		geom_line(lwd=1.25) + theme_bw() + theme(legend.position = c(0.8, 0.2), text=element_text(size=15), axis.text=element_text(size=15)) +
		labs(y="Body Mass (mg)", x="Protein Content (g)", subtitle="D. Carbohydrate Content: 75g") 

# Layout
pdf("plots/Mass.pdf", height=5, width=20)

grid.arrange(control_mass + geom_hline(yintercept=75, lty=2, lwd=1.25)+annotate("point", y=control_CP[1], x=control_CP[2], size=2),
			 selected_mass + geom_hline(yintercept=75, lty=2, lwd=1.25)+annotate("point", y=selected_CP[1], x=selected_CP[2], size=2, colour="red"),
			 			sig_plot,
						Lines,
						layout_matrix=rbind(c(1,2,3,4)))
dev.off()

# Save the GAM
write.GAM(GAM, csv.file="tables/Mass_GAM.csv")



