
# FUnction to work out whether points in nutrient spaace fall within the hull given by the raw data

inhull <- function(testpts, calpts, hull=convhulln(calpts), tol=mean(mean(abs(calpts)))*sqrt(.Machine$double.eps)) { 

	require(sp)
	require(geometry)
	require(MASS)

	# https://tolstoy.newcastle.edu.au/R/e8/help/09/12/8784.html
	calpts <- as.matrix(calpts) 
	testpts <- as.matrix(testpts) 
	p <- dim(calpts)[2] 
	cx <- dim(testpts)[1] # rows in testpts
	nt <- dim(hull)[1] # number of simplexes in hull 
	nrmls <- matrix(NA, nt, p)
	
	degenflag <- matrix(TRUE, nt, 1) 
	for (i in 1:nt){ 
		nullsp<-t(Null(t(calpts[hull[i,-1],] - matrix(calpts[hull[i,1],],p-1,p, byrow=TRUE))))
		if (dim(nullsp)[1] == 1){
			nrmls[i,]<-nullsp
			degenflag[i]<-FALSE
		}
	}

	if(length(degenflag[degenflag]) > 0) warning(length(degenflag[degenflag])," degenerate faces in convex hull")
	nrmls <- nrmls[!degenflag,] 
	nt <- dim(nrmls)[1] 
	
	center = apply(calpts, 2, mean) 
	a<-calpts[hull[!degenflag,1],] 
	nrmls<-nrmls/matrix(apply(nrmls, 1, function(x) sqrt(sum(x^2))), nt, p)
	
	dp <- sign(apply((matrix(center, nt, p, byrow=TRUE)-a) * nrmls, 1, sum))
	nrmls <- nrmls*matrix(dp, nt, p)
	
	aN <- diag(a %*% t(nrmls)) 
	val <- apply(testpts %*% t(nrmls) - matrix(aN, cx, nt, byrow=TRUE), 1,min) 
	
	val[abs(val) < tol] <- 0 
	as.integer(sign(val)) 
}

# Function to find the maximum location in a vector
get_max<-function(x){
	which(x == max(x))
}


# Write GAM
write.GAM<-function(GAM, csv.file){
	
	# create the csv file to write to, if you want one
	write.table(Sys.time(), file=csv.file, sep=",", row.names=F, col.names=F)
	write.table(" ", file=csv.file, sep=",", row.names=F, col.names=F, append=T)
	
	# Add the formula
	write.table(as.character(GAM$formula), file=csv.file, sep=",", row.names=F, col.names=F, append=T)
	write.table(" ", file=csv.file, sep=",", row.names=F, col.names=F, append=T)
	
	# Get the summary
	summary_GAM<-summary(GAM)
	
	# Write the linear terms
	p.table<-round(summary_GAM$p.table, 4)
	p.table<-as.data.frame(cbind(row.names(p.table), p.table))
	names(p.table)[1]<-"Coef."
	suppressWarnings(write.table(p.table, file=csv.file, sep=",", row.names=F, col.names=names(p.table), append=T))
	write.table(" ", file=csv.file, sep=",", row.names=F, col.names=F, append=T)
	
	# Write the smooth terms
	s.table<-round(summary_GAM$s.table, 4)
	s.table<-as.data.frame(cbind(row.names(s.table), s.table))
	names(s.table)[1]<-"Coef."
	suppressWarnings(write.table(s.table, file=csv.file, sep=",", row.names=F, col.names=names(s.table), append=T))	
	write.table(" ", file=csv.file, sep=",", row.names=F, col.names=F, append=T)
	
	# Write the n and deviance explained
	dev.expl<-paste0("n = ", summary_GAM$n, ": % Dev. Explained = ", round(summary_GAM$dev.expl * 100, 2), ": AIC = ", round(AIC(GAM)))
	write.table(dev.expl, file=csv.file, sep=",", row.names=F, col.names=F, append=T)		
	write.table(" ", file=csv.file, sep=",", row.names=F, col.names=F, append=T)


}


ggSurface_2d<-function(GAM, data, XY, labels, predict_val, surf_min=NA, surf_max=NA, x.limits=NA, y.limits=NA, exclude, subtitle="", lab_size=3, nlevels=5, contour_at=NA, skip=0, make_plot=TRUE, res=501){
	
	require(ggplot2)
	require(sp)
	require(geometry)
	require(mgcv)
	require(metR)
	
	# This specifies the color scheme for surface
	rgb.palette<-colorRampPalette(c("blue","cyan","yellow","red"), space="Lab", interpolate="linear")
	map<-rgb.palette(256)
	
	# List to hold the plots
	plots_list<-list()
	
	# List for the labels
	labels.order<-labels
				
	# Values to predict over, if they are unspecified
	if(is.na(x.limits)[1] == T){
		x.limits<-c(floor(min(data[, XY[1]])), ceiling(max(data[, XY[1]])))
	}
	if(is.na(y.limits)[1] == T){
		y.limits<-c(floor(min(data[, XY[2]])), ceiling(max(data[, XY[2]])))
	}
						
	# Fitted list to hold some results for later
	x.new<-seq(min(x.limits, na.rm=T), max(x.limits, na.rm=T), len=res)
	y.new<-seq(min(y.limits, na.rm=T), max(y.limits, na.rm=T), len=res)
	predictors<-as.data.frame(expand.grid(x.new, y.new))
	names(predictors)<-XY
	in.poly<-as.numeric(inhull(predictors[,c(1:2)], data[,names(predictors)]) != -1)
			
	# Add the predictors for the additional 'confounders'
	predictors<-cbind(predictors, predict_val)
	predictors<-predictors[-which(in.poly == 0),]
			
	# Do the predictions
	predictions<-predict(GAM, newdata=predictors, type="response", exclude=exclude, newdata.guaranteed=T)
								
	# Find the min and max values across all predictions
	mn<-surf_min
	mx<-surf_max
	if(is.na(mn)==T){
		mn<-min(predictions, na.rm=T)
	}
	if(is.na(mx)==T){
		mx<-max(predictions, na.rm=T)
	}
	locs<-(range(predictions, na.rm=TRUE) - mn) / (mx-mn) * 256	
	
	plot_data<-predictors
	plot_data$fit<-predictions
	plot_data$x<-plot_data[,XY[1]]
	plot_data$y<-plot_data[,XY[2]]
	
	# Set the contour
	if(is.na(contour_at)[1] == T){
		contour_use<-signif((max(predictions, na.rm=T)-min(predictions, na.rm=T))/nlevels, 1)
	}else{
		contour_use<-contour_at	
	}
	
	# Return the plot if true, else return the plot data - useful for making contrasts
	if(make_plot == T){
		
		# Make the plot
		plot<-ggplot(plot_data, aes(x=x, y=y)) +
				geom_raster(aes(fill=fit), show.legend=F, interpolate=F, na.rm=T) +
				scale_fill_gradientn(colors=map[locs[1]:locs[2]]) +
				geom_contour(data=plot_data, aes(x=x, y=y, z=fit), na.rm=T, color="black", binwidth=contour_use) +	
				geom_label_contour(data=plot_data, aes(x=x, y=y, z=fit), size=lab_size, binwidth=contour_use, skip=skip) +
				theme_bw() +
				labs(x = labels.order[1], y = labels.order[2], subtitle=subtitle) +
				theme(axis.text=element_text(size=15), axis.title=element_text(size=15)) +
				theme(title=element_text(size=15)) + 
				xlim(x.limits) +
				ylim(y.limits)	
		return(plot)
		
	}else{
		return(plot_data)	
	}

}
