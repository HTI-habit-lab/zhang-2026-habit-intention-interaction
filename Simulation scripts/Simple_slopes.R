### This script produces the simple slopes for regression models and Generalized Additive Models (GAMs) (Figure 8 and 9 in the manuscript)
### Run this script only after running the functions in Script "Main_simulation.R"


library(gamm4)
library(marginaleffects)
library(Rmisc)
library(ggplot2)
library(lmerTest)


### define a parameter setting (change the values of mean_int and theta to produce all the individual plots)
n_iter <- 1 # number of iteration
n_ppn <- 500 # number of participants (simulated individuals)
n_day <- 70 # number of days
n_week <- n_day / 7 # number of weeks
HLP <- 0.05 # habit learning parameter
maxStep <- 5 # maximum step in sequential sampling
threshold <- 3 # decision threshold of the sequential sampling process
sigma <- 0.5 # accumulation noise
theta <- 3 # the habit-moderating parameter
mean_int <- 0.5 # mean initial intention
sd_int <- 0.2 # standard deviation of initial intention 
mean_HS_start <- 0 # mean initial habit strength
sd_HS_start <- 0 # standard deviation of initial intention 
sigma_error <- 0.2 # measurement error
sigma_HS <- 0.025 # amount of random variation in habit learning; this can be changed to 0.025 and 0.2 to obtain the additional results I report in the Discussion section
beta_int <- 0.005 # boundary of the uniform distribution that determines the slope of the time-varing decrease or increase in intention
mean_hinder <- -0.2 # mean of the negative dispositional factor that hinders habit formation (learning of the new behavior)
sd_hinder <- 0.1 # standard deviation of the negative dispositional factor

#set.seed(1) #
set.seed(11)

### set up parallelization
start_time <- Sys.time()
n.cores <- parallel::detectCores() - 1
my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
doParallel::registerDoParallel(cl = my.cluster)

### get the results for one iteration in a specific parameter setting
results <- data.frame(value=rep(NA, 3 * n_iter), effect=c(rep("Intention", n_iter), rep("HS", n_iter), rep("HS*Intention", n_iter)), run=rep(c(1:n_iter), 3))
for (k in 1:n_iter) {
	int <- rnorm(n_ppn, mean_int, sd_int) # other distribution can be tested
	int[which(int > 1)] <- 1
	int[which(int < 0)] <- 0
	beta <- runif(n_ppn, -beta_int, beta_int)
	HS_start <- rnorm(n_ppn, mean_HS_start, sd_HS_start)
	HS_start[which(HS_start > 1)] <- 1
	HS_start[which(HS_start < 0)] <- 0
	hinder <- rnorm(n_ppn, mean_hinder, sd_hinder)

	## generating simulated data at the day level
	df <- data.frame(ppn=c(1:(n_ppn*n_day)), day=rep(c(1:n_day), n_ppn), beh=rep(NA, n_ppn*n_day), HS=rep(NA, n_ppn*n_day), int=rep(NA, n_ppn*n_day), hinder=rep(NA, n_ppn*n_day))
	df$ppn <- (df$ppn - 1) %/% n_day + 1
	for (i in 1:nrow(df)) {
		df$int[i] <- int[df$ppn[i]] + beta[df$ppn[i]] * (df$day[i] - 1)
		df$hinder[i] <- hinder[df$ppn[i]]
		if (df$day[i] == 1) {
			df$HS[i] <- HS_start[df$ppn[i]]
		}
	}

	for (i in 1:nrow(df)) {
		if (df$day[i] != 1) {
			df$HS[i] <- computeHS(df$HS[i-1], df$beh[i-1], HLP, sigma_HS)
		}
		df$beh[i] <- model_threshold(df$HS[i], df$int[i], df$hinder[i], maxStep=maxStep, threshold=threshold, sigma=sigma, theta=theta)
	}

	## generate the week-level data
	df_week <- data.frame(ppn=c(1:(n_ppn*n_week)), week=rep(c(1:n_week), n_ppn), bf=rep(NA, n_ppn*n_week), HS=rep(NA, n_ppn*n_week), int=rep(NA, n_ppn*n_week))
	df_week$ppn <- (df_week$ppn - 1) %/% n_week + 1
	for (i in 1:nrow(df_week)) {
		week_current <- df_week$week[i]
		ppn_current <- df_week$ppn[i]
		data_current <- df[which(df$ppn==ppn_current),]
		day_start <- (week_current - 1) * 7 + 1
		day_end <- day_start + 6
		df_week$HS[i] <- rnorm(1, data_current$HS[which(data_current$day==day_start)], sigma_error)
		if (df_week$HS[i] > 1) {
			df_week$HS[i] <- 1
		} else if (df_week$HS[i] < 0) {
			df_week$HS[i] <- 0
		}
		df_week$int[i] <- rnorm(1, data_current$int[which(data_current$day==day_start)], sigma_error)
		if (df_week$int[i] > 1) {
			df_week$int[i] <- 1
		} else if (df_week$int[i] < 0) {
			df_week$int[i] <- 0
		}
		df_week$bf[i] <- sum(data_current$beh[intersect(which(data_current$day >= day_start), which(data_current$day <= day_end))])
	}
	df_week$HS_c <- rep(NA, nrow(df_week))
	df_week$int_c <- rep(NA, nrow(df_week))
	for (i in 1:nrow(df_week)) {
		week_current <- df_week$week[i]
		df_week$HS_c[i] <- df_week$HS[i] - mean(df_week$HS[which(df_week$week==week_current)], na.rm=TRUE)
		df_week$int_c[i] <- df_week$int[i] - mean(df_week$int[which(df_week$week==week_current)], na.rm=TRUE)

	}
}


### run the statistical models (regression and GAM) 
n_week <- max(df_week$week)
n_ppn <- nrow(df_week) / n_week
n_sample <- n_ppn / n_week
df_fit <- data.frame()
for (i in 1:n_week) {
	df_fit <- rbind(df_fit, df_week[intersect(which(df_week$week==i),which(df_week$ppn %in% c(((i-1)*n_sample+1):(i*n_sample)))),])
}

### for the coefficients in the textboxes, the variables are standardized; for visualization, the variables are not standardized
#print(nrow(df_fit))
#for (var in c("bf", "HS_c", "int_c")) {
	#df_fit[[var]] <- scale(df_fit[[var]])
#}

fit <- lm(bf~int_c*HS_c, df_fit)
gam <- gam(bf~s(int_c)+s(HS_c)+ti(int_c, HS_c), data=df_fit)


### visualize the simple slopes
text_size <- 16
p1 <- plot_predictions(fit, condition=list("int_c", HS_c="threenum")) + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.position = "none") + theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + xlab("Intention (centered)") + ylab("Behavior frequency") + scale_y_continuous(limits=c(-1, 8), breaks=seq(0, 7, 1))

p2 <- plot_predictions(gam, condition=list("int_c", HS_c="threenum")) + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.position = "none") + theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + xlab("Intention (centered)") + ylab("Behavior frequency") + scale_y_continuous(limits=c(-1, 8), breaks=seq(0, 7, 1))

### save the plots
tiff(filename = "p_lr_0.9_0.tiff", width = 900, height = 1200, units = "px", res = 300)
print(p1)
graphics.off()

tiff(filename = "p_gam_0.9_0.tiff", width = 900, height = 1200, units = "px", res = 300)
print(p2)
graphics.off()

### by changing the parameter value for initial intention, this script allows one to reproduce Figure 6 & 7 in the manuscript

parallel::stopCluster(cl = my.cluster)
end_time <- Sys.time()
duration <- end_time - start_time