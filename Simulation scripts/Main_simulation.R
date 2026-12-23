### This simulation simulates the interaction between habit and intention at the cognitive level and test whether 
### statistical analyses on the simulated data correspond to the cognitive mechanism in the data-generating model

### load libraries
library(Rmisc)
library(ggplot2)
library(lmerTest)
library(doParallel)

### Define the two models
## a simplified sequential sampling model 
model_threshold <- function(HS, int, hinder, maxStep, threshold, sigma, theta) {
	preference <- HS * theta
	for (i in 1:maxStep) {
		preference <- preference + int + hinder + rnorm(1, 0, sigma)
		if (preference >= threshold) {
			break
		}
	}
	if (preference >= threshold) {
		return(1)
	} else {
		return(0)
	}
}

## model of habit formation
computeHS <- function(HS, Beh, HLP, sigma_HS) {
	HS_new <- rnorm(1, (HS + HLP * (Beh - HS)), sigma_HS)
	if (HS_new > 1) {
		HS_new <- 1
	} else if (HS_new < 0) {
		HS_new <- 0
	}
	return (HS_new)
}

### Define different statistical models
## conventional regression model
getCoef <- function(data) {
	n_week <- max(data$week)
	n_ppn <- nrow(data) / n_week
	n_sample <- n_ppn / n_week
	# sample weekly data from different simulated individuals in different phases of habit development
	df_fit <- data.frame()
	for (i in 1:n_week) {
		df_fit <- rbind(df_fit, data[intersect(which(data$week==i),which(data$ppn %in% c(((i-1)*n_sample+1):(i*n_sample)))),])
	}
	for (var in c("bf", "HS_c", "int_c")) {
		df_fit[[var]] <- scale(df_fit[[var]])
	}
	fit <- lm(bf~int_c*HS_c, df_fit)
	return(list(coef_int=fit$coefficients[2], coef_HS=fit$coefficients[3], coef_inter=fit$coefficients[4], p_inter=summary(fit)$coefficients[16]))
}

## linear mixed modeling on week-level longitudinal data
getCoefMulti <- function(data) {
	data$bf_pre <- rep(NA, nrow(data)) 
	for (i in 1:nrow(data)) {
		ppn_current <- data$ppn[i]
		week_pre <- data$week[i] - 1
		data_current <- data[which(data$ppn==ppn_current),]
		if (week_pre > 0) {
			data$bf_pre[i] <- sum(data_current$bf[which(data_current$week <= week_pre)]) / (7 * week_pre)
		}
	}
	for (var in c("bf", "HS_c", "int_c", "bf_pre")) {
		data[[var]] <- scale(data[[var]])
	}
	fit <- lmer(bf~int_c*HS_c+bf_pre+(1|ppn), data, REML=FALSE)
	result <- summary(fit)
	return(list(coef_int=result$coefficients[2], coef_HS=result$coefficients[3], coef_inter=result$coefficients[5], p_inter=summary(fit)$coefficients[25]))
}

## regression model using residuals in habit strength after removing the contribution from behavior repetition
## the current setup includes the data of the first 6 weeks; habit strength and intention at the beginning of week 6
## are used to predict behavior frequency in week 6; the behavior frequency of the first 5 weeks was used to derive the resisuals
getCoefRes <- function(data) {
	# add behavior frequency in the previous week
	data$bf_pre <- rep(NA, nrow(data))
	for (i in 1:nrow(data)) {
		ppn_current <- data$ppn[i]
		week_pre <- data$week[i] - 1
		if (week_pre > 0) {
			data$bf_pre[i] <- sum(data$bf[intersect(which(data$ppn==ppn_current), which(data$week<=week_pre))])
		}
	}

	df_fit <- data[which(data$week==6),]

	# get the residual of HS after accounting for behavior frequency in the previous week
	fit_HS <- lm(HS_c~bf_pre, df_fit)
	df_fit$HS_res <- resid(fit_HS)
	
	for (var in c("bf", "HS_res", "int_c")) {
		df_fit[[var]] <- scale(df_fit[[var]])
	}
	fit <- lm(bf~int_c*HS_res, df_fit)
	return(list(coef_int=fit$coefficients[2], coef_HS=fit$coefficients[3], coef_inter=fit$coefficients[4], p_inter=summary(fit)$coefficients[16]))
}


### function for generating results in a single parameter setting
getResultsCondition <- function(n_iter, n_ppn, n_day, n_week, HLP, maxStep, threshold, sigma, theta, mean_int, sd_int, mean_HS_start, sd_HS_start, sigma_error, sigma_HS, mean_hinder, sd_hinder) {
	results <- data.frame(value=rep(NA, 3 * n_iter), effect=c(rep("Intention", n_iter), rep("HS", n_iter), rep("HS*Intention", n_iter)), run=rep(c(1:n_iter), 3))
	p_value <- rep(NA, n_iter)
	for (k in 1:n_iter) {
		## generate starting values for intention, habit strength, and the negative dispositional factor (hinder)
		int <- rnorm(n_ppn, mean_int, sd_int) # other distribution can be tested
		int[which(int > 1)] <- 1
		int[which(int < 0)] <- 0
		beta <- runif(n_ppn, -beta_int, beta_int)
		HS_start <- rnorm(n_ppn, mean_HS_start, sd_HS_start)
		HS_start[which(HS_start > 1)] <- 1
		HS_start[which(HS_start < 0)] <- 0
		hinder <- rnorm(n_ppn, mean_hinder, sd_hinder)

		## generate simulated data at the day level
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

		## generate the data to be modeled (people at different stages of habit formation)
		results_fit <- getCoef(df_week) # change the function here to use different statistical methods

		## use the model to get results
		results$value[k] <- results_fit$coef_int
		results$value[k+n_iter] <- results_fit$coef_HS
		results$value[k+n_iter*2] <- results_fit$coef_inter
		p_value[k] <- results_fit$p_inter
	}
	results$effect <- factor(results$effect, levels=c("Intention", "HS", "HS*Intention"))
	df2 <- summarySE(results, measurevar="value", groupvars=c("effect"))
	df2$effect <- factor(df2$effect, levels=c("Intention", "HS", "HS*Intention"))
	return(list(b1_mean=df2$value[1], b1_sd=df2$sd[1], b2_mean=df2$value[2], b2_sd=df2$sd[2], b3_mean=df2$value[3], b3_sd=df2$sd[3], p3=p_value))
}

### set up parallelization
start_time <- Sys.time()
n.cores <- parallel::detectCores() - 1
my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK")
doParallel::registerDoParallel(cl = my.cluster)

### define some parameters at default values
n_iter <- 20 # number of iteration
n_ppn <- 500 # number of participants (simulated individuals)
n_day <- 70 # number of days
n_week <- n_day / 7 # number of weeks
HLP <- 0.05 # habit learning parameter
maxStep <- 5 # maximum step in sequential sampling
threshold <- 3 # decision threshold of the sequential sampling process
sigma <- 0.5 # accumulation noise
theta <- 3 # the habit-moderating parameter
mean_int <- 0.75 # mean initial intention
sd_int <- 0.2 # standard deviation of initial intention 
mean_HS_start <- 0 # mean initial habit strength
sd_HS_start <- 0 # standard deviation of initial intention 
sigma_error <- 0.2 # measurement error
sigma_HS <- 0.025 # amount of random variation in habit learning; this can be changed to 0.025 and 0.2 to obtain the additional results I report in the Discussion section
beta_int <- 0.005 # boundary of the uniform distribution that determines the slope of the time-varing decrease or increase in intention
# adding the additional factor that hinders the target behavior
mean_hinder <- -0.2 # mean of the negative dispositional factor that hinders habit formation (learning of the new behavior)
sd_hinder <- 0.1 # standard deviation of the negative dispositional factor

set.seed(2005)


### simulation with varing parameters
## simulations for different theta values (repeating this part with different mean initial intention produces Figure 6)
para_set <- c(0, 1, 2, 3, 4, 5)
df_theta <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_theta <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=HLP, maxStep=maxStep, threshold=threshold, sigma=sigma, theta=value, mean_int=mean_int, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=sigma_error, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_theta$mean[intersect(which(df_theta$parameter==value), which(df_theta$effect=="Intention"))] <- results$b1_mean
	df_theta$sd[intersect(which(df_theta$parameter==value), which(df_theta$effect=="Intention"))] <- results$b1_sd
	df_theta$mean[intersect(which(df_theta$parameter==value), which(df_theta$effect=="HS"))] <- results$b2_mean
	df_theta$sd[intersect(which(df_theta$parameter==value), which(df_theta$effect=="HS"))] <- results$b2_sd
	df_theta$mean[intersect(which(df_theta$parameter==value), which(df_theta$effect=="HS*Intention"))] <- results$b3_mean
	df_theta$sd[intersect(which(df_theta$parameter==value), which(df_theta$effect=="HS*Intention"))] <- results$b3_sd
	sig_theta$p_value[which(sig_theta$parameter==value)] <- list(c(results$p3))
}

df_theta$effect <- factor(df_theta$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_theta$mean) - 0.2
ymax <- max(df_theta$mean) + 0.2
text_size <- 16
point_size <- 3
linewidth <- 0.8
p_theta <- ggplot(data=df_theta, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Habit-moderation parameter (theta)") + ylab("Estimate") + ylim(ymin=ymin, ymax=ymax) + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 2), round(ymax, 2), 0.1)) + scale_x_continuous(breaks=para_set)


parallel::stopCluster(cl = my.cluster)
end_time <- Sys.time()
duration <- end_time - start_time


## sensitivity analysis: testing the influences of other parameters when there is habit-moderating mechanism
## this part produces the top-row in Figure 7 (plot for intention not included in the manuscript)
text_size <- 13
point_size <- 2
linewidth <- 0.6
## varying accumulation noise 
para_set <- c(0, 0.25, 0.5, 1, 2)
df_sigma1 <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_sigma1 <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=HLP, maxStep=maxStep, threshold=threshold, sigma=value, theta=theta, mean_int=mean_int, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=sigma_error, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_sigma1$mean[intersect(which(df_sigma1$parameter==value), which(df_sigma1$effect=="Intention"))] <- results$b1_mean
	df_sigma1$sd[intersect(which(df_sigma1$parameter==value), which(df_sigma1$effect=="Intention"))] <- results$b1_sd
	df_sigma1$mean[intersect(which(df_sigma1$parameter==value), which(df_sigma1$effect=="HS"))] <- results$b2_mean
	df_sigma1$sd[intersect(which(df_sigma1$parameter==value), which(df_sigma1$effect=="HS"))] <- results$b2_sd
	df_sigma1$mean[intersect(which(df_sigma1$parameter==value), which(df_sigma1$effect=="HS*Intention"))] <- results$b3_mean
	df_sigma1$sd[intersect(which(df_sigma1$parameter==value), which(df_sigma1$effect=="HS*Intention"))] <- results$b3_sd
	sig_sigma1$p_value[which(sig_sigma1$parameter==value)] <- list(c(results$p3))
}

df_sigma1$effect <- factor(df_sigma1$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_sigma1$mean) - 0.05
ymax <- max(df_sigma1$mean) + 0.05
# this produces Figure 4a
p_sigma1 <- ggplot(data=df_sigma1, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Accumulation noise (SD)") + ylab("Estimate") + ylim(ymin=ymin, ymax=ymax) + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 1), round(ymax, 1), 0.1)) + scale_x_continuous(breaks=para_set)


## varying HLP (habit learning parameter/rate)
para_set <- c(0, 0.025, 0.05, 0.1, 0.2)
df_HLP1 <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_HLP1 <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=value, maxStep=maxStep, threshold=threshold, sigma=sigma, theta=theta, mean_int=mean_int, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=sigma_error, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_HLP1$mean[intersect(which(df_HLP1$parameter==value), which(df_HLP1$effect=="Intention"))] <- results$b1_mean
	df_HLP1$sd[intersect(which(df_HLP1$parameter==value), which(df_HLP1$effect=="Intention"))] <- results$b1_sd
	df_HLP1$mean[intersect(which(df_HLP1$parameter==value), which(df_HLP1$effect=="HS"))] <- results$b2_mean
	df_HLP1$sd[intersect(which(df_HLP1$parameter==value), which(df_HLP1$effect=="HS"))] <- results$b2_sd
	df_HLP1$mean[intersect(which(df_HLP1$parameter==value), which(df_HLP1$effect=="HS*Intention"))] <- results$b3_mean
	df_HLP1$sd[intersect(which(df_HLP1$parameter==value), which(df_HLP1$effect=="HS*Intention"))] <- results$b3_sd
	sig_HLP1$p_value[which(sig_HLP1$parameter==value)] <- list(c(results$p3))
}

df_HLP1$effect <- factor(df_HLP1$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_HLP1$mean) - 0.05
ymax <- max(df_HLP1$mean) + 0.05
# this produces Figure 4b
p_HLP1 <- ggplot(data=df_HLP1, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Habit learning rate") + ylab("Estimate") + ylim(ymin=ymin, ymax=ymax) + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 1), round(ymax, 1), 0.1)) + scale_x_continuous(breaks=para_set)


## varying mean initial intention
para_set <- c(0.1, 0.3, 0.5, 0.7, 0.9)
df_mean_int1 <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_mean_int1 <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=HLP, maxStep=maxStep, threshold=threshold, sigma=sigma, theta=theta, mean_int=value, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=sigma_error, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_mean_int1$mean[intersect(which(df_mean_int1$parameter==value), which(df_mean_int1$effect=="Intention"))] <- results$b1_mean
	df_mean_int1$sd[intersect(which(df_mean_int1$parameter==value), which(df_mean_int1$effect=="Intention"))] <- results$b1_sd
	df_mean_int1$mean[intersect(which(df_mean_int1$parameter==value), which(df_mean_int1$effect=="HS"))] <- results$b2_mean
	df_mean_int1$sd[intersect(which(df_mean_int1$parameter==value), which(df_mean_int1$effect=="HS"))] <- results$b2_sd
	df_mean_int1$mean[intersect(which(df_mean_int1$parameter==value), which(df_mean_int1$effect=="HS*Intention"))] <- results$b3_mean
	df_mean_int1$sd[intersect(which(df_mean_int1$parameter==value), which(df_mean_int1$effect=="HS*Intention"))] <- results$b3_sd
	sig_mean_int1$p_value[which(sig_mean_int1$parameter==value)] <- list(c(results$p3))
}

df_mean_int1$effect <- factor(df_mean_int1$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_mean_int1$mean) - 0.05
ymax <- max(df_mean_int1$mean) + 0.05
# this produces Figure 4c
p_mean_int1 <- ggplot(data=df_mean_int1, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Initial intention (mean)") + ylab("Estimate") + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 1), round(ymax, 1), 0.1)) + scale_x_continuous(breaks=para_set)


## varying measurement error
para_set <- c(0, 0.1, 0.2, 0.3, 0.4)
df_sigma_error1 <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_sigma_error1 <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=HLP, maxStep=maxStep, threshold=threshold, sigma=sigma, theta=theta, mean_int=mean_int, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=value, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_sigma_error1$mean[intersect(which(df_sigma_error1$parameter==value), which(df_sigma_error1$effect=="Intention"))] <- results$b1_mean
	df_sigma_error1$sd[intersect(which(df_sigma_error1$parameter==value), which(df_sigma_error1$effect=="Intention"))] <- results$b1_sd
	df_sigma_error1$mean[intersect(which(df_sigma_error1$parameter==value), which(df_sigma_error1$effect=="HS"))] <- results$b2_mean
	df_sigma_error1$sd[intersect(which(df_sigma_error1$parameter==value), which(df_sigma_error1$effect=="HS"))] <- results$b2_sd
	df_sigma_error1$mean[intersect(which(df_sigma_error1$parameter==value), which(df_sigma_error1$effect=="HS*Intention"))] <- results$b3_mean
	df_sigma_error1$sd[intersect(which(df_sigma_error1$parameter==value), which(df_sigma_error1$effect=="HS*Intention"))] <- results$b3_sd
	sig_sigma_error1$p_value[which(sig_sigma_error1$parameter==value)] <- list(c(results$p3))
}

df_sigma_error1$effect <- factor(df_sigma_error1$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_sigma_error1$mean) - 0.05
ymax <- max(df_sigma_error1$mean) + 0.05
# this produces Figure 4d
p_sigma_error1 <- ggplot(data=df_sigma_error1, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Measurement error (SD)") + ylab("Estimate") + ylim(ymin=ymin, ymax=ymax) + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 1), round(ymax, 1), 0.1)) + scale_x_continuous(breaks=para_set)




### sensitivity analysis: testing the influences of other parameters when there is no habit-moderating mechanism
## this part produces the bottom-row in Figure 7 (plot for intention not included in the manuscript)
theta <- 0 # remove the mechanism

## varying accumulation noise
para_set <- c(0, 0.25, 0.5, 1, 2)
df_sigma2 <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_sigma2 <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=HLP, maxStep=maxStep, threshold=threshold, sigma=value, theta=theta, mean_int=mean_int, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=sigma_error, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_sigma2$mean[intersect(which(df_sigma2$parameter==value), which(df_sigma2$effect=="Intention"))] <- results$b1_mean
	df_sigma2$sd[intersect(which(df_sigma2$parameter==value), which(df_sigma2$effect=="Intention"))] <- results$b1_sd
	df_sigma2$mean[intersect(which(df_sigma2$parameter==value), which(df_sigma2$effect=="HS"))] <- results$b2_mean
	df_sigma2$sd[intersect(which(df_sigma2$parameter==value), which(df_sigma2$effect=="HS"))] <- results$b2_sd
	df_sigma2$mean[intersect(which(df_sigma2$parameter==value), which(df_sigma2$effect=="HS*Intention"))] <- results$b3_mean
	df_sigma2$sd[intersect(which(df_sigma2$parameter==value), which(df_sigma2$effect=="HS*Intention"))] <- results$b3_sd
	sig_sigma2$p_value[which(sig_sigma2$parameter==value)] <- list(c(results$p3))
}

df_sigma2$effect <- factor(df_sigma2$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_sigma2$mean) - 0.05
ymax <- max(df_sigma2$mean) + 0.05
# this produces Figure 5a
p_sigma2 <- ggplot(data=df_sigma2, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Accumulation noise (SD)") + ylab("Estimate") + ylim(ymin=ymin, ymax=ymax) + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 1), round(ymax, 1), 0.1)) + scale_x_continuous(breaks=para_set)


## varying HLP (habit learning parameter/rate)
para_set <- c(0, 0.025, 0.05, 0.1, 0.2)
df_HLP2 <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_HLP2 <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=value, maxStep=maxStep, threshold=threshold, sigma=sigma, theta=theta, mean_int=mean_int, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=sigma_error, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_HLP2$mean[intersect(which(df_HLP2$parameter==value), which(df_HLP2$effect=="Intention"))] <- results$b1_mean
	df_HLP2$sd[intersect(which(df_HLP2$parameter==value), which(df_HLP2$effect=="Intention"))] <- results$b1_sd
	df_HLP2$mean[intersect(which(df_HLP2$parameter==value), which(df_HLP2$effect=="HS"))] <- results$b2_mean
	df_HLP2$sd[intersect(which(df_HLP2$parameter==value), which(df_HLP2$effect=="HS"))] <- results$b2_sd
	df_HLP2$mean[intersect(which(df_HLP2$parameter==value), which(df_HLP2$effect=="HS*Intention"))] <- results$b3_mean
	df_HLP2$sd[intersect(which(df_HLP2$parameter==value), which(df_HLP2$effect=="HS*Intention"))] <- results$b3_sd
	sig_HLP2$p_value[which(sig_HLP2$parameter==value)] <- list(c(results$p3))
}

df_HLP2$effect <- factor(df_HLP2$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_HLP2$mean) - 0.05
ymax <- max(df_HLP2$mean) + 0.05
# this produces Figure 5b
p_HLP2 <- ggplot(data=df_HLP2, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Habit learning rate") + ylab("Estimate") + ylim(ymin=ymin, ymax=ymax) + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 1), round(ymax, 1), 0.1)) + scale_x_continuous(breaks=para_set)


## varying mean initial intention
para_set <- c(0.1, 0.3, 0.5, 0.7, 0.9)
df_mean_int2 <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_mean_int2 <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=HLP, maxStep=maxStep, threshold=threshold, sigma=sigma, theta=theta, mean_int=value, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=sigma_error, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_mean_int2$mean[intersect(which(df_mean_int2$parameter==value), which(df_mean_int2$effect=="Intention"))] <- results$b1_mean
	df_mean_int2$sd[intersect(which(df_mean_int2$parameter==value), which(df_mean_int2$effect=="Intention"))] <- results$b1_sd
	df_mean_int2$mean[intersect(which(df_mean_int2$parameter==value), which(df_mean_int2$effect=="HS"))] <- results$b2_mean
	df_mean_int2$sd[intersect(which(df_mean_int2$parameter==value), which(df_mean_int2$effect=="HS"))] <- results$b2_sd
	df_mean_int2$mean[intersect(which(df_mean_int2$parameter==value), which(df_mean_int2$effect=="HS*Intention"))] <- results$b3_mean
	df_mean_int2$sd[intersect(which(df_mean_int2$parameter==value), which(df_mean_int2$effect=="HS*Intention"))] <- results$b3_sd
	sig_mean_int2$p_value[which(sig_mean_int2$parameter==value)] <- list(c(results$p3))
}

df_mean_int2$effect <- factor(df_mean_int2$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_mean_int2$mean) - 0.05
ymax <- max(df_mean_int2$mean) + 0.05
# this produces Figure 5c
p_mean_int2 <- ggplot(data=df_mean_int2, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Initial intention (mean)") + ylab("Estimate") + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 1), round(ymax, 1), 0.1)) + scale_x_continuous(breaks=para_set)



## varying measurement error
para_set <- c(0, 0.1, 0.2, 0.3, 0.4)
df_sigma_error2 <- data.frame(parameter=rep(para_set, 3), effect=c(rep("Intention", length(para_set)), rep("HS", length(para_set)), rep("HS*Intention", length(para_set))), mean=rep(NA, 3*length(para_set)), sd=rep(NA, 3*length(para_set)))
sig_sigma_error2 <- data.frame(parameter=para_set, p_value=rep(NA, length(para_set)))
for (value in para_set) {
	print (value)
	results <- getResultsCondition(n_iter=n_iter, n_ppn=n_ppn, n_day=n_day, n_week=n_week, HLP=HLP, maxStep=maxStep, threshold=threshold, sigma=sigma, theta=theta, mean_int=mean_int, sd_int=sd_int,
		mean_HS_start=mean_HS_start, sd_HS_start=sd_HS_start, sigma_error=value, sigma_HS=sigma_HS, mean_hinder=mean_hinder, sd_hinder=sd_hinder) 
	df_sigma_error2$mean[intersect(which(df_sigma_error2$parameter==value), which(df_sigma_error2$effect=="Intention"))] <- results$b1_mean
	df_sigma_error2$sd[intersect(which(df_sigma_error2$parameter==value), which(df_sigma_error2$effect=="Intention"))] <- results$b1_sd
	df_sigma_error2$mean[intersect(which(df_sigma_error2$parameter==value), which(df_sigma_error2$effect=="HS"))] <- results$b2_mean
	df_sigma_error2$sd[intersect(which(df_sigma_error2$parameter==value), which(df_sigma_error2$effect=="HS"))] <- results$b2_sd
	df_sigma_error2$mean[intersect(which(df_sigma_error2$parameter==value), which(df_sigma_error2$effect=="HS*Intention"))] <- results$b3_mean
	df_sigma_error2$sd[intersect(which(df_sigma_error2$parameter==value), which(df_sigma_error2$effect=="HS*Intention"))] <- results$b3_sd
	sig_sigma_error2$p_value[which(sig_sigma_error2$parameter==value)] <- list(c(results$p3))
}

df_sigma_error2$effect <- factor(df_sigma_error2$effect, levels=c("Intention", "HS", "HS*Intention"))
range <- para_set[length(para_set)] - para_set[1]
width_errorbar <- range / 40
ymin <- min(df_sigma_error2$mean) - 0.05
ymax <- max(df_sigma_error2$mean) + 0.05
# this produces Figure 5d
p_sigma_error2 <- ggplot(data=df_sigma_error2, aes(x=parameter, y=mean, group=effect, color=effect, shape=effect)) + geom_point(size=point_size) + geom_line(linewidth=linewidth) + geom_errorbar(aes(x=parameter, ymin=mean-sd, ymax=mean+sd), width=width_errorbar, linewidth=linewidth) +
 xlab("Measurement error (SD)") + ylab("Estimate") + ylim(ymin=ymin, ymax=ymax) + geom_hline(yintercept=0, linetype="dashed") + theme_bw() +
 theme(axis.title=element_text(size=text_size), axis.text.x = element_text(size=text_size), axis.text.y = element_text(size=text_size), axis.line = element_line(colour = "black")) + 
	theme(legend.text=element_text(size=text_size), legend.title=element_blank(), legend.position="bottom") +
	theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x=unit(2, "lines")) + 
	theme(strip.background = element_blank(), strip.text.x = element_text(size=text_size)) + scale_y_continuous(limits=c(ymin, ymax), breaks=seq(round(ymin, 1), round(ymax, 1), 0.1)) + scale_x_continuous(breaks=para_set)


### save all result data
write.table(df_theta, "df_theta.csv", sep=";", dec=",", row.names=FALSE)
write.table(df_sigma1, "df_sigma1.csv", sep=";", dec=",", row.names=FALSE)
write.table(df_sigma2, "df_sigma2.csv", sep=";", dec=",", row.names=FALSE)
write.table(df_HLP1, "df_HLP1.csv", sep=";", dec=",", row.names=FALSE)
write.table(df_HLP2, "df_HLP2.csv", sep=";", dec=",", row.names=FALSE)
write.table(df_mean_int1, "df_mean_int1.csv", sep=";", dec=",", row.names=FALSE)
write.table(df_mean_int2, "df_mean_int2.csv", sep=";", dec=",", row.names=FALSE)
write.table(df_sigma_error1, "df_sigma_error1.csv", sep=";", dec=",", row.names=FALSE)
write.table(df_sigma_error2, "df_sigma_error2.csv", sep=";", dec=",", row.names=FALSE)

sig_theta$p_value <- as.character(sig_theta$p_value)
sig_sigma1$p_value <- as.character(sig_sigma1$p_value)
sig_sigma2$p_value <- as.character(sig_sigma2$p_value)
sig_HLP1$p_value <- as.character(sig_HLP1$p_value)
sig_HLP2$p_value <- as.character(sig_HLP2$p_value)
sig_mean_int1$p_value <- as.character(sig_mean_int1$p_value)
sig_mean_int2$p_value <- as.character(sig_mean_int2$p_value)
sig_sigma_error1$p_value <- as.character(sig_sigma_error1$p_value)
sig_sigma_error2$p_value <- as.character(sig_sigma_error2$p_value)

write.table(sig_theta, "sig_theta.csv", sep=";", dec=",", row.names=FALSE)
write.table(sig_sigma1, "sig_sigma1.csv", sep=";", dec=",", row.names=FALSE)
write.table(sig_sigma2, "sig_sigma2.csv", sep=";", dec=",", row.names=FALSE)
write.table(sig_HLP1, "sig_HLP1.csv", sep=";", dec=",", row.names=FALSE)
write.table(sig_HLP2, "sig_HLP2.csv", sep=";", dec=",", row.names=FALSE)
write.table(sig_mean_int1, "sig_mean_int1.csv", sep=";", dec=",", row.names=FALSE)
write.table(sig_mean_int2, "sig_mean_int2.csv", sep=";", dec=",", row.names=FALSE)
write.table(sig_sigma_error1, "sig_sigma_error1.csv", sep=";", dec=",", row.names=FALSE)
write.table(sig_sigma_error2, "sig_sigma_error2.csv", sep=";", dec=",", row.names=FALSE)


### save all plots
tiff(filename = "theta.tiff", width = 2400, height = 1600, units = "px", res = 300)
print(p_theta)
graphics.off()

tiff(filename = "sigma1.tiff", width = 1400, height = 1200, units = "px", res = 300)
print(p_sigma1)
graphics.off()

tiff(filename = "sigma2.tiff", width = 1400, height = 1200, units = "px", res = 300)
print(p_sigma2)
graphics.off()

tiff(filename = "HLP1.tiff", width = 1400, height = 1200, units = "px", res = 300)
print(p_HLP1)
graphics.off()

tiff(filename = "HLP2.tiff", width = 1400, height = 1200, units = "px", res = 300)
print(p_HLP2)
graphics.off()

tiff(filename = "mean_int1.tiff", width = 1400, height = 1200, units = "px", res = 300)
print(p_mean_int1)
graphics.off()

tiff(filename = "mean_int2.tiff", width = 1400, height = 1200, units = "px", res = 300)
print(p_mean_int2)
graphics.off()

tiff(filename = "sigma_error1.tiff", width = 1400, height = 1200, units = "px", res = 300)
print(p_sigma_error1)
graphics.off()

tiff(filename = "sigma_error2.tiff", width = 1400, height = 1200, units = "px", res = 300)
print(p_sigma_error2)
graphics.off()


parallel::stopCluster(cl = my.cluster)
end_time <- Sys.time()
duration <- end_time - start_time