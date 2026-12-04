rm(list = ls())
gc(reset = TRUE)

# library
library(data.table)
library(qs)


# From Server
args <- (commandArgs(trailingOnly = TRUE))
print(args)

# ID
ID <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
# print ID
print(paste0("ID: ", ID))

# Scenario
scenario <- floor((ID - 1) / 100) + 1
# based on Scenario, get parameters value
params <- fread("params.csv")

# Parameters
prevalence <- params[scenario, prevalence]
covariate_effect <- params[scenario, covariate]
# Sens/Spec
# sens1, sens2, spec1, spec2
a0 <- c()
a0[1] <- params[scenario, sens_1]
a0[2] <- params[scenario, sens_2]
a0[3] <- params[scenario, spec_1]
a0[4] <- params[scenario, spec_2]


###########################
### Simulate some data  ###
###########################

# n = sample size
# p = number of covariates in PTB health model
n <- 50000
p <- 2

# Each X = intercept + random N(0,1)
X <- cbind(1, matrix(rnorm(n * (p - 1), 0, 1), ncol = p - 1))
beta.true <- c(log(prevalence / (1 - prevalence)), covariate_effect)


# Calculate probabiliy and simulate true Y
prob.true <- 1 / (1 + exp(-X %*% beta.true))
y.true <- rbinom(n, 1, prob.true)


# Covariates for sensitivity and specificity (on logit scale)
# ds = number of covriates for each sens/spec parameter
ds <- c(1, 1, 1, 1)
p_Z <- 2
Z <- cbind(1, matrix(rnorm(n * (p - 1), 0, 1), ncol = p_Z - 1))
Z_sens1 <- matrix(Z[, 1:ds[1]])
Z_sens2 <- matrix(Z[, 1:ds[2]])
Z_spec1 <- matrix(Z[, 1:ds[3]])
Z_spec2 <- matrix(Z[, 1:ds[4]])

# Intercept is the average logit rate
alpha_sens1.true <- runif(ds[1], -.2, 2)
alpha_sens1.true[1] <- log(a0[1] / (1 - a0[1]))
alpha_sens2.true <- runif(ds[2], -.2, 2)
alpha_sens2.true[1] <- log(a0[2] / (1 - a0[2]))
alpha_spec1.true <- runif(ds[3], -.2, 2)
alpha_spec1.true[1] <- log(a0[3] / (1 - a0[3]))
alpha_spec2.true <- runif(ds[4], -.2, 2)
alpha_spec2.true[1] <- log(a0[4] / (1 - a0[4]))

# Calculate individual sens/spec
sens1.true <- 1 / (1 + exp(-Z_sens1 %*% alpha_sens1.true))
sens2.true <- 1 / (1 + exp(-Z_sens2 %*% alpha_sens2.true))
spec1.true <- 1 / (1 + exp(-Z_spec1 %*% alpha_spec1.true))
spec2.true <- 1 / (1 + exp(-Z_spec2 %*% alpha_spec2.true))


# Simulate Y1 and Y2, the error-prone data
p1.true <- y.true * sens1.true + (1 - y.true) * (1 - spec1.true)
p2.true <- y.true * sens2.true + (1 - y.true) * (1 - spec2.true)

y1 <- rbinom(n, 1, p1.true)
y2 <- rbinom(n, 1, p2.true)

# Get coefficients estimate, using error prone outcome
Y1.est <- summary(glm(y1 ~ X - 1, family = "binomial"))$coef
Y2.est <- summary(glm(y2 ~ X - 1, family = "binomial"))$coef
# to be saved
Y1.est.save <- cbind(coefficients = c("beta0", "beta1"), Y1.est[, c("Estimate", "Std. Error")], truth = c(beta.true), scenario = scenario, ID = ID)
Y2.est.save <- cbind(coefficients = c("beta0", "beta1"), Y2.est[, c("Estimate", "Std. Error")], truth = c(beta.true), scenario = scenario, ID = ID)

qsave(Y1.est.save, paste0("results1/Y1/", ID, ".qs"))
qsave(Y2.est.save, paste0("results1/Y2/", ID, ".qs"))



#################
### Run MCMC  ###
#################
n.iter <- 25000
n.thin <- 4
n.burn <- 5000
n.check <- 100

source("code/MCMC Function.R")

fit <- MCMC.fcn(
    y1 = y1, y2 = y2, X = X,
    Z_sens1 = Z_sens1, Z_sens2 = Z_sens2, Z_spec1 = Z_spec1, Z_spec2 = Z_spec2,
    n.iter = n.iter, n.thin = n.thin, n.burn = n.burn, n.check = n.check
)






########################
### Examine Results  ###
########################

# Acceptance rate
fit$MH_Acc


# Combine posterior samples
# post.samp = cbind (fit$beta, fit$alpha_sens1, fit$alpha_sens2, fit$alpha_spec1, fit$alpha_spec2)
# colnames(post.samp) = c(paste0("beta[", 1:ncol(fit$beta), "]"),
#                        paste0("alpha_sens1[", 1:ncol(fit$alpha_sens1), "]"),
#                        paste0("alpha_sens2[", 1:ncol(fit$alpha_sens2), "]"),
#                        paste0("alpha_spec1[", 1:ncol(fit$alpha_spec1), "]"),
#                        paste0("alpha_spec2[", 1:ncol(fit$alpha_spec2), "]") )
# post.samp = post.samp[-burn.rm,]
# Calculate posterior estimates
results <- cbind(rbind(fit$beta.summary, fit$alphas.summary),
    truth = c(beta.true, alpha_sens1.true, alpha_sens2.true, alpha_spec1.true, alpha_spec2.true), scenario = scenario, ID = ID
)

qsave(results, paste0("results1/Y3/", ID, ".qs"))

# Run Time
fit$run.time
