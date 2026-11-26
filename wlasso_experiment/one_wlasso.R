# This script aims to reproduce the WLasso method, on a small simulated dataset.
# Author: Mariana Garcia Mejia

# Load libraries
library(MASS)
library(corrplot)
library(WLasso)
library(genlasso)

#### Part 1: Dataset simulation ####
# Seed for reproducibility
set.seed(123)

# Dimensions
n <- 50 # 5 observations (in the paper they do n=50 and p=100 so we scale it down).
p <- 100 # predictors 

# True coefficients
beta <- rep(0, p) # create the predictor matrix

# First 10 predictors are active
S <- 1:10
s <- length(S) # save number of active predictors
beta[S] <- 2 # active predictors have a value of two, the rest zero.

# Correlation parameters
a1 <- 0.3
a2 <- 0.5
a3 <- 0.7

# Construct correlation matrix
R11 <- matrix(a1, s, s)
diag(R11) <- 1

R12 <- matrix(a2, s, p - s)

R22 <- matrix(a3, p - s, p - s)
diag(R22) <- 1

# Bind to create the population correlation matrix
R <- rbind(
  cbind(R11, R12),
  cbind(t(R12), R22)
)


# Generate design matrix
X <- MASS::mvrnorm(
  n = n, # sample 55 observations
  mu = rep(0, p), # each predictor will have mean zero
  Sigma = R # use the correlation matrix
)

# Generate response
epsilon <- rnorm(n) # normal errors
y <- as.vector(X %*% beta + epsilon) # response matrix

# Inspect results
beta
R
round(X, 3)
round(y, 3)

# Check the design matrix
sigma_sample <- cor(X)
# Plot correlation matrix
corrplot(
  sigma_sample, # change for R to see population matrix
  method = "color"
)

#### Part 2: Estimating Sigma ####

# Part 2.1: Using the Package
sigma_wlasso_package <- Sigma_Estimation(X) # use function directly from the package

# Inspect the result
corrplot(
  sigma_wlasso_package$mat,  # add $mat to inspect the altered matrix
  method = "color"
)

# inspect the correlations of the block structure and the estimated matrix
sigma_wlasso_package$alpha
round(sigma_wlasso_package$mat, 2)

# Check mean correlations for extra comparison!
# Correlation matrices
cor_before <- cor(X)
cor_after <- cor(X_tilde)

# Average absolute off-diagonal correlations
mean(abs(cor_before[upper.tri(cor_before)]))
mean(abs(cor_after[upper.tri(cor_after)]))

# Part 2.2: Manually

# Sample correlation matrix
sigma_sample <- cor(X)

# First: they use hierarchical clustering to divide the predictors into active/inactive.
dist_cor <- dist(sigma_sample)
fit_clust <- hclust(dist_cor)
# Divide predictors into two groups
groups <- cutree(fit_clust, k = 2)
# Inspect the groups
groups

# Estimated groups
group1 <- which(groups == 1)
group2 <- which(groups == 2)

# Inspect the predictors in each group
group1
group2

# Extract correlation blocks
# Notice that we use matrix_cor directly from the sample
M1 <- matrix_cor[group1, group1, drop = FALSE] # contains correlations within group 1
M2 <- matrix_cor[group2, group2, drop = FALSE] # contains correlations within group 2
M3 <- matrix_cor[group1, group2, drop = FALSE] # correlations between groups 1 and 2

# Estimate correlations
alpha1 <- mean(M1[row(M1) != col(M1)]) # correlation in group 1 ("active")
alpha3 <- mean(M2[row(M2) != col(M2)]) # correlation in group 2 ("non-active")
alpha2 <- mean(M3) # correlation between active and non-active, no 1s on diagonal

# Inspect estimates
c(alpha1, alpha2, alpha3) # we get the same as the function!

# Construct the final matrix
R_hat <- matrix(alpha2, nrow = p, ncol = p) # fill out the entire matrix with alpha2

R_hat[group1, group1] <- alpha1
R_hat[group2, group2] <- alpha3
diag(R_hat) <- 1

corrplot(R_hat,
         method="color")

#### Part 3: Model transformation ####

# Eigendecomposition of the correlation matrix
# We use the correlation matrix returned by the function (post hierarchical clustering)
eig <- eigen(sigma_wlasso_package$mat)

# Store the eigenvectors and eigen values
U <- eig$vectors # matrix with eigenvector columns
D <- eig$values # diagonal matrix with eigenvalues

# Calculate sigma^(-1/2)
sigma_inv_sqrt <- U %*% diag(1 / sqrt(D)) %*% t(U)
round(sigma_inv_sqrt,2)

# Whiten the predictor matrix
X_tilde <- X %*% sigma_inv_sqrt
round(X_tilde, 3)

# Check the whitened correlation matrix
corrplot(
  cor(X_tilde), 
  method = "color"
)

#### Part 4: Fit the Lasso on the modified model ####

# Fit the generalized lasso by multiplying the penalty by sigma_inv_sqrt
fit_genlasso <- genlasso(
  y = y,
  X = X_tilde,
  D = sigma_inv_sqrt
)

# Inspect the lambdas computed by genlasso
lambda_grid <- fit_genlasso$lambda
length(lambda_grid)

# Since X tilde has p > n, it is not full rank, so we get this Warning: 
# In genlasso(y = y, X = X_tilde, D = sigma_inv_sqrt):
# Adding a small ridge penalty (multiplier 0.0001), because X has more columns than rows.
# It still runs but they add a small Ridge penalty; this is the same the authors use.

#### Part 5: First Thresholding Step

# Part 5.1: Example
# Select a random lambda
lambda_selected <- lambda_grid[10]
lambda_selected
# Extract the betas associated with this lambda
beta_tilde_0 <- as.vector(
  coef(fit_genlasso, lambda = lambda_selected)$beta)
# Inspect the coefficients
beta_tilde_0

# Next, we order the coefficients by absolute value, and retain the values of K largest
K <- 5 # start with K = 5
K
# Order coefficients from largest to smallest absolute value
ordered_indices <- order(abs(beta_tilde_0), decreasing = TRUE)
ordered_indices

# Select the indices of the K largest coefficients
top_K <- ordered_indices[1:K]

# Inspect
top_K
beta_tilde_0[top_K]

# Store the K-th largest absolute coefficient
threshold <- abs(beta_tilde_0[ordered_indices[K]])
threshold

# Start with the threshold value in every position
beta_tilde_K <- rep(threshold, length(beta_tilde_0))
beta_tilde_K

# Keep the original coefficients for the K largest
beta_tilde_K[top_K] <- beta_tilde_0[top_K]
beta_tilde_K

# Inspect
beta_tilde_K

# Check
beta_tilde_K[top_K[1]]
beta_tilde_K[top_K[2]]
beta_tilde_K[top_K[3]]
beta_tilde_K[top_K[4]]
beta_tilde_K[top_K[5]]

# Next, we calculate the MSE for this K:

# Predictions
y_hat <- X_tilde %*% beta_tilde_K

# Residual sum of squares
MSE_K <- sum((y - y_hat)^2)
MSE_K

# Part 5.2: For loop for the first thresholding step

# Order coefficients by absolute value (we only need to do this once for each lambda)
# Fix gamma (for now)
gamma <- 0.95

# Order coefficients by absolute value (we do this once for each lambda)
ordered_indices <- order(abs(beta_tilde_0), decreasing = TRUE)

# Store MSE values in a vector to double check afterwards
MSE_values <- numeric(p)

for (K in 1:p) {
  
  # Select the K largest coefficients
  top_K <- ordered_indices[1:K]
  
  # Find the K-th largest absolute coefficient
  threshold <- abs(beta_tilde_0[ordered_indices[K]])
  
  # Construct thresholded vector
  beta_tilde_K <- rep(threshold, p)
  beta_tilde_K[top_K] <- beta_tilde_0[top_K]
  
  # Calculate MSE
  y_hat <- X_tilde %*% beta_tilde_K
  MSE_values[K] <- sum((y - y_hat)^2)
  
  # Compare MSE(K) with MSE(K-1)
  if (K > 1) {
    
    ratio <- MSE_values[K] / MSE_values[K - 1]
    
    if (ratio >= gamma) {
      K_hat <- K - 1
      break
    }
  }
}

# If the stopping criterion was never satisfied
if (K == p && (K == 1 || MSE_values[p] / MSE_values[p - 1] < gamma)) {
  K_hat <- p
}

K_hat

# Reconstruct the thresholded coefficient vector using K_hat
# Select the K_hat largest coefficients
top_K_hat <- ordered_indices[1:K_hat]
# Find the K_hat-th largest absolute coefficient
threshold_hat <- abs(beta_tilde_0[ordered_indices[K_hat]])
# Construct the thresholded vector by repeating the threshold everywhere
beta_tilde_K_hat <- rep(threshold_hat, p)
# Preserve the K_hat largest coefficients
beta_tilde_K_hat[top_K_hat] <- beta_tilde_0[top_K_hat]
# Inspect
beta_tilde_K_hat


