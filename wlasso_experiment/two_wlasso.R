# This script deconstruct the function in WLasso to understand the method.

# Libraries
library(MASS)
library(genlasso)
library(corrplot)
library(WLasso)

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

# Step 1: Estimating Sigma

# Step 1.1. Using the package

# Use the function
sigma_wlasso_package <- Sigma_Estimation(X)
# Extract block values
sigma_wlasso_package$alpha
# Inspect the result
corrplot(
  sigma_wlasso_package$mat,  # add $mat to inspect the altered matrix
  method = "color"
)

# Step 1.2. Manually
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
# Notice that we use sigma_sample directly from the sample
M1 <- sigma_sample[group1, group1, drop = FALSE] # contains correlations within group 1
M2 <- sigma_sample[group2, group2, drop = FALSE] # contains correlations within group 2
M3 <- sigma_sample[group1, group2, drop = FALSE] # correlations between groups 1 and 2

# Estimate correlations
alpha1 <- mean(M1 - diag(diag(M1))) # correlation in group 1 ("active")
alpha3 <- mean(M2 - diag(diag(M2))) # correlation in group 2 ("non-active")
alpha2 <- mean(M3) # correlation between active and non-active, no 1s on diagonal

# Inspect estimates
c(alpha1, alpha2, alpha3) # we get the same as the function!

# Construct the final matrix
sigma_wlasso_manual <- matrix(alpha2, nrow = p, ncol = p) # fill out the entire matrix with alpha2

sigma_wlasso_manual[group1, group1] <- alpha1
sigma_wlasso_manual[group2, group2] <- alpha3
diag(sigma_wlasso_manual) <- 1

# Inspect
corrplot(sigma_wlasso_manual,
         method="color")

# Inspect difference
max(abs(sigma_wlasso_manual - sigma_wlasso_package$mat))
all.equal(sigma_wlasso_manual, sigma_wlasso_package$mat)


# Step 2: Eigendecomposition and Whitening the design matrix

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

# Step 3: Fit the generalized lasso

# Fit the generalized lasso by multiplying the penalty by sigma_inv_sqrt
fit_genlasso <- genlasso(
  y = y,
  X = X_tilde,
  D = sigma_inv_sqrt
)

# Inspect the lambdas computed by genlasso
lambda_grid <- fit_genlasso$lambda
length(lambda_grid)

# Step 4: Thresholding Procedure

# Example choosing one lambda
# Choose one lambda from the generalized Lasso path
i <- 10
lambda_selected <- lambda_grid[i]
lambda_selected

# Extract coefficients corresponding to this lambda
beta_tilde <- fit_genlasso$beta[, i]
beta_tilde

# Sort coefficients by absolute magnitude
beta_tilde_sort <- sort(abs(beta_tilde), decreasing = TRUE)
beta_tilde_sort

# We will use top thresh directly from the package and then check manually
# Threshold at K = 5
beta_top_5 <- top_thresh(
  x = beta_tilde,
  thresh = 5,
  sorted_vect = beta_tilde_sort
)

# Threshold at K = 10
beta_top_10 <- top_thresh(
  x = beta_tilde,
  thresh = 10,
  sorted_vect = beta_tilde_sort
)

# Check number of coefficients greater than the Kth coefficient (4 and 9)
sum(abs(beta_tilde) > beta_tilde_sort[5])
sum(abs(beta_tilde) > beta_tilde_sort[10])

# K = 10
yhat_10 <- as.matrix(X_tilde %*% beta_top_10) # fitted value for every observation
residuals_10 <- sweep(yhat_10, 1, y) # residual for every observation
mse_top_10 <- colMeans(residuals_10^2) # mean of squared residuals

# K = 5
yhat_5 <- as.matrix(X_tilde %*% beta_top_5)
residuals_5 <- sweep(yhat_5, 1, y)
mse_top_5 <- colMeans(residuals_5^2)
mse_top_5

# Take their ratio
ratio_mse <- round(mse_top_10 / mse_top_5, 6)
ratio_mse

# Compare to gamma = 0.95
ratio_mse >= 0.95
# So the optimal K is 5
opt_top <- 5

# Optimal beta tilde with K=5
beta_tilde_opt <- top_thresh(x = beta_tilde, 
                             thresh = opt_top, 
                             sorted_vect = beta_tilde_sort)

# Return beta to the original space
beta_final_K <- sigma_inv_sqrt %*% beta_tilde_opt
beta_final_K

# Second thresholding (M)

# Sort the coefficients in the original space
beta_sort <- sort(abs(beta_final_K), decreasing = TRUE)

# Apply the top function, we compare M=5 and M=10
# M = 15
beta_M15 <- top(
  x = beta_final_K,
  thresh = 15,
  sorted_vect = beta_sort
)

# M = 10
beta_M10 <- top(
  x = beta_final_K,
  thresh = 10,
  sorted_vect = beta_sort
)

# Next we look at predictions and MSE
# K = 10
yhat_10 <- as.matrix(X %*% beta_M10) # fitted value for every observation
residuals_10 <- sweep(yhat_10, 1, y) # residual for every observation
mse_top_10 <- colMeans(residuals_10^2) # mean of squared residuals
mse_top_10

# K = 15
yhat_15 <- as.matrix(X %*% beta_M15)
residuals_15 <- sweep(yhat_5, 1, y)
mse_top_15 <- colMeans(residuals_5^2)
mse_top_15

# Ratio
ratio_M <- round(mse_top_15 / mse_top_10, 6)
ratio_M
ratio_M >= 0.95
# Since this is TRUE we choose 10!
M_hat <- 10


# Final coefficients for our chosen lambda
beta_final <- top(x = beta_final_K,
                  thresh = M_hat,
                  sorted_vect = beta_sort)



# Inspect final coefficients
beta_final
# Number of selected predictors
sum(beta_final != 0)

# Now, we repeat this for all lambda!!









