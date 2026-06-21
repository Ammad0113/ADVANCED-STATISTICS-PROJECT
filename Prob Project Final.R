
head(data1)

summary(data1)


colnames(data1)

selected_data <- data1[, c("Inflation..", 
                           "Broad.Money.Supply...Billions..", 
                           "Crude.Oil.Prices", 
                           "Imports...millions.USD..")]



selected_data <- data1[, c("Inflation..", 
                           "Broad.Money.Supply...Billions..", 
                           "Crude.Oil.Prices", 
                           "Imports...millions.USD..", 
                           "Exchange.Rate...PKR...USD..", 
                           "unemployement...percentage..")]

#Converting all columns to numeric.
selected_data <- data.frame(lapply(selected_data, function(x) {
  if (is.factor(x) || is.character(x)) {
    as.numeric(gsub(",", "", x))  
  } else {
    as.numeric(x)
  }
}))

# Standardize.
standardized_data <- scale(selected_data)


head(standardized_data)


#Removing Outliers
remove_outliers <- function(data, columns) {
  for (col in columns) {
    qnt <- quantile(data[[col]], probs=c(.25, .75), na.rm = TRUE)
    iqr <- IQR(data[[col]], na.rm = TRUE)
    lower <- qnt[1] - 1.5*iqr
    upper <- qnt[2] + 1.5*iqr
    
    data <- data[data[[col]] >= lower & data[[col]] <= upper, ]
  }
  return(data)
}


selected_data <- data.frame(
  Inflation = as.numeric(gsub(",", "", data1$Inflation..)),
  BroadMoney = as.numeric(gsub(",", "", data1$Broad.Money.Supply...Billions..)),
  OilPrices = as.numeric(data1$Crude.Oil.Prices),
  Imports = as.numeric(gsub(",", "", data1$Imports...millions.USD..)),
  ExchangeRate = as.numeric(data1$Exchange.Rate...PKR...USD..),
  Unemployment = as.numeric(data1$unemployement...percentage..)
)


selected_data <- remove_outliers(selected_data, c("BroadMoney", "OilPrices", "Imports", 
                                                  "ExchangeRate", "Unemployment"))

y <- selected_data$Inflation
X <- as.matrix(selected_data[, -1])





#Box and Whisker Plot.
boxplot(standardized_data,
        main = "Standardized Boxplots for Economic Indicators",
        col = c("lightblue", "lightgreen", "lightcoral", "lightyellow", "lightgray", "lightpink"),
        names = c("Inflation", "Broad Money", "Oil Prices", "Imports", "Exchange Rate", "Unemployment"),
        ylab = "Standardized Values")
colnames(selected_data) <- c("Inflation", "Broad Money", "Oil Prices", "Imports", "Exchange Rate", "Unemployment")

#Scatter Plot
pairs(selected_data,
      main = "Scatter Plot Matrix of Economic Indicators",
      pch = 19,         # Solid circles
      col = "steelblue")


#Correlation Matrix
cor_matrix <- cor(selected_data, use = "complete.obs")
print("Correlation Matrix:")
print(cor_matrix)

#-----------------------------------------------------------------------------------

sel <- data1[, c("Inflation..", "Broad.Money.Supply...Billions..",
                 "Crude.Oil.Prices", "Imports...millions.USD..",
                 "Exchange.Rate...PKR...USD..", "unemployement...percentage..")]

colnames(sel) <- c("Inflation", "BroadMoney", "OilPrices",
                   "Imports", "ExchangeRate", "Unemployment")

#Converting to time series
inflation_ts <- ts(data1$Inflation.., start = 1989, frequency = 1)

#Difference the series to make it stationary
diff_inflation <- diff(inflation_ts)

#Fit ARIMA model without external regressors
model_arima <- arima(diff_inflation, order = c(1, 0, 1))


summary(model_arima)

#Predictions(next 15 years)
pred <- predict(model_arima, n.ahead = 15)$pred

#Residuals
resid <- residuals(model_arima)

#R-squared calculation
rss <- sum(resid^2)
tss <- sum((diff_inflation - mean(diff_inflation))^2)
r2 <- 1 - rss / tss

#Print results
cat("ARIMA Model — R²:", round(r2, 4), "\n")
cat("Coefficients:\n")
print(round(coef(model_arima), 4))

#Plots
par(mfrow = c(1, 3))  # 3 plots side by side

#Original Inflation Time Series
plot(inflation_ts, main = "Original Inflation Time Series", 
     ylab = "Inflation", col = "blue", lwd = 2)

#Differenced (Stationary) Series
plot(diff_inflation, main = "Differenced Inflation Series", 
     ylab = "Diff Inflation", col = "darkgreen", lwd = 2)


#Create a time index for actual values
time_index <- 1:length(diff_inflation)

# Create a new time index for the predicted values (next 15 years)
pred_time_index <- (length(diff_inflation) + 1):(length(diff_inflation) + 15)

#Create the predicted series by appending the predicted values to the differenced series
predicted_series <- c(diff_inflation, pred)

#Actual vs Predicted
plot(time_index, diff_inflation, type = "l", col = "blue", lwd = 2, 
     main = "Actual vs Predicted (Differenced Inflation)", ylab = "Differenced Inflation", 
     xlab = "Time Index", xlim = c(1, length(diff_inflation) + 15), ylim = range(c(diff_inflation, pred)))

#Add predicted values to the plot(red line)
lines(pred_time_index, pred, col = "red", lwd = 2)

#Add a vertical line where the prediction starts
abline(v = length(diff_inflation), col = "gray", lty = 2)

#Legend
legend("topleft", legend = c("Actual", "Predicted"), col = c("blue", "red"),
       lty = 1, lwd = 2)




#-----------------------------------------------------------------------------------------------
#RIDGE Model



sel <- data1[, c("Inflation..", 
                 "Broad.Money.Supply...Billions..", 
                 "Crude.Oil.Prices", 
                 "Imports...millions.USD..", 
                 "Exchange.Rate...PKR...USD..", 
                 "unemployement...percentage..")]

#Renaming
colnames(sel) <- c("Inflation", "BroadMoney", "OilPrices", 
                   "Imports", "ExchangeRate", "Unemployment")

#Prepare response and predictor matrix
y_real <- sel$Inflation
X_real <- as.matrix(sel[, c("BroadMoney","OilPrices",
                            "Imports","ExchangeRate","Unemployment")])



#Ridge Regression Function
ridge_regression <- function(X, y, lambda) {
  #Standardize predictors and center response
  X_scaled <- scale(X)
  X_means <- attr(X_scaled, "scaled:center")
  X_sds <- attr(X_scaled, "scaled:scale")
  y_mean <- mean(y)
  y_centered <- y - y_mean
  
  
  #Add small constant to diagonal for numerical stability
  I_p <- diag(ncol(X_scaled))
  XtX <- crossprod(X_scaled)
  
  #Solve using QR decomposition
  QR <- qr(XtX + lambda * I_p)
  beta <- qr.coef(QR, crossprod(X_scaled, y_centered))
  
#Transform coefficients back to original scale
  beta_orig <- beta / X_sds
  intercept <- y_mean - sum(X_means * beta_orig)
  
  #Calculate effective degrees of freedom
  H <- X_scaled %*% solve(XtX + lambda * I_p) %*% t(X_scaled)
  df <- sum(diag(H))
  
  return(list(
    intercept = intercept,
    coefficients = as.vector(beta_orig),
    scaled_coefficients = as.vector(beta),
    df = df
  ))
}

#Cross-Validation Function
ridge_cv <- function(X, y, k = 10, lambda_seq = NULL, n_lambda = 100) {
  n <- nrow(X)
  
#Generate lambda sequence
  if (is.null(lambda_seq)) {
    X_scaled <- scale(X)
    y_centered <- y - mean(y)
    lambda_max <- max(abs(crossprod(X_scaled, y_centered))) / n
    lambda_seq <- exp(seq(log(1e-4), log(lambda_max), length.out = n_lambda))
  }
  
  #Create folds
  folds <- sample(rep(1:k, length.out = n))
  mse_matrix <- matrix(NA, k, length(lambda_seq))
  
  for (fold in 1:k) {
    #Train-test split
    test_ind <- which(folds == fold)
    X_train <- X[-test_ind, , drop = FALSE]
    y_train <- y[-test_ind]
    X_test <- X[test_ind, , drop = FALSE]
    y_test <- y[test_ind]
    
    #Standardize training data
    X_train_scaled <- scale(X_train)
    X_train_means <- attr(X_train_scaled, "scaled:center")
    X_train_sds <- attr(X_train_scaled, "scaled:scale")
    y_train_mean <- mean(y_train)
    
    for (i in seq_along(lambda_seq)) {
      # Fit model
      model <- ridge_regression(X_train, y_train, lambda_seq[i])
      
      # Standardize test data using training parameters
      X_test_scaled <- scale(X_test, 
                             center = X_train_means, 
                             scale = X_train_sds)
      
      #Make predictions
      y_pred <- model$intercept + X_test_scaled %*% model$scaled_coefficients
      mse_matrix[fold, i] <- mean((y_test - y_pred)^2)
    }
  }
  
  #Calculate average MSE and optimal lambda
  avg_mse <- colMeans(mse_matrix)
  sd_mse <- apply(mse_matrix, 2, sd)
  optimal_lambda <- lambda_seq[which.min(avg_mse)]
  
  #standard error rule
  min_mse <- min(avg_mse)
  se_min <- sd_mse[which.min(avg_mse)]
  lambda_1se <- max(lambda_seq[avg_mse <= (min_mse + se_min)])
  
  return(list(
    optimal_lambda = optimal_lambda,
    lambda_1se = lambda_1se,
    lambda_seq = lambda_seq,
    mse = avg_mse,
    sd_mse = sd_mse
  ))
}

#Data Preparation and Analysis
selected_data <- data.frame(
  Inflation = as.numeric(gsub(",", "", data1$Inflation..)),
  BroadMoney = as.numeric(gsub(",", "", data1$Broad.Money.Supply...Billions..)),
  OilPrices = as.numeric(data1$Crude.Oil.Prices),
  Imports = as.numeric(gsub(",", "", data1$Imports...millions.USD..)),
  ExchangeRate = as.numeric(data1$Exchange.Rate...PKR...USD..),
  Unemployment = as.numeric(data1$unemployement...percentage..)
)

y <- selected_data$Inflation
X <- as.matrix(selected_data[, -1])

#Run analysis
set.seed(123)
cv_result <- ridge_cv(X, y)
final_model <- ridge_regression(X, y, cv_result$optimal_lambda)

#Calculate predictions and metrics
y_pred <- final_model$intercept + X %*% final_model$coefficients
residuals <- y - y_pred
n <- length(y)
p_eff <- final_model$df

#Performance metrics
r2 <- 1 - sum(residuals^2)/sum((y - mean(y))^2)
adjr2 <- 1 - (1 - r2) * (n - 1)/(n - p_eff - 1)
mse <- mean(residuals^2)
mae <- mean(abs(residuals))

#Create coefficient table
coef_table <- data.frame(
  Variable = colnames(X),
  Coefficient = round(final_model$coefficients, 6),
  Scaled_Coefficient = round(final_model$scaled_coefficients, 6),
  Importance = round(abs(final_model$scaled_coefficients), 6),
  stringsAsFactors = FALSE
)
coef_table <- coef_table[order(-coef_table$Importance), ]

# Print results
cat("=== RIDGE REGRESSION RESULTS ===\n")
cat("Optimal λ:", round(cv_result$optimal_lambda, 6), "\n")
cat("λ (1 SE rule):", round(cv_result$lambda_1se, 6), "\n")
cat("R²:", round(r2, 4), "  Adj. R²:", round(adjr2, 4), 
    "  MSE:", round(mse, 4), "  MAE:", round(mae, 4), "\n\n")
print(coef_table)

#Plots
par(mfrow = c(2, 2))
plot(log(cv_result$lambda_seq), cv_result$mse, type = "o", 
     main = "CV MSE vs log(λ)", xlab = "log(λ)", ylab = "MSE")
abline(v = log(cv_result$optimal_lambda), col = "red")
plot(y, y_pred, main = "Actual vs Predicted", xlab = "Actual", ylab = "Predicted")
abline(0, 1, col = "red")
plot(y_pred, residuals, main = "Residuals vs Fitted", xlab = "Fitted", ylab = "Residuals")
abline(h = 0, col = "red")







#--------------------------------------------------------------------------------------------------------------

#Lasso Model




#DATA PREPARATION
X <- as.matrix(selected_data[, -1])  
y <- selected_data$Inflation        

# LASSO IMPLEMENTATION WITH VARIABLE RETENTION
lasso_fit <- function(X, y, lambda, max_iter = 1000) {
  n <- nrow(X)
  p <- ncol(X)
  
  #Standardize predictors
  X_mean <- apply(X, 2, mean)
  X_sd <- apply(X, 2, sd)
  X_std <- scale(X, center = TRUE, scale = TRUE)
  
#Center response
  y_mean <- mean(y)
  y_cent <- y - y_mean
  
 #Initialize coefficients
  beta <- rep(0, p)
  
  #Coordinate descent
  for (iter in 1:max_iter) {
    beta_old <- beta
    
    for (j in 1:p) {
      
  #Partial residual
      r <- y_cent - X_std[, -j] %*% beta[-j]
      
      #Soft thresholding
      z <- (1/n) * sum(r * X_std[, j])
      beta[j] <- sign(z) * max(abs(z) - lambda, 0)
    }
    
    #Early stopping if converged
    if (max(abs(beta - beta_old)) < 1e-5) break
  }
  
  #Transform coefficients back to original scale
  beta_orig <- beta / X_sd
  intercept <- y_mean - sum(X_mean * beta_orig)
  
  return(list(intercept = intercept, 
              coefficients = beta_orig,
              std_coefficients = beta))
}

#LAMBDA SELECTION THAT RETAINS VARIABLES
find_reasonable_lambda <- function(X, y) {
  n <- nrow(X)
  p <- ncol(X)
  
  #Standardize data
  X_std <- scale(X)
  y_cent <- y - mean(y)
  
  #Find maximum lambda where all coefficients are zero
  lambda_max <- max(abs(colSums(X_std * y_cent))) / n
  
  #Return a sequence that will keep some variables
  exp(seq(log(lambda_max) - 3, log(lambda_max) - 0.5, length.out = 20))
}

#RUN THE ANALYSIS WITH PROPER LAMBDA RANGE
lambda_seq <- find_reasonable_lambda(X, y)
set.seed(123)
cv_errors <- sapply(lambda_seq, function(l) {
  #Simple validation approach
  train_ind <- sample(1:nrow(X), 0.8 * nrow(X))
  model <- lasso_fit(X[train_ind, ], y[train_ind], l)
  pred <- model$intercept + X[-train_ind, ] %*% model$coefficients
  mean((y[-train_ind] - pred)^2)
})

#Select lambda that keeps variables while minimizing error
optimal_lambda <- lambda_seq[which.min(cv_errors)]

#FIT FINAL MODEL AND INTERPRET RESULTS
final_model <- lasso_fit(X, y, optimal_lambda)

#Prepare results
results <- data.frame(
  Variable    = colnames(X),
  Coefficient = round(final_model$coefficients, 6),
  Selected    = ifelse(abs(final_model$coefficients) > 1e-6, "YES", "NO"),
  Importance  = round(abs(final_model$std_coefficients), 4)
)


#Sort by importance
results <- results[order(-results$Importance), ]

#Calculate performance
y_pred <- final_model$intercept + X %*% final_model$coefficients
r_squared <- 1 - sum((y - y_pred)^2) / sum((y - mean(y))^2)

#FINAL OUTPUT
cat("\n=== LASSO REGRESSION RESULTS ===\n")
cat("Optimal Lambda:", round(optimal_lambda, 4), "\n")
cat("R-squared:", round(r_squared, 4), "\n\n")

print("Final Coefficients:")
print(results)

#VISUALIZATION
par(mfrow = c(1, 2))

#Plot coefficients
plot(1:ncol(X), final_model$std_coefficients, 
     pch = 19, col = ifelse(final_model$coefficients != 0, "blue", "gray"),
     xlab = "Variable Index", ylab = "Standardized Coefficient",
     main = "Lasso Coefficients")
abline(h = 0, lty = 2)

#Plot actual vs predicted
plot(y, y_pred, pch = 19, col = "steelblue",
     xlab = "Actual Inflation", ylab = "Predicted Inflation",
     main = paste("R-squared =", round(r_squared, 3)))
abline(0, 1, col = "red")





#-------------------------------------------------------------------------------------------------
   


#Elastic Net

elastic_net_regression <- function(X, y, lambda, alpha = 0.5, 
                                   tol = 1e-6, max_iter = 1000) {
  n <- nrow(X)
  p <- ncol(X)
  
  #Standardize predictors and center response
  X_scaled <- scale(X)
  X_means <- attr(X_scaled, "scaled:center")
  X_sds <- attr(X_scaled, "scaled:scale")
  y_mean <- mean(y)
  y_centered <- y - y_mean
  
  #Initialize coefficients
  beta <- rep(0, p)
  
  #Coordinate descent algorithm
  for (iter in seq_len(max_iter)) {
    beta_old <- beta
    for (j in seq_len(p)) {
      #Partial residual
      r_j <- y_centered - (X_scaled %*% beta) + X_scaled[, j] * beta[j]
      
      #Elastic Net update
      rho_j <- sum(X_scaled[, j] * r_j)
      z_j <- sum(X_scaled[, j]^2)
      beta[j] <- sign(rho_j) * pmax(abs(rho_j) - lambda * alpha, 0) / 
        (z_j + lambda * (1 - alpha))
    }
    
    #Check convergence
    if (sum(abs(beta - beta_old)) < tol) break
  }
  
  #Transform coefficients back to original scale
  beta_orig <- beta / X_sds
  intercept <- y_mean - sum(X_means * beta_orig)
  
  #Calculate effective degrees of freedom
  active <- which(abs(beta) > 1e-6)
  if (length(active) > 0) {
    X_active <- X_scaled[, active, drop = FALSE]
    df <- sum(diag(X_active %*% solve(crossprod(X_active) + 
                                        lambda * (1 - alpha) * diag(length(active))) %*% 
                     t(X_active)))
  } else {
    df <- 0
  }
  
  return(list(
    intercept = intercept,
    coefficients = as.vector(beta_orig),
    scaled_coefficients = as.vector(beta),
    df = df
  ))
}

#Cross-Validation Function
elastic_net_cv <- function(X, y, alpha = 0.5, k = 10,
                           lambda_seq = NULL, n_lambda = 100) {
  n <- nrow(X)
  
  #Generate lambda sequence
  if (is.null(lambda_seq)) {
    X_scaled <- scale(X)
    y_centered <- y - mean(y)
    lambda_max <- max(abs(crossprod(X_scaled, y_centered))) / n
    lambda_seq <- exp(seq(log(1e-4), log(lambda_max), length.out = n_lambda))
  }
  
  #Create folds
  folds <- sample(rep(1:k, length.out = n))
  mse_matrix <- matrix(NA, k, length(lambda_seq))
  
  for (fold in 1:k) {
    #Train-test split
    test_ind <- which(folds == fold)
    X_train <- X[-test_ind, , drop = FALSE]
    y_train <- y[-test_ind]
    X_test <- X[test_ind, , drop = FALSE]
    y_test <- y[test_ind]
    
    #Standardize training data
    X_train_scaled <- scale(X_train)
    X_train_means <- attr(X_train_scaled, "scaled:center")
    X_train_sds <- attr(X_train_scaled, "scaled:scale")
    y_train_mean <- mean(y_train)
    
    for (i in seq_along(lambda_seq)) {
      #Fit model
      model <- elastic_net_regression(X_train, y_train, 
                                      lambda = lambda_seq[i], 
                                      alpha = alpha)
      
      #Standardize test data using training parameters
      X_test_scaled <- scale(X_test, 
                             center = X_train_means, 
                             scale = X_train_sds)
      
      #Make predictions
      y_pred <- model$intercept + X_test_scaled %*% model$scaled_coefficients
      mse_matrix[fold, i] <- mean((y_test - y_pred)^2)
    }
  }
  
  #Calculate average MSE and optimal lambda
  avg_mse <- colMeans(mse_matrix)
  sd_mse <- apply(mse_matrix, 2, sd)
  optimal_lambda <- lambda_seq[which.min(avg_mse)]
  
  #standard error rule
  min_mse <- min(avg_mse)
  se_min <- sd_mse[which.min(avg_mse)]
  lambda_1se <- max(lambda_seq[avg_mse <= (min_mse + se_min)])
  
  return(list(
    optimal_lambda = optimal_lambda,
    lambda_1se = lambda_1se,
    lambda_seq = lambda_seq,
    mse = avg_mse,
    sd_mse = sd_mse,
    alpha = alpha
  ))
}

#Data Preparation
selected_data <- data.frame(
  Inflation = as.numeric(gsub(",", "", data1$Inflation..)),
  BroadMoney = as.numeric(gsub(",", "", data1$Broad.Money.Supply...Billions..)),
  OilPrices = as.numeric(data1$Crude.Oil.Prices),
  Imports = as.numeric(gsub(",", "", data1$Imports...millions.USD..)),
  ExchangeRate = as.numeric(data1$Exchange.Rate...PKR...USD..),
  Unemployment = as.numeric(data1$unemployement...percentage..)
)

y <- selected_data$Inflation
X <- as.matrix(selected_data[, -1])

#Run Analysis
set.seed(123)
cv_result <- elastic_net_cv(X, y, alpha = 0.5)
final_model <- elastic_net_regression(X, y, 
                                      lambda = cv_result$optimal_lambda,
                                      alpha = 0.5)

#Calculate Predictions and Metrics
y_pred <- final_model$intercept + X %*% final_model$coefficients
residuals <- y - y_pred
n <- length(y)
p_eff <- final_model$df  # Effective degrees of freedom

#Performance metrics
r2 <- 1 - sum(residuals^2)/sum((y - mean(y))^2)
adjr2 <- 1 - (1 - r2) * (n - 1)/(n - p_eff - 1)
mse <- mean(residuals^2)
mae <- mean(abs(residuals))

#Create Coefficient Table
coef_table <- data.frame(
  Variable = colnames(X),
  Coefficient = round(final_model$coefficients, 6),
  Scaled_Coefficient = round(final_model$scaled_coefficients, 6),
  Importance = round(abs(final_model$scaled_coefficients), 6),
  Selected = ifelse(abs(final_model$coefficients) > 1e-6, "Yes", "No"),
  stringsAsFactors = FALSE
) %>% arrange(desc(Importance))

#Print Results
cat("=== ELASTIC NET REGRESSION RESULTS ===\n")
cat("Alpha:", cv_result$alpha, "\n")
cat("Optimal λ:", round(cv_result$optimal_lambda, 6), "\n")
cat("λ (1 SE rule):", round(cv_result$lambda_1se, 6), "\n")
cat("R²:", round(r2, 4), 
    "  Adj. R²:", round(adjr2, 4),
    "  MSE:", round(mse, 4),
    "  MAE:", round(mae, 4), "\n")
cat("Effective degrees of freedom:", round(p_eff, 2), "\n\n")

cat("Final Coefficients:\n")
print(coef_table)

#Plots 
par(mfrow = c(2, 2))

#CV Error Plot
plot(log(cv_result$lambda_seq), cv_result$mse, type = "o", 
     main = "Cross-Validation MSE", xlab = "log(λ)", ylab = "MSE",
     pch = 19, col = "blue", ylim = range(cv_result$mse + cv_result$sd_mse, 
                                          cv_result$mse - cv_result$sd_mse))
arrows(log(cv_result$lambda_seq), cv_result$mse - cv_result$sd_mse,
       log(cv_result$lambda_seq), cv_result$mse + cv_result$sd_mse,
       length = 0.05, angle = 90, code = 3, col = "gray")
abline(v = log(cv_result$optimal_lambda), col = "red", lty = 2)
abline(v = log(cv_result$lambda_1se), col = "blue", lty = 2)
legend("topright", legend = c("MSE", "±1 SE"), 
       col = c("blue", "gray"), lty = 1, pch = c(19, NA))

#Actual vs Predicted
plot(y, y_pred, main = paste("Actual vs Predicted (R² =", round(r2, 3), ")"),
     xlab = "Actual Inflation", ylab = "Predicted Inflation",
     pch = 19, col = "steelblue")
abline(0, 1, col = "red")

#Residuals vs Fitted
plot(y_pred, residuals, main = "Residuals vs Fitted Values",
     xlab = "Fitted Values", ylab = "Residuals",
     pch = 19, col = "darkorange")
abline(h = 0, col = "red", lty = 2)

#Coefficient Path
lambda_path <- exp(seq(log(min(cv_result$lambda_seq)),
                       log(max(cv_result$lambda_seq)), length.out = 50))
coef_path <- sapply(lambda_path, function(l) {
  elastic_net_regression(X, y, l, alpha = 0.5)$coefficients
})

abline(v = log(cv_result$optimal_lambda), col = "red", lty = 2)
abline(v = log(cv_result$lambda_1se), col = "blue", lty = 2)
legend("topright", legend = colnames(X), col = 1:ncol(X), lty = 1, cex = 0.8)



