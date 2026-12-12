# covariate columns (X1, X2, ...) used in every nuisance model
get_x_covariates <- function(data) {

  x_covariates <- grep("^X[0-9]+$", names(data), value = TRUE)

  if (length(x_covariates) == 0 && "X" %in% names(data))
    x_covariates <- "X"

  if (length(x_covariates) == 0)
    stop("no X covariates in data")

  return(x_covariates)

}

# right-hand side of the nuisance model formulas
covariate_rhs <- function(data) {

  return(paste(get_x_covariates(data), collapse = " + "))

}

# candidate penalties for the train-validation selection (0.01 to 1000)
lambda_grid <- 10^seq(-2, 3, length.out = 31)
