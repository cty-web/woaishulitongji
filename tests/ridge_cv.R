library(woaishulitongji)

X <- cbind(x1 = 1:6, x2 = c(4, 1, 3, 2, 5, 2))
y <- c(3, 6, 5, 8, 7, 10)
lambda <- c(0.01, 0.1, 1, 10)
n <- nrow(X)

# 三种方法的每一列都应给出相同的截距和斜率。
b_eigen <- ridge_path(X, y, lambda, "eigen")
b_svd <- ridge_path(X, y, lambda, "svd")
b_solve <- ridge_path(X, y, lambda, "solve")
stopifnot(max(abs(b_eigen - b_solve)) < 1e-9,
          max(abs(b_svd - b_solve)) < 1e-9)

# 显式加入截距列，第一项不惩罚。删行后仍使用原始 n。
Z <- cbind(1, X)
penalty <- diag(c(0, 1, 1))
mse <- ridge_cv(X, y, lambda)
for (j in seq_along(lambda)) {
  P <- n * lambda[j] * penalty
  beta <- solve(crossprod(Z) + P, crossprod(Z, y))
  stopifnot(max(abs(b_solve[, j] - beta)) < 1e-9)

  errors <- numeric(n)
  for (i in seq_len(n)) {
    train <- Z[-i, ]
    beta_i <- solve(crossprod(train) + P, crossprod(train, y[-i]))
    errors[i] <- y[i] - Z[i, ] %*% beta_i
  }
  stopifnot(abs(mse[j] - mean(errors^2)) < 1e-9)
}
