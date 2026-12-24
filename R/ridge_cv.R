#' 计算岭回归的留一交叉验证误差
#'
#' 每次留一时惩罚项固定为原始样本量 n 乘以 lambda。
#' 利用完整样本的残差和帽子矩阵对角元计算留一残差
#' \eqn{e_i/(1-h_{ii})}，无需逐行重新拟合。
#'
#' @inheritParams ridge_path
#' @return 与 lambda 顺序相同的数值向量，每个值为对应的留一均方误差。
#' @examples
#' X <- cbind(x1 = 1:4, x2 = c(2, 1, 3, 2))
#' lambda <- c(0.01, 0.1, 1)
#' mse <- ridge_cv(X, c(1, 3, 4, 6), lambda)
#' lambda[which.min(mse)]
#' @export
ridge_cv <- function(X, y, lambda) {
  stopifnot(is.numeric(lambda), length(lambda) > 0, all(is.finite(lambda)), all(lambda > 0))
  dat <- ridge_prepare(X, y)
  s <- svd(dat$X, nv = 0)
  uty <- crossprod(s$u, dat$y)
  u2 <- s$u^2

  mse <- vapply(dat$n * lambda, function(k) {
    weights <- s$d^2 / (s$d^2 + k)
    residuals <- dat$y - s$u %*% (weights * uty)
    # 截距对帽子矩阵的每个对角元贡献 1/n。
    h <- 1 / dat$n + u2 %*% weights
    mean((residuals / (1 - h))^2)
  }, numeric(1))
  names(mse) <- as.character(lambda)
  mse
}
