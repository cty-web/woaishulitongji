#' 计算岭回归系数路径
#'
#' 最小化残差平方和加上 \eqn{n\lambda\|\beta\|^2}，其中 n 是样本量。
#' 截距不受惩罚，各自变量只中心化，不标准化。
#'
#' @inheritParams ridge_prepare
#' @param lambda 一个或多个正的惩罚参数。
#' @param method 求解方法，可选 "eigen"（特征分解）、"svd"（奇异值分解）
#'   或 "solve"（直接求解正规方程）。
#' @return 系数矩阵，每列对应一个 lambda，第一行为截距，其余各行对应 X 的各列。
#' @examples
#' X <- cbind(x1 = 1:4, x2 = c(2, 1, 3, 2))
#' ridge_path(X, c(1, 3, 4, 6), c(0.1, 1), method = "svd")
#' @export
ridge_path <- function(X, y, lambda, method = c("eigen", "svd", "solve")) {
  method <- match.arg(method)
  stopifnot(is.numeric(lambda), length(lambda) > 0, all(is.finite(lambda)), all(lambda > 0))
  dat <- ridge_prepare(X, y)
  X <- dat$X
  y <- dat$y
  p <- ncol(X)

  # 同一条路径只需分解一次。
  if (method == "svd") {
    s <- svd(X)
    uty <- crossprod(s$u, y)
  } else {
    xtx <- crossprod(X)
    xty <- crossprod(X, y)
    if (method == "eigen") {
      eig <- eigen(xtx, symmetric = TRUE)
      qty <- crossprod(eig$vectors, xty)
    }
  }

  coefs <- vapply(dat$n * lambda, function(k) {
    beta <- switch(method,
      eigen = eig$vectors %*% (qty / (eig$values + k)),
      svd = s$v %*% (s$d * uty / (s$d^2 + k)),
      solve = solve(xtx + k * diag(p), xty)
    )
    intercept <- dat$y_mean - sum(dat$x_mean * beta)
    c(intercept, beta)
  }, numeric(p + 1))

  variables <- colnames(X)
  if (is.null(variables)) variables <- paste0("x", seq_len(p))
  dimnames(coefs) <- list(c("(Intercept)", variables), as.character(lambda))
  coefs
}
