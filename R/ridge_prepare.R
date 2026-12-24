#' 中心化岭回归数据
#'
#' 各列只减去均值，不除以标准差。保存均值用于恢复未受惩罚的截距。
#'
#' @param X 数值矩阵或全为数值列的数据框，每行一个样本，不含截距列。
#' @param y 与 X 行数相同的数值响应向量。
#' @return 列表，包含中心化后的 X 和 y、原始均值 x_mean 和 y_mean、
#'   样本量 n。
#' @examples
#' X <- cbind(x1 = 1:4, x2 = c(2, 1, 3, 2))
#' dat <- ridge_prepare(X, c(1, 3, 4, 6))
#' colMeans(dat$X)
#' mean(dat$y)
#' @export
ridge_prepare <- function(X, y) {
  X <- as.matrix(X)
  stopifnot(is.numeric(X), nrow(X) >= 2, ncol(X) >= 1, all(is.finite(X)),
            is.numeric(y), is.null(dim(y)), length(y) == nrow(X), all(is.finite(y)))

  x_mean <- colMeans(X)
  y_mean <- mean(y)
  list(X = sweep(X, 2, x_mean, "-"), y = y - y_mean,
       x_mean = x_mean, y_mean = y_mean, n = nrow(X))
}
