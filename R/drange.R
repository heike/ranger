#' Range distribution
#'
#' Density and distribution functions for the range \eqn{W_{rs}}, defined as
#' the difference between the \eqn{s}th and \eqn{r}th order statistics from a
#' sample of \eqn{n} i.i.d. random variables
#' \eqn{X_i \sim F}, for \eqn{i = 1, \ldots, n}, where
#' \eqn{X_{(1)} \le X_{(2)} \le \cdots \le X_{(n)}}, i.e.
#' \deqn{
#' W_{rs} = X_{(s)} - X_{(r)}, \qquad 1 \le r < s \le n.
#' }
#'
#' The range \eqn{W_{rs}} has density \eqn{f_W} given as
#'  (David and Nagaraja, 2003, section 2.3.1):
#'  \deqn{
#'  f_{W}(w_{rs}) = C_{rs}\int_{-\infty}^{\infty}
#'  F^{\,r-1}(x)\,f(x)\,\left[F(x+w_{rs})-F(x)\right]^{s-r-1} \\
#'  f(x+w_{rs}) \left[1-F(x+w_{rs})\right]^{n-s} \,dx.
#'  }
#' The distribution function \eqn{F_W} is given as
#'  \deqn{
#'  F_{W}(w_{rs}) =
#'  }
#' @param w numeric vector with positive values,
#' @param r integer value, positive, indicates which order statistic defines the lower range,
#' @param s integer value, positive, indicates which order statistic defines the upper range,
#' @param n integer value of the sample size of x.
#' @param fx density function of the sample \eqn{X} (the 'parent' density)
#' @param Fx distribution function of the sample \eqn{X} (the 'parent' distribution)
#' @returns numeric vector of the density values of w.
#' @importFrom dplyr near
#' @importFrom stats dnorm integrate pbeta pnorm
#' @export
#' @references
#' David, H. A., & Nagaraja, H. N. (2003).
#' *Order Statistics* (3rd ed.). Series in Probability and Statistics.
#' @examples
#' # example code
#' w <- seq(0, 4, by = 0.05)
#' # density of the difference between the maximum and the lower median in
#' # a normal sample of size 6
#' plot(w, drange(w, 3, 6, 6), type = "l")
#' plot(w, prange(w, 3, 6, 6), type = "l")
drange <- function(w, r, s, n, fx = dnorm, Fx = pnorm) {
  check_params(w = w, r = r, s = s, n = n, fun = "drange")

  if (length(w) == 1)
    return(drange_one(w=w, r=r, s=s, n=n, fx = fx, Fx = Fx))

  lapply(w, drange_one, r = r, s = s, n = n, fx = fx, Fx = Fx) |> unlist()
}

drange_one <- function(w, r, s, n, fx , Fx ) {
  # X_(s) - X_(r)
  # use lgamma to prevent overflow
  #  C_rs <- factorial(n)/(factorial(r-1)*factorial(s-r-1)*factorial(n-s))
  log_coef <- lgamma(n + 1) - lgamma(r) - lgamma(s - r) - lgamma(n - s + 1)
  C_rs <- exp(log_coef)

  integrand <- function(x) {
    C_rs*Fx(x)^(r-1)*fx(x)*( Fx(x+w) -  Fx(x))^(s-r-1)*fx(x+w) *
      (1 - Fx(x+w))^(n-s)
  }
  integrate(integrand, -Inf, Inf)$value
}



prange_one <- function(w, r, s, n, fx, Fx) {
  integrate(drange, 0, w, r=r, s=s, n=n, fx = fx, Fx = Fx)$value
}

#' @rdname drange
#' @export
prange <- function(w, r, s, n, fx = dnorm, Fx = pnorm) {
  check_params(w = w, r = r, s = s, n = n, fun = "prange")

  if (length(w) == 1)
    return(prange_one(w=w, r=r, s=s, n=n, fx = fx, Fx = Fx))

  lapply(w, prange_one, r = r, s = s, n = n, fx = fx, Fx = Fx) |> unlist()
}


prange_one <- function(w, r, s, n, fx, Fx) {
  if (w <= 0) return(0)

  log_coef <- lgamma(n + 1) - lgamma(r) - lgamma(n - r + 1)
  C <- exp(log_coef)

  integrand <- function(x) {

    F_x  <- Fx(x)
    F_xw <- Fx(x+w)
    f_x <- fx(x)
    f_xw <- fx(x + w)
    # stable calculation of p = (F(x+w)-F(x))/(1-F(x))

    denom <- 1 - F_x
    numerator <- F_xw - F_x
    idx <- dplyr::near(denom, 0)
    # use L'Hopital to get limit for denom -> 0
    denom[idx] <- f_x[idx]
    numerator[idx] <- f_x[idx] - f_xw[idx]
#browser()
    p <- numerator / denom
    p[!is.finite(p)] <- 0

    C *
      F_x^(r - 1) *
      (1 - F_x)^(n - r) *
      fx(x) *
      pbeta(p,
            shape1 = s - r,
            shape2 = n - s + 1)
  }

  integrate(integrand,
            lower = -Inf,
            upper = Inf)$value
}

