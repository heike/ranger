check_params <- function(w, r, s, n, fun) {
  if (any(w < 0)) warning(paste(fun, "is only defined for positive values of w"))
  stopifnot(r > 0, s > r, n >= s)
  w <- pmax(0, w) # make sure that no negative values are in w
}
