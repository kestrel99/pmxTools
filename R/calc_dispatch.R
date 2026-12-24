# Choose the dosing regimen implied by the supplied absorption/infusion
# parameters, matching the suffixes of the calc_sd_*()/calc_ss_*() functions.
regimen_name <- function(dur = NULL, tinf = NULL, ka = NULL, tlag = NULL) {
  if (!is.null(tinf)) {
    if (!is.null(dur) || !is.null(ka) || !is.null(tlag)) {
      stop("`tinf` (IV infusion) cannot be combined with `dur`, `ka` or `tlag`.", call. = FALSE)
    }
    return("infusion")
  }
  if (!is.null(dur) && !is.null(ka)) {
    stop("Specify only one of `dur` (zero-order absorption) or `ka` (first-order absorption).", call. = FALSE)
  }
  absorption <- if (!is.null(dur)) "oral_0" else if (!is.null(ka)) "oral_1"
  if (is.null(absorption)) {
    if (!is.null(tlag)) stop("`tlag` requires oral absorption (`ka` or `dur`).", call. = FALSE)
    return("bolus")
  }
  if (is.null(tlag)) absorption else paste0(absorption, "_lag")
}

# Call the regimen-specific function `<prefix>_linear_<regimen>()`.
dispatch_regimen <- function(prefix, args, dur = NULL, tinf = NULL, ...) {
  dots <- list(...)
  regimen <- regimen_name(dur = dur, tinf = tinf, ka = dots[["ka"]], tlag = dots[["tlag"]])
  fun <- get(paste0(prefix, "_linear_", regimen), mode = "function")
  do.call(fun, c(args, Filter(Negate(is.null), list(dur = dur, tinf = tinf)), dots))
}

# One exponential term of the steady-state solution for zero-order input (an
# infusion or zero-order absorption) lasting `input` in every interval `tau`:
# the factor by which its coefficient divided by `rate` is multiplied, for an
# input rate of 1. The time since the previous dose's input ended is
# tau + tad - input, which is never negative, so no exponential can overflow.
ss_zero_order_term <- function(rate, tad, tau, input) {
  accumulated <- -expm1(-rate * input) / -expm1(-rate * tau)
  during <- -expm1(-rate * tad) + accumulated * exp(-rate * (tau + tad - input))
  after <- accumulated * exp(-rate * (tad - input))
  piecewise_conc(tad <= input, during, after)
}

# Concentrations from a two-part solution: `during` where `input_on` is TRUE,
# and `after` elsewhere. Both parts are calculated for every time, so that
# vectors of times and parameters stay matched element by element.
piecewise_conc <- function(input_on, during, after) {
  n <- max(length(input_on), length(during), length(after))
  during <- rep_len(during, n)
  after <- rep_len(after, n)
  input_on <- rep_len(input_on, n)
  after[input_on] <- during[input_on]
  after
}
