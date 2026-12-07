#' Build `newdata` for the cure model
#'
#' Builds `newdata` for prediction from a cure model, as
#' [epidist::epidist_newdata()] does for epidist's own models.
#' The variables in `...` are expanded into a grid, as [tidyr::expand()] does.
#' The response columns `brms` needs are added: `y` and `n`, which prediction
#' ignores, `outcome` set to an unresolved case, and the censoring windows.
#'
#' @param data An `epidist_cure_model`, as returned by
#'   [as_epidist_cure_model()].
#' @param ... Variables to expand into a grid, such as `site`.
#'   Supply none for a single row, as an intercept-only model needs.
#' @param pwindow,swindow Widths of the primary and secondary censoring
#'   windows, in days. Default to 1, a daily line list.
#' @return A [tibble::tibble()] of `newdata`.
#' @family cure_model
#' @exportS3Method epidist::epidist_newdata
#' @examples
#' ll <- simulate_linelist(
#'   n = 100, cfr = 0.4, delay = distspec::LogNormal(2.4, 0.5)
#' )
#' ll$site <- sample(c("a", "b"), nrow(ll), replace = TRUE)
#' epidist::epidist_newdata(as_epidist_cure_model(ll), site)
epidist_newdata.epidist_cure_model <- function(data, ..., pwindow = 1,
                                               swindow = 1) {
  checkmate::assert_number(pwindow, lower = 0)
  checkmate::assert_number(swindow, lower = 0)
  grid <- tidyr::expand(tibble::as_tibble(as.data.frame(data)), ...)
  return(.with_addition_terms(grid, pwindow = pwindow, swindow = swindow))
}

# brms checks newdata for the variables in the response's addition terms even
# though the linear predictors do not use them, so fill in placeholders for a
# newdata that holds covariates only.
.with_addition_terms <- function(newdata, pwindow = 1, swindow = 1) {
  placeholders <- list(
    y = 0, outcome = .CURE_CENSORED, pwindow = pwindow, swindow = swindow,
    n = 1
  )
  for (v in setdiff(names(placeholders), names(newdata))) {
    newdata[[v]] <- placeholders[[v]]
  }
  return(newdata)
}
