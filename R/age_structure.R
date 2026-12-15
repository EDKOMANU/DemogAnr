#' Mean Age, Median Age and Dependency Ratios
#'
#' Summarises the age structure of a population: its mean and median age, and
#' the youth, old-age and total dependency ratios.
#'
#' @details
#' Ages are in completed years, so a person aged \eqn{x} is between exact ages
#' \eqn{x} and \eqn{x + 1}, and the group 20-24 runs from exact age 20 to 25.
#' With \eqn{P_x} people in the group starting at \eqn{x}, of width \eqn{n},
#' the mean age places each group at its midpoint:
#' \deqn{\bar{a} = \frac{\sum (x + n/2)\, P_x}{\sum P_x}.}
#' The median age is interpolated within the group that holds the middle
#' person,
#' \deqn{\mathrm{median} = L + \frac{N/2 - C}{f}\, n,}
#' where \eqn{L} is the lower exact boundary of that group, \eqn{N} the total
#' population, \eqn{C} the population below the group and \eqn{f} the
#' population in it.
#'
#' The dependency ratios set the young (under `young`) and the old (`old` and
#' over) against the population of working age in between, per 100:
#' \deqn{YDR = 100\,\frac{P_{0-14}}{P_{15-64}}, \quad
#'       OADR = 100\,\frac{P_{65+}}{P_{15-64}}, \quad
#'       TDR = YDR + OADR.}
#' They are demographic ratios: not everyone aged 15-64 works, and not
#' everyone outside that range depends on those who do.
#'
#' The mean age of the open-ended group is not known from the data. Unless
#' `open_mean_age` gives it, the group is placed at the midpoint it would have
#' if it were as wide as the group before it (82.5 for 80+ after 75-79). The
#' median cannot be interpolated if it falls in the open-ended group, and is
#' then `NA`.
#'
#' @param data A data frame with one row per age or age group, in increasing
#'   order of age and starting at age 0. Single years and grouped ages both
#'   work, and the groups need not be of equal width.
#' @param age_col Column name for the age: its lower bound, or a label such as
#'   `"0-4"` or `"80+"`.
#' @param pop_col Column name for the population.
#' @param young,old The first age of working age (default 15) and the first
#'   age of old age (default 65). Both must fall on a boundary between rows.
#' @param open_ended Logical; if `TRUE` (default) the last row is an
#'   open-ended age group.
#' @param open_mean_age Optional mean age of the people in the open-ended
#'   group, used for the mean age.
#'
#' @return An object of class `dem_age_structure`: a list with the
#'   `mean_age`, `median_age`, the `youth_dependency`, `old_age_dependency`
#'   and `total_dependency` ratios (per 100), the `shares` of the population
#'   that are young, of working age and old, and the total `population`.
#'
#' @examples
#' # Ghana, 2021 census, by sex and for both sexes together
#' data(ghpop2021)
#' age_structure(subset(ghpop2021, Sex == "Female"), "Age", "Population")
#' both <- aggregate(Population ~ Age, data = ghpop2021, FUN = sum)
#' age_structure(both, "Age", "Population")
#'
#' @references
#' Preston, S. H., Heuveline, P., & Guillot, M. (2001). \emph{Demography: Measuring and Modeling Population Processes}. Oxford: Blackwell.
#'
#' Siegel, J. S., & Swanson, D. A. (Eds.). (2004). \emph{The Methods and Materials of Demography} (2nd ed.). San Diego: Elsevier Academic Press. (Chapter 7.)
#'
#' @seealso [pyramid()] to draw the age structure, and [sex_ratio()].
#' @export
age_structure <- function(data, age_col, pop_col, young = 15, old = 65,
                          open_ended = TRUE, open_mean_age = NULL) {
  .need_cols(data, c(age_col, pop_col))
  if (!is.logical(open_ended) || length(open_ended) != 1 || is.na(open_ended)) {
    stop("'open_ended' must be TRUE or FALSE.")
  }
  iv <- .age_intervals(data[[age_col]], open_ended)
  P <- as.numeric(data[[pop_col]])
  if (anyNA(P) || any(P < 0)) {
    stop("Population counts must be non-negative and not missing.")
  }
  if (iv$lower[1] != 0) {
    stop("The data must cover the whole population, starting at age 0.")
  }
  N <- sum(P)
  if (N <= 0) stop("The population is zero.")
  k <- length(P)

  width <- iv$upper - iv$lower + 1
  if (open_ended) width[k] <- if (k > 1) iv$lower[k] - iv$lower[k - 1] else 1
  mid <- iv$lower + width / 2
  if (!is.null(open_mean_age)) {
    if (!open_ended) stop("'open_mean_age' needs an open-ended last group.")
    if (!is.numeric(open_mean_age) || length(open_mean_age) != 1 ||
        is.na(open_mean_age) || open_mean_age < iv$lower[k]) {
      stop("'open_mean_age' must be at least ", iv$lower[k], ".")
    }
    mid[k] <- open_mean_age
  }
  mean_age <- sum(mid * P) / N

  cum <- cumsum(P)
  m <- which(cum >= N / 2)[1]
  median_age <- if (open_ended && m == k) {
    warning("The median age falls in the open-ended group, so it cannot be ",
            "interpolated.", call. = FALSE)
    NA_real_
  } else {
    iv$lower[m] + (N / 2 - (cum[m] - P[m])) / P[m] * width[m]
  }

  if (!is.numeric(young) || !is.numeric(old) || length(young) != 1 ||
      length(old) != 1 || young <= 0 || old <= young) {
    stop("'young' and 'old' must be ages with 0 < young < old.")
  }
  for (b in c(young, old)) {
    cut <- which(iv$lower < b & iv$upper >= b)
    if (length(cut) > 0) {
      stop("The age group starting at ", iv$lower[cut[1]], " contains both ",
           "ages ", b - 1, " and ", b, "; 'young' and 'old' must fall ",
           "between age groups.")
    }
  }
  p_young <- sum(P[iv$upper < young])
  p_old <- sum(P[iv$lower >= old])
  p_work <- N - p_young - p_old
  if (p_work <= 0) stop("There is no one of working age.")

  out <- list(mean_age = mean_age, median_age = median_age,
              youth_dependency = 100 * p_young / p_work,
              old_age_dependency = 100 * p_old / p_work,
              total_dependency = 100 * (p_young + p_old) / p_work,
              shares = c(young = p_young, working = p_work, old = p_old) / N,
              population = N, young = young, old = old)
  class(out) <- "dem_age_structure"
  out
}

#' @export
print.dem_age_structure <- function(x, ...) {
  fmt <- function(v) format(round(v), big.mark = ",", trim = TRUE,
                            scientific = FALSE)
  cat("Age structure\n")
  cat(strrep("-", 44), "\n", sep = "")
  cat(sprintf("  Population                %s\n", fmt(x$population)))
  cat(sprintf("  Mean age                  %.2f\n", x$mean_age))
  cat(sprintf("  Median age                %s\n",
              if (is.na(x$median_age)) "not available" else
                sprintf("%.2f", x$median_age)))
  cat(sprintf("  Aged under %-3g            %.1f%%\n", x$young,
              100 * x$shares[["young"]]))
  cat(sprintf("  Aged %g-%-6g            %.1f%%\n", x$young, x$old - 1,
              100 * x$shares[["working"]]))
  cat(sprintf("  Aged %g and over          %.1f%%\n", x$old,
              100 * x$shares[["old"]]))
  cat(sprintf("  Dependency ratios, per 100 aged %g-%g:\n", x$young, x$old - 1))
  cat(sprintf("    youth                   %.1f\n", x$youth_dependency))
  cat(sprintf("    old-age                 %.1f\n", x$old_age_dependency))
  cat(sprintf("    total                   %.1f\n", x$total_dependency))
  invisible(x)
}
