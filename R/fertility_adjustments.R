# Adjustments to fertility measures: the tempo-adjusted total fertility rate
# of Bongaarts and Feeney, and the El-Badry correction for women whose number
# of children ever born was not stated.

#' Tempo-Adjusted Total Fertility Rate
#'
#' Removes from the period total fertility rate the distortion caused by a
#' change in the timing of births, following Bongaarts and Feeney (1998).
#'
#' @details
#' When women are postponing births, each year's births are spread over more
#' than a year of the women's lives, and the period TFR falls below the number
#' of children women will eventually have; when births are being brought
#' forward, it rises above it. Bongaarts and Feeney adjust each birth order
#' \eqn{i} separately:
#' \deqn{TFR'_i(t) = \frac{TFR_i(t)}{1 - r_i(t)}, \qquad TFR'(t) = \sum_i
#' TFR'_i(t),}
#' where \eqn{r_i(t)} is the annual change in the mean age at birth of order
#' \eqn{i}, estimated from the years either side:
#' \deqn{r_i(t) = \frac{MAB_i(t+1) - MAB_i(t-1)}{2}.}
#' The first and last years therefore have no adjustment. With unequal
#' spacing the difference is divided by the number of years between them.
#'
#' The adjustment should be made by birth order: a change in the mix of
#' orders moves the overall mean age even when the timing of each order is
#' unchanged. Without `order`, all births are treated as one order, which is
#' cruder. The formula assumes the timing of births shifts by the same amount
#' at every age; Kohler and Philipov (2001) show the bias when the spread of
#' the schedule changes as well.
#'
#' @param data A data frame in long form: one row per year, age group (and
#'   birth order, if `order` is given).
#' @param year Column name for the calendar year.
#' @param age Column name for the age group: its lower bound or a label such
#'   as `"25-29"`.
#' @param asfr Column name for the age-specific fertility rate (of that birth
#'   order), in births per woman per year.
#' @param order Optional column name for the birth order (1, 2, 3, "4+", ...).
#' @param n Optional width of the age groups, if it cannot be inferred from
#'   their spacing.
#' @param graph Logical. If `TRUE` (default), a \pkg{ggplot2} plot of the
#'   observed and adjusted TFR by year is attached as `$plot`; retrieve it
#'   with `plot()`.
#'
#' @return An object of class `dem_tempo`: a list with a `summary` giving, for
#'   each year, the observed `TFR`, the `adjusted` TFR and the `tempo_effect`
#'   (observed minus adjusted); and a `table` giving, for each year and birth
#'   order, the order's TFR, its mean age at birth `MAB`, the annual change
#'   `r` and the adjusted order-specific TFR.
#'
#' @examples
#' # An illustrative population in which women go on having 1.0 first and
#' # 0.8 second births, but postpone them by 0.3 and 0.2 years a year. The
#' # postponement holds the period TFR at 1.34; the adjustment comes close to 1.8.
#' ages <- 15:49
#' order_rates <- function(year, quantum, mean_age, r) {
#'   shape <- dnorm(ages + 0.5, mean_age + r * (year - 2015), 4.5)
#'   quantum * (1 - r) * shape / sum(shape)
#' }
#' d <- do.call(rbind, lapply(2015:2020, function(y) rbind(
#'   data.frame(year = y, order = 1, age = ages,
#'              asfr = order_rates(y, 1.0, 26, 0.3)),
#'   data.frame(year = y, order = 2, age = ages,
#'              asfr = order_rates(y, 0.8, 29, 0.2)))))
#' tempo_adjusted_tfr(d, year = "year", age = "age", asfr = "asfr",
#'                    order = "order")
#'
#' @references
#' Bongaarts, J., & Feeney, G. (1998). On the quantum and tempo of fertility. \emph{Population and Development Review}, 24(2), 271-291. \doi{10.2307/2807974}
#'
#' Kohler, H.-P., & Philipov, D. (2001). Variance effects in the Bongaarts-Feeney formula. \emph{Demography}, 38(1), 1-16. \doi{10.1353/dem.2001.0004}
#'
#' @seealso [childbearing_age()] for the mean age at birth of a schedule.
#' @export
tempo_adjusted_tfr <- function(data, year, age, asfr, order = NULL, n = NULL,
                               graph = TRUE) {
  .need_cols(data, c(year, age, asfr, order))
  yr <- as.numeric(data[[year]])
  ages <- .age_lower(data[[age]])
  f <- as.numeric(data[[asfr]])
  if (anyNA(yr) || anyNA(ages)) stop("Years and ages must not be missing.")
  if (anyNA(f) || any(f < 0)) stop("Fertility rates must be non-negative.")
  ord <- if (is.null(order)) rep("all", nrow(data)) else as.character(data[[order]])
  if (!is.null(n) && (!is.numeric(n) || length(n) != 1 || n <= 0)) {
    stop("'n' must be a single positive width.")
  }
  years <- sort(unique(yr))
  orders <- unique(ord)
  if (length(years) < 3) {
    stop("At least three years are needed: the adjustment for a year uses ",
         "the change in the mean age at birth between the years either side.")
  }

  rows <- list()
  for (y in years) for (o in orders) {
    sel <- yr == y & ord == o
    if (!any(sel)) {
      stop("Birth order '", o, "' has no rates in ", y, ".")
    }
    a <- ages[sel]; ff <- f[sel]
    if (anyDuplicated(a)) {
      stop("Each age group may appear only once for year ", y,
           if (!is.null(order)) paste0(" and order '", o, "'"), ".")
    }
    k <- order(a); a <- a[k]; ff <- ff[k]
    nn <- if (is.null(n)) .interval_widths(a) else rep(n, length(a))
    w <- nn * ff
    tfr_i <- sum(w)
    mab <- if (tfr_i > 0) sum((a + nn / 2) * w) / tfr_i else NA_real_
    rows[[length(rows) + 1]] <- data.frame(year = y, order = o, TFR = tfr_i,
                                           MAB = mab, stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows)

  tab$r <- NA_real_
  for (o in orders) {
    s <- which(tab$order == o)
    s <- s[order(tab$year[s])]
    for (j in seq_along(s)[-c(1, length(s))]) {
      prev <- s[j - 1]; nxt <- s[j + 1]
      tab$r[s[j]] <- (tab$MAB[nxt] - tab$MAB[prev]) /
        (tab$year[nxt] - tab$year[prev])
    }
  }
  if (any(tab$r >= 1, na.rm = TRUE)) {
    warning("The mean age at birth rises by a year or more per year for some ",
            "order and year, where the adjustment is undefined; those are NA.",
            call. = FALSE)
  }
  tab$adjusted <- ifelse(is.na(tab$r) | tab$r >= 1, NA_real_,
                         tab$TFR / (1 - tab$r))

  summ <- do.call(rbind, lapply(years, function(y) {
    s <- tab$year == y
    adj <- sum(tab$adjusted[s])
    data.frame(year = y, TFR = sum(tab$TFR[s]), adjusted = adj,
               tempo_effect = sum(tab$TFR[s]) - adj)
  }))
  if (is.null(order)) tab$order <- NULL
  rownames(tab) <- NULL

  out <- list(summary = summ, table = tab, by_order = !is.null(order))
  class(out) <- "dem_tempo"
  if (graph) out$plot <- .plot_tempo(summ)
  out
}

#' @export
print.dem_tempo <- function(x, ...) {
  cat("Tempo-adjusted total fertility rate (Bongaarts and Feeney)\n")
  cat(sprintf("  adjusted %s\n", if (x$by_order) "by birth order" else
    "for all births together (no birth order given)"))
  cat(strrep("-", 52), "\n", sep = "")
  s <- x$summary
  disp <- data.frame(year = s$year, TFR = sprintf("%.3f", s$TFR),
                     adjusted = ifelse(is.na(s$adjusted), "",
                                       sprintf("%.3f", s$adjusted)),
                     `tempo effect` = ifelse(is.na(s$tempo_effect), "",
                                             sprintf("%+.3f", s$tempo_effect)),
                     check.names = FALSE)
  print(disp, row.names = FALSE)
  cat(strrep("-", 52), "\n", sep = "")
  cat("  The first and last years cannot be adjusted. Order-specific\n")
  cat("  rates, mean ages and their changes are in $table.\n")
  invisible(x)
}

#' @export
plot.dem_tempo <- function(x, ...) {
  if (is.null(x$plot)) stop("No plot available; call tempo_adjusted_tfr(..., graph = TRUE).")
  x$plot
}


#' El-Badry Correction for Parity Not Stated
#'
#' Corrects the proportion childless and the mean number of children ever
#' born for the census practice of leaving the entry blank for childless
#' women, following El-Badry (1961).
#'
#' @details
#' In many censuses a woman with no children is recorded with her number of
#' children ever born "not stated" rather than zero. Excluding those women
#' then overstates mean parity, and counting them as zero understates it.
#' El-Badry observed that across age groups the proportion not stated,
#' \eqn{NS}, rises in line with the proportion reported childless, \eqn{Z},
#' \deqn{NS = \alpha + \beta Z,}
#' because part of the not-stated women are really childless. The intercept
#' \eqn{\alpha} is the share whose parity is genuinely unknown; the
#' not-stated women in excess of it are childless. Fitting the line by least
#' squares gives, for each age group,
#' \deqn{Z_{all} = Z + NS - \alpha,}
#' the share of all women now identified as childless. Taking the
#' \eqn{\alpha} women of unknown parity to have the same distribution of
#' children as the rest, the corrected proportion childless and the corrected
#' mean parity are
#' \deqn{Z^* = \frac{Z + NS - \alpha}{1 - \alpha}, \qquad
#'       P^* = \frac{CEB}{W (1 - \alpha)},}
#' where \eqn{CEB} is the total children ever born to the women whose parity
#' was stated and \eqn{W} the number of women. \eqn{P^*} lies between the mean
#' that drops the not-stated women and the mean that counts them as childless.
#'
#' The relation holds only where the not-stated are mostly childless, usually
#' the younger age groups. Inspect the plot, and use `fit` to restrict the
#' line to the age groups where the points lie on it.
#'
#' @param data A data frame with one row per age group of women.
#' @param age Column name for the age group: its lower bound or a label such
#'   as `"15-19"`.
#' @param women Column name for the number of women, including those whose
#'   parity was not stated.
#' @param childless Column name for the number reported as having no children.
#' @param not_stated Column name for the number whose parity was not stated.
#' @param ceb Optional column name for the total children ever born to the
#'   women whose parity was stated, for the corrected mean parity.
#' @param fit Optional lower bounds of the age groups to fit the line to;
#'   defaults to all of them.
#' @param graph Logical. If `TRUE` (default), a \pkg{ggplot2} plot of the
#'   proportion not stated against the proportion childless, with the fitted
#'   line, is attached as `$plot`; retrieve it with `plot()`.
#'
#' @return An object of class `dem_el_badry`: a list with the intercept `alpha`
#'   and slope `beta` of the fitted line, and a `table` giving for each age
#'   group (`age`, and its `label` as given) the reported proportions
#'   childless (`Z`) and not stated (`NS`),
#'   whether it was `used` in the fit, the corrected shares `childless_all`
#'   and `childless`, and, if `ceb` is given, the mean parity excluding the
#'   not-stated (`parity_stated`), counting them as childless
#'   (`parity_as_zero`) and corrected (`parity`).
#'
#' @examples
#' # An illustrative census tabulation of women by age, with the numbers
#' # reported childless and with parity not stated
#' cen <- data.frame(
#'   age        = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49"),
#'   women      = c(52000, 47000, 43000, 38000, 33000, 28000, 24000),
#'   childless  = c(33150, 13560, 4370, 1900, 1120, 830, 650),
#'   not_stated = c(9800, 4600, 2100, 1450, 1100, 900, 760),
#'   ceb        = c(9100, 46000, 99000, 125000, 135000, 128000, 118000)
#' )
#' el_badry(cen, age = "age", women = "women", childless = "childless",
#'          not_stated = "not_stated", ceb = "ceb")
#'
#' @references
#' El-Badry, M. A. (1961). Failure of enumerators to make entries of zero: errors in recording childless cases in population censuses. \emph{Journal of the American Statistical Association}, 56(296), 909-924. \doi{10.1080/01621459.1961.10482134}
#'
#' United Nations (1983). \emph{Manual X: Indirect Techniques for Demographic Estimation}. Population Studies No. 81. New York: United Nations. (Chapter II.)
#'
#' @seealso [parity_progression()], [pf_ratio()] and [chm_brass()], whose
#'   parities the correction improves.
#' @export
el_badry <- function(data, age, women, childless, not_stated, ceb = NULL,
                     fit = NULL, graph = TRUE) {
  .need_cols(data, c(age, women, childless, not_stated, ceb))
  ages <- .age_lower(data[[age]])
  if (anyNA(ages) || is.unsorted(ages, strictly = TRUE)) {
    stop("Ages must be the strictly increasing lower bounds of the age groups.")
  }
  W <- as.numeric(data[[women]]); C0 <- as.numeric(data[[childless]])
  N0 <- as.numeric(data[[not_stated]])
  if (anyNA(c(W, C0, N0)) || any(c(W, C0, N0) < 0)) {
    stop("Counts must be non-negative and not missing.")
  }
  if (any(W <= 0)) stop("Every age group must have some women.")
  if (any(C0 + N0 > W)) {
    stop("The childless and the not stated cannot together exceed the women.")
  }
  Z <- C0 / W; NS <- N0 / W
  used <- if (is.null(fit)) rep(TRUE, length(W)) else ages %in% fit
  if (sum(used) < 2 || length(unique(Z[used])) < 2) {
    stop("The line needs at least two age groups with different proportions ",
         "childless.")
  }
  cf <- stats::coef(stats::lm(NS ~ Z, subset = used))
  alpha <- unname(cf[1]); beta <- unname(cf[2])
  if (beta <= 0) {
    warning("The proportion not stated does not rise with the proportion ",
            "childless (slope ", sprintf("%.3f", beta), "), so the El-Badry ",
            "model does not describe these data.", call. = FALSE)
  }
  if (alpha < 0) {
    warning("The fitted intercept is negative (", sprintf("%.4f", alpha),
            "); check the plot and the age groups used.", call. = FALSE)
  }
  if (alpha >= 1) stop("The fitted intercept is 1 or more; the model fails.")

  tab <- data.frame(age = ages, label = as.character(data[[age]]),
                    women = W, Z = Z, NS = NS,
                    fitted_NS = alpha + beta * Z, used = used,
                    childless_all = Z + NS - alpha,
                    childless = (Z + NS - alpha) / (1 - alpha))
  if (!is.null(ceb)) {
    B <- as.numeric(data[[ceb]])
    if (anyNA(B) || any(B < 0)) stop("'ceb' must be non-negative.")
    tab$parity_stated <- B / (W - N0)
    tab$parity_as_zero <- B / W
    tab$parity <- B / (W * (1 - alpha))
  }
  out <- list(alpha = alpha, beta = beta, table = tab)
  class(out) <- "dem_el_badry"
  if (graph) out$plot <- .plot_el_badry(tab, alpha, beta)
  out
}

#' @export
print.dem_el_badry <- function(x, ...) {
  cat("El-Badry correction for parity not stated\n")
  cat(sprintf("  fitted line: NS = %.4f + %.4f Z  (%d age groups)\n",
              x$alpha, x$beta, sum(x$table$used)))
  cat(strrep("-", 62), "\n", sep = "")
  tb <- x$table
  pc <- function(v) sprintf("%.1f", 100 * v)
  disp <- data.frame(age = ifelse(tb$used, tb$label, paste0(tb$label, "*")),
                     `childless %` = pc(tb$Z), `not stated %` = pc(tb$NS),
                     `corrected %` = pc(tb$childless), check.names = FALSE)
  if (!is.null(tb$parity)) {
    disp$`P stated` <- sprintf("%.3f", tb$parity_stated)
    disp$`P corrected` <- sprintf("%.3f", tb$parity)
  }
  print(disp, row.names = FALSE)
  cat(strrep("-", 62), "\n", sep = "")
  if (any(!tb$used)) cat("  * not used to fit the line\n")
  cat("  'corrected %' is childless among women of known parity; 'P' is the\n")
  cat("  mean number of children ever born.\n")
  cat("  Corrected figures assume the women of genuinely unknown parity\n")
  cat("  (alpha) have the same distribution of children as the rest.\n")
  invisible(x)
}

#' @export
plot.dem_el_badry <- function(x, ...) {
  if (is.null(x$plot)) stop("No plot available; call el_badry(..., graph = TRUE).")
  x$plot
}
