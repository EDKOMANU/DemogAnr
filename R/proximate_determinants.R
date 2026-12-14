#' Bongaarts' Proximate Determinants of Fertility
#'
#' Decomposes the gap between the biological maximum of fertility and the
#' observed total fertility rate into the effects of four proximate
#' determinants: marriage, contraception, induced abortion and postpartum
#' infecundability, following the model of Bongaarts (1982) and Bongaarts and
#' Potter (1983).
#'
#' @details
#' The model writes the total fertility rate as the total fecundity rate
#' \eqn{TF}, the births a woman would have with none of the four in effect,
#' reduced by four indices, each between 0 and 1:
#' \deqn{TFR = C_m \times C_c \times C_a \times C_i \times TF.}
#'
#' \describe{
#'   \item{Marriage, \eqn{C_m}}{\eqn{\sum m(a) g(a) / \sum g(a)}, where
#'     \eqn{m(a)} is the proportion of women currently married and \eqn{g(a)}
#'     the marital fertility rate at age \eqn{a}. With all births taken to
#'     occur within marriage, \eqn{g(a) = f(a) / m(a)} and \eqn{C_m = TFR /
#'     TM}, the ratio of the total fertility rate to the total marital
#'     fertility rate. Supply either the age schedule (`data`, `asfr`,
#'     `married`) or the two totals (`tfr`, `tmfr`).}
#'   \item{Contraception, \eqn{C_c}}{\eqn{1 - 1.08\, u\, e}, where \eqn{u} is
#'     the proportion of married women currently using contraception and
#'     \eqn{e} the average use-effectiveness of the methods they use. The
#'     factor 1.08 allows for sterile women not using contraception.}
#'   \item{Induced abortion, \eqn{C_a}}{\eqn{TFR / (TFR + 0.4 (1 + u) TA)},
#'     where \eqn{TA} is the total induced abortion rate; each abortion averts
#'     about \eqn{0.4 (1 + u)} births. Where abortions are not measured,
#'     \eqn{TA} is commonly set to zero, which makes \eqn{C_a = 1}.}
#'   \item{Postpartum infecundability, \eqn{C_i}}{\eqn{20 / (18.5 + i)},
#'     where \eqn{i} is the mean duration of postpartum infecundability in
#'     months, from breastfeeding and postpartum abstinence. If only the
#'     mean duration of breastfeeding \eqn{B} is known, \eqn{i = 1.753
#'     \exp(0.1396 B - 0.001872 B^2)}.}
#' }
#'
#' The fertility levels between \eqn{TF} and \eqn{TFR} are the total natural
#' marital fertility rate \eqn{TN = C_i\, TF}, the total marital fertility
#' rate \eqn{TM = C_c\, C_a\, TN}, and \eqn{TFR = C_m\, TM}. Each index's
#' share of the reduction from \eqn{TF} to \eqn{TFR} is its share of
#' \eqn{\ln(TF/TFR) = -\sum \ln C_x}, which does not depend on the order in
#' which the indices are applied.
#'
#' \eqn{TF} averages about 15.3 across populations and is the default. When an
#' observed TFR is supplied, the function also returns the fecundity it
#' implies, \eqn{TFR / (C_m C_c C_a C_i)}. A value far outside the usual range
#' of about 13 to 17 suggests a problem with the inputs.
#'
#' Bongaarts' later revisions, such as Stover (1998), which replaces marriage
#' with sexual activity and adds an index of sterility, need different inputs
#' and are not implemented.
#'
#' @param data Optional data frame with one row per age group of women, for
#'   computing \eqn{C_m} from the age schedule.
#' @param age,asfr,married Column names in `data` for the age group (lower
#'   bound or label), the age-specific fertility rate, and the proportion of
#'   women currently married.
#' @param tfr,tmfr The total fertility rate and the total marital fertility
#'   rate, for computing \eqn{C_m = TFR / TM} when no age schedule is given.
#'   With `data`, `tfr` may still be given as the observed TFR to compare
#'   against; otherwise it is taken from the schedule.
#' @param contraception Proportion of married women currently using
#'   contraception, \eqn{u}.
#' @param effectiveness Average use-effectiveness of the methods used,
#'   \eqn{e}: the prevalence-weighted mean of the methods' effectiveness.
#'   Bongaarts and Potter (1983) use 1.00 for sterilization, 0.95 for the IUD,
#'   0.90 for the pill and 0.70 for other methods.
#' @param abortion Total induced abortion rate, \eqn{TA} (default 0).
#' @param infecundability Mean duration of postpartum infecundability in
#'   months, \eqn{i}. Supply this or `breastfeeding`.
#' @param breastfeeding Mean duration of breastfeeding in months, \eqn{B},
#'   from which \eqn{i} is estimated when `infecundability` is not given.
#' @param total_fecundity The total fecundity rate \eqn{TF} (default 15.3).
#' @param graph Logical. If `TRUE` (default), a \pkg{ggplot2} chart of the
#'   fertility levels from \eqn{TF} down to the TFR is attached as `$plot`;
#'   retrieve it with `plot()`.
#'
#' @return An object of class `dem_proximate`: a list with the four
#'   `indices` (`Cm`, `Cc`, `Ca`, `Ci`); the fertility `levels` `TF`, `TN`,
#'   `TM` and the predicted `TFR`; the `observed_tfr` and the
#'   `implied_fecundity` where an observed TFR is available; the `shares` of
#'   the reduction from TF attributable to each index; and the `inputs` used,
#'   including the infecundability `i`.
#'
#' @examples
#' # Illustrative inputs: proportions currently married and fertility by age
#' sched <- data.frame(
#'   age     = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49"),
#'   asfr    = c(0.076, 0.170, 0.195, 0.175, 0.130, 0.060, 0.016),
#'   married = c(0.25, 0.60, 0.80, 0.87, 0.88, 0.86, 0.82)
#' )
#' proximate_determinants(sched, age = "age", asfr = "asfr",
#'                        married = "married", contraception = 0.30,
#'                        effectiveness = 0.85, breastfeeding = 18)
#'
#' # The same from the totals alone (the schedule's TMFR is 6.35)
#' proximate_determinants(tfr = 4.11, tmfr = 6.35, contraception = 0.30,
#'                        effectiveness = 0.85, breastfeeding = 18,
#'                        graph = FALSE)
#'
#' @references
#' Bongaarts, J. (1978). A framework for analyzing the proximate determinants of fertility. \emph{Population and Development Review}, 4(1), 105-132. \doi{10.2307/1972149}
#'
#' Bongaarts, J. (1982). The fertility-inhibiting effects of the intermediate fertility variables. \emph{Studies in Family Planning}, 13(6/7), 179-189. \doi{10.2307/1965445}
#'
#' Bongaarts, J., & Potter, R. G. (1983). \emph{Fertility, Biology, and Behavior: An Analysis of the Proximate Determinants}. New York: Academic Press.
#'
#' Stover, J. (1998). Revising the proximate determinants of fertility framework: what have we learned in the past 20 years? \emph{Studies in Family Planning}, 29(3), 255-267. \doi{10.2307/172272}
#'
#' @seealso [coale_indices()] for the Princeton indices, and [dem.fert()] for
#'   the TFR.
#' @export
proximate_determinants <- function(data = NULL, age = NULL, asfr = NULL,
                                   married = NULL, tfr = NULL, tmfr = NULL,
                                   contraception, effectiveness,
                                   abortion = 0, infecundability = NULL,
                                   breastfeeding = NULL,
                                   total_fecundity = 15.3, graph = TRUE) {
  scalar <- function(x, name, lo = 0, hi = Inf, lo_open = FALSE) {
    if (!is.numeric(x) || length(x) != 1 || is.na(x) ||
        (if (lo_open) x <= lo else x < lo) || x > hi) {
      stop("'", name, "' must be a single number ",
           if (is.finite(hi)) paste0("between ", lo, " and ", hi) else
             paste0(if (lo_open) "greater than " else "at least ", lo), ".")
    }
    x
  }

  # --- Marriage ---------------------------------------------------------------
  observed_tfr <- if (!is.null(tfr)) scalar(tfr, "tfr", 0, lo_open = TRUE) else NULL
  if (!is.null(data)) {
    .need_cols(data, c(age, asfr, married))
    if (is.null(age) || is.null(asfr) || is.null(married)) {
      stop("With 'data', give the 'age', 'asfr' and 'married' columns.")
    }
    ages <- .age_lower(data[[age]])
    if (anyNA(ages) || is.unsorted(ages, strictly = TRUE)) {
      stop("Ages must be the strictly increasing lower bounds of the age groups.")
    }
    f <- as.numeric(data[[asfr]]); m <- as.numeric(data[[married]])
    if (anyNA(f) || any(f < 0)) stop("Fertility rates must be non-negative.")
    if (anyNA(m) || any(m <= 0) || any(m > 1)) {
      stop("Proportions married must be greater than 0 and at most 1 in ",
           "every age group.")
    }
    n <- .interval_widths(ages)
    tfr_sched <- sum(n * f)
    tm <- sum(n * f / m)
    if (tfr_sched <= 0) stop("The fertility schedule is zero at every age.")
    Cm <- tfr_sched / tm
    if (is.null(observed_tfr)) observed_tfr <- tfr_sched
  } else {
    if (is.null(tfr) || is.null(tmfr)) {
      stop("Give either an age schedule ('data', 'age', 'asfr', 'married') ",
           "or both 'tfr' and 'tmfr'.")
    }
    tm <- scalar(tmfr, "tmfr", 0, lo_open = TRUE)
    if (tm < observed_tfr) {
      stop("'tmfr' cannot be below 'tfr': marital fertility is at least ",
           "overall fertility when births occur within marriage.")
    }
    Cm <- observed_tfr / tm
  }

  # --- Contraception, abortion, infecundability -------------------------------
  u <- scalar(contraception, "contraception", 0, 1)
  e <- scalar(effectiveness, "effectiveness", 0, 1)
  Cc <- 1 - 1.08 * u * e
  if (Cc <= 0) {
    stop("1.08 x contraception x effectiveness must be below 1; check 'u' ",
         "and 'e'.")
  }
  TA <- scalar(abortion, "abortion", 0)
  Ca <- if (TA == 0) 1 else observed_tfr / (observed_tfr + 0.4 * (1 + u) * TA)

  if (!is.null(infecundability)) {
    i <- scalar(infecundability, "infecundability", 0)
  } else if (!is.null(breastfeeding)) {
    B <- scalar(breastfeeding, "breastfeeding", 0)
    i <- 1.753 * exp(0.1396 * B - 0.001872 * B^2)
  } else {
    stop("Give 'infecundability' (months), or 'breastfeeding' (months) to ",
         "estimate it from.")
  }
  Ci <- 20 / (18.5 + i)

  TF <- scalar(total_fecundity, "total_fecundity", 0, lo_open = TRUE)
  TN <- Ci * TF
  TM <- Cc * Ca * TN
  TFR <- Cm * TM

  ind <- c(Cm = Cm, Cc = Cc, Ca = Ca, Ci = Ci)
  logs <- log(1 / ind)                  # each index's part of ln(TF/TFR)
  shares <- if (sum(logs) > 0) logs / sum(logs) else logs * 0

  out <- list(indices = ind,
              levels = c(TF = TF, TN = TN, TM = TM, TFR = TFR),
              observed_tfr = observed_tfr,
              implied_fecundity = observed_tfr / prod(ind),
              shares = shares,
              inputs = c(u = u, e = e, TA = TA, i = i, TMFR = tm))
  class(out) <- "dem_proximate"
  if (graph) out$plot <- .plot_proximate(out$levels, ind)
  out
}

#' @export
print.dem_proximate <- function(x, ...) {
  cat("Proximate determinants of fertility (Bongaarts)\n")
  cat(strrep("-", 56), "\n", sep = "")
  lab <- c(Cm = "marriage", Cc = "contraception", Ca = "induced abortion",
           Ci = "postpartum infecundability")
  for (k in names(x$indices)) {
    cat(sprintf("  %s  %-28s %.3f   %5.1f%% of the reduction\n", k, lab[[k]],
                x$indices[[k]], 100 * x$shares[[k]]))
  }
  cat(strrep("-", 56), "\n", sep = "")
  lv <- x$levels
  cat(sprintf("  TF  total fecundity                 %.2f\n", lv[["TF"]]))
  cat(sprintf("  TN  total natural marital fertility %.2f\n", lv[["TN"]]))
  cat(sprintf("  TM  total marital fertility         %.2f\n", lv[["TM"]]))
  cat(sprintf("      predicted TFR                   %.2f\n", lv[["TFR"]]))
  if (!is.null(x$observed_tfr)) {
    cat(sprintf("      observed TFR                    %.2f\n", x$observed_tfr))
    cat(sprintf("  implied total fecundity             %.2f\n",
                x$implied_fecundity))
  }
  cat(sprintf("  (u = %.3f, e = %.3f, TA = %g, i = %.1f months)\n",
              x$inputs[["u"]], x$inputs[["e"]], x$inputs[["TA"]],
              x$inputs[["i"]]))
  invisible(x)
}

#' @export
plot.dem_proximate <- function(x, ...) {
  if (is.null(x$plot)) stop("No plot available; call proximate_determinants(..., graph = TRUE).")
  x$plot
}
