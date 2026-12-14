# Fertility measures beyond the rates of dem.fert() and reproduction(): the
# timing of childbearing, parity progression, the child-woman ratio, and
# Coale's indices of fertility and marriage.

.need_cols <- function(data, cols) {
  if (!is.data.frame(data)) stop("'data' must be a data frame.")
  for (nm in cols) {
    if (!(nm %in% names(data))) stop("Column not found in 'data': ", nm)
  }
  invisible(NULL)
}


#' Mean, Median and Spread of the Age at Childbearing
#'
#' Summarises the timing of a period fertility schedule: the mean age at
#' childbearing, the median age at childbearing, and the standard deviation
#' of the ages at which the births occur.
#'
#' @details
#' An age group starting at \eqn{x}, of width \eqn{n}, contributes
#' \eqn{n f_x} births per woman, where \eqn{f_x} is its age-specific fertility
#' rate, so the total fertility rate is \eqn{TFR = \sum n f_x}. Births are
#' taken to be spread evenly within each age group. Then the mean age at
#' childbearing is
#' \deqn{MAC = \frac{\sum (x + n/2)\, n f_x}{TFR},}
#' the median age at childbearing is the age by which half of the TFR has been
#' reached, interpolated within the age group \eqn{m} that contains it,
#' \deqn{\mathrm{median} = x_m + n_m \frac{TFR/2 - F_m}{n_m f_m},}
#' where \eqn{F_m} is the fertility accumulated below age \eqn{x_m}, and the
#' variance is
#' \deqn{\sigma^2 = \frac{\sum n f_x \left[(x + n/2 - MAC)^2 +
#' n^2/12\right]}{TFR}.}
#' The \eqn{n^2/12} term is the spread of births within each group under the
#' even-spread assumption that the median also rests on; a formula that places
#' every birth at the midpoint of its group leaves it out and understates the
#' standard deviation.
#'
#' Because the measures are computed from rates, they do not depend on how
#' many women there are at each age. The mean age of the mothers of a year's
#' births, computed from the births alone, does, and is a different measure.
#' The mean age returned by [reproduction()] is different again: it is the
#' mean age in the net maternity schedule, in which fertility is weighted by
#' survival from birth.
#'
#' Supplied with the rates of first births alone, the same calculation gives
#' the mean and median age at first birth.
#'
#' @param data A data frame with one row per age group of women, in increasing
#'   order of age.
#' @param age Column name for the age group: its lower bound (15, 20, ...) or a
#'   label such as `"15-19"`.
#' @param asfr Column name for the age-specific fertility rate, in births per
#'   woman per year. Supply either `asfr`, or both `births` and `women`.
#' @param births,women Column names for births and women, used to form the
#'   rate when `asfr` is not given.
#' @param n Age-interval width(s); a scalar or one value per row. Defaults to
#'   the spacing of `age`.
#' @param graph Logical. If `TRUE` (default), a \pkg{ggplot2} plot of the
#'   schedule with its mean and median marked is attached as `$plot`; retrieve
#'   it with `plot()`.
#'
#' @return An object of class `dem_childbearing`: a list with the `TFR`, the
#'   `mean_age`, `median_age`, `sd` and `variance` of the age at childbearing,
#'   and a `table` giving for each age group the rate, the births per woman it
#'   contributes, its share of the TFR and the cumulative share.
#'
#' @examples
#' # Bangladesh, 1974 (United Nations Manual X, Chapter II)
#' bangladesh <- data.frame(
#'   age    = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49"),
#'   women  = c(3014706, 2653155, 2607009, 2015663, 1771680, 1479505, 1135129),
#'   births = c(320406, 609269, 561494, 367833, 237297, 95357, 38125)
#' )
#' childbearing_age(bangladesh, age = "age", births = "births", women = "women")
#'
#' @references
#' Preston, S. H., Heuveline, P., & Guillot, M. (2001). \emph{Demography: Measuring and Modeling Population Processes}. Oxford: Blackwell. (Chapter 5.)
#'
#' Siegel, J. S., & Swanson, D. A. (Eds.). (2004). \emph{The Methods and Materials of Demography} (2nd ed.). San Diego: Elsevier Academic Press. (Chapter 16.)
#'
#' @seealso [dem.fert()] for the rates themselves, and [reproduction()] for
#'   the mean age in the net maternity schedule.
#' @export
childbearing_age <- function(data, age, asfr = NULL, births = NULL,
                             women = NULL, n = NULL, graph = TRUE) {
  .need_cols(data, c(age, asfr, births, women))
  ages <- .age_lower(data[[age]])
  if (anyNA(ages) || is.unsorted(ages, strictly = TRUE)) {
    stop("Ages must be the strictly increasing lower bounds of the age groups.")
  }
  fx <- if (!is.null(asfr)) {
    as.numeric(data[[asfr]])
  } else if (!is.null(births) && !is.null(women)) {
    as.numeric(data[[births]]) / as.numeric(data[[women]])
  } else {
    stop("Supply either 'asfr', or both 'births' and 'women'.")
  }
  if (anyNA(fx) || any(!is.finite(fx)) || any(fx < 0)) {
    stop("Fertility rates must be non-negative numbers.")
  }
  if (is.null(n)) n <- .interval_widths(ages)
  if (length(n) == 1) n <- rep(n, length(ages))
  if (length(n) != length(ages) || any(n <= 0)) {
    stop("'n' must be one positive width, or one per age group.")
  }

  w <- n * fx                           # births per woman in each group
  tfr <- sum(w)
  if (tfr <= 0) stop("The fertility schedule is zero at every age.")
  mid <- ages + n / 2
  mac <- sum(mid * w) / tfr
  variance <- sum(w * ((mid - mac)^2 + n^2 / 12)) / tfr

  cum <- cumsum(w)
  below <- cum - w
  m <- which(cum >= tfr / 2)[1]
  median_age <- ages[m] + n[m] * (tfr / 2 - below[m]) / w[m]

  tab <- data.frame(age = ages, n = n, asfr = fx, births_per_woman = w,
                    share = w / tfr, cumulative = cum / tfr)
  out <- list(TFR = tfr, mean_age = mac, median_age = median_age,
              sd = sqrt(variance), variance = variance, table = tab)
  class(out) <- "dem_childbearing"
  if (graph) out$plot <- .plot_childbearing(tab, mac, median_age)
  out
}

#' @export
print.dem_childbearing <- function(x, ...) {
  cat("Age at childbearing\n")
  cat(strrep("-", 52), "\n", sep = "")
  tb <- x$table
  disp <- data.frame(age = tb$age, asfr = sprintf("%.4f", tb$asfr),
                     `share of TFR` = sprintf("%.3f", tb$share),
                     cumulative = sprintf("%.3f", tb$cumulative),
                     check.names = FALSE)
  print(disp, row.names = FALSE)
  cat(strrep("-", 52), "\n", sep = "")
  cat(sprintf("  TFR                          %.3f\n", x$TFR))
  cat(sprintf("  Mean age at childbearing     %.2f\n", x$mean_age))
  cat(sprintf("  Median age at childbearing   %.2f\n", x$median_age))
  cat(sprintf("  Standard deviation           %.2f\n", x$sd))
  invisible(x)
}

#' @export
plot.dem_childbearing <- function(x, ...) {
  if (is.null(x$plot)) stop("No plot available; call childbearing_age(..., graph = TRUE).")
  x$plot
}


#' Parity Progression Ratios
#'
#' Computes parity progression ratios, the proportion of women who, having
#' had a given number of children, go on to have another, from the
#' distribution of women by the number of children they have ever borne.
#'
#' @details
#' Let \eqn{N_i} be the number of women with exactly \eqn{i} children ever
#' born, and \eqn{W_i = \sum_{j \ge i} N_j} the number with at least \eqn{i}.
#' The parity progression ratio from parity \eqn{i} to \eqn{i+1} is
#' \deqn{a_i = W_{i+1} / W_i.}
#' The ratios decompose completed fertility: the proportion of women reaching
#' parity \eqn{i} is \eqn{a_0 a_1 \cdots a_{i-1}}, so the mean number of
#' children ever born is
#' \deqn{\bar{P} = a_0 + a_0 a_1 + a_0 a_1 a_2 + \cdots,}
#' and the proportion childless is \eqn{1 - a_0}.
#'
#' Computed for women at the end of childbearing, conventionally 45-49 or
#' older, the ratios describe the completed family building of a cohort. For
#' younger women they are truncated, because many of the women at each parity
#' have yet to progress.
#'
#' Census tables usually close with an open parity such as "10+". The ratio
#' from that parity cannot be formed and is returned as `NA`; every lower
#' ratio is unaffected. The mean parity counts the women in the open category
#' at its lower bound unless `open_mean` gives their mean, and is reported as a
#' lower bound when it does not. Women whose parity was not stated should be
#' left out, or distributed first by the El-Badry correction ([el_badry()]).
#'
#' @param data A data frame in long form: one row per parity (and per group,
#'   if `group` is given).
#' @param parity Column name for the number of children ever born: 0, 1, 2,
#'   ..., or labels such as `"10+"` for the open category. Within each group
#'   the parities must run consecutively from 0.
#' @param women Column name for the number of women at that parity.
#' @param group Optional column name identifying separate distributions, such
#'   as age groups of women or birth cohorts. Ratios are computed for each.
#' @param open_ended Logical; if `TRUE` (default) the highest parity in each
#'   group is an open category ("10 or more"). If `FALSE` it is exact, and the
#'   ratio from it is 0.
#' @param open_mean Optional mean number of children ever born to the women in
#'   the open category, for example from the total children ever born; one
#'   value, or one per group in the order the groups first appear.
#' @param graph Logical. If `TRUE` (default), a \pkg{ggplot2} plot of the
#'   ratios by parity is attached as `$plot`; retrieve it with `plot()`.
#'
#' @return An object of class `dem_ppr`: a list with a `table` giving, for
#'   each group and parity, the number of `women`, their `share`, the
#'   proportion with at least that parity (`at_least`), and the parity
#'   progression ratio `ppr` from that parity to the next; and a `summary`
#'   giving, for each group, the number of women, the `mean_parity`, the
#'   proportion `childless`, and whether the mean is a `lower_bound`.
#'
#' @examples
#' # An illustrative distribution of women aged 45-49 by children ever born
#' w4549 <- data.frame(
#'   parity = c(0:9, "10+"),
#'   women  = c(520, 610, 840, 1100, 1290, 1310, 1180, 950, 690, 430, 380)
#' )
#' parity_progression(w4549, parity = "parity", women = "women")
#'
#' # Several groups at once: the ratios of the younger women are truncated
#' two <- rbind(data.frame(age = "40-44", w4549),
#'              data.frame(age = "45-49", w4549))
#' two$women[two$age == "40-44"] <- c(560, 690, 960, 1260, 1400, 1300, 1050,
#'                                    760, 480, 260, 180)
#' parity_progression(two, "parity", "women", group = "age", graph = FALSE)
#'
#' @references
#' Henry, L. (1953). \emph{Fécondité des mariages: nouvelle méthode de mesure}. Travaux et Documents, Cahier 16. Paris: INED.
#'
#' Feeney, G. (1983). Population dynamics based on birth intervals and parity progression. \emph{Population Studies}, 37(1), 75-89. \doi{10.1080/00324728.1983.10405925}
#'
#' Preston, S. H., Heuveline, P., & Guillot, M. (2001). \emph{Demography: Measuring and Modeling Population Processes}. Oxford: Blackwell. (Chapter 5.)
#'
#' @seealso [pf_ratio()], which uses the mean parity of each age group.
#' @export
parity_progression <- function(data, parity, women, group = NULL,
                               open_ended = TRUE, open_mean = NULL,
                               graph = TRUE) {
  .need_cols(data, c(parity, women, group))
  if (!is.logical(open_ended) || length(open_ended) != 1 || is.na(open_ended)) {
    stop("'open_ended' must be TRUE or FALSE.")
  }
  par <- .age_lower(data[[parity]], what = "a parity")
  cnt <- as.numeric(data[[women]])
  if (anyNA(cnt) || any(cnt < 0)) {
    stop("The numbers of women must be non-negative and not missing.")
  }
  grp <- if (is.null(group)) rep("all", nrow(data)) else as.character(data[[group]])
  groups <- unique(grp)
  if (!is.null(open_mean) &&
      !(length(open_mean) %in% c(1, length(groups)))) {
    stop("'open_mean' must be one value, or one per group.")
  }

  tabs <- list(); summ <- list()
  for (g in seq_along(groups)) {
    sel <- grp == groups[g]
    p <- par[sel]; N <- cnt[sel]
    if (!identical(as.numeric(p), as.numeric(seq_along(p) - 1))) {
      stop("Within each group the parities must run 0, 1, 2, ... without ",
           "gaps", if (!is.null(group)) paste0(" (group '", groups[g], "')"),
           ".")
    }
    total <- sum(N)
    if (total <= 0) stop("There are no women in group '", groups[g], "'.")
    k <- length(N)
    W <- rev(cumsum(rev(N)))                 # women with at least parity i
    ppr <- c(W[-1], 0) / W
    ppr[W == 0] <- NA
    if (open_ended) ppr[k] <- NA

    top <- if (open_ended && !is.null(open_mean)) {
      om <- if (length(open_mean) == 1) open_mean else open_mean[g]
      if (!is.numeric(om) || is.na(om) || om < p[k]) {
        stop("'open_mean' must be at least the open parity, ", p[k], ".")
      }
      om
    } else p[k]
    mean_parity <- (sum(p[-k] * N[-k]) + top * N[k]) / total

    tabs[[g]] <- data.frame(group = groups[g], parity = p, women = N,
                            share = N / total, at_least = W / total,
                            ppr = ppr, stringsAsFactors = FALSE)
    summ[[g]] <- data.frame(group = groups[g], women = total,
                            mean_parity = mean_parity,
                            childless = N[1] / total,
                            lower_bound = open_ended && is.null(open_mean),
                            stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, tabs)
  sm <- do.call(rbind, summ)
  if (is.null(group)) {
    tab$group <- NULL
    sm$group <- NULL
  }
  out <- list(table = tab, summary = sm, open_ended = open_ended,
              grouped = !is.null(group))
  class(out) <- "dem_ppr"
  if (graph) out$plot <- .plot_ppr(tab)
  out
}

#' @export
print.dem_ppr <- function(x, ...) {
  cat("Parity progression ratios\n")
  cat(strrep("-", 52), "\n", sep = "")
  tb <- x$table
  label <- function(p) paste0(p, " -> ", p + 1)
  if (!x$grouped) {
    disp <- data.frame(parity = tb$parity,
                       women = format(tb$women, big.mark = ",", trim = TRUE),
                       `at least` = sprintf("%.4f", tb$at_least),
                       ppr = ifelse(is.na(tb$ppr), "", sprintf("%.4f", tb$ppr)),
                       check.names = FALSE)
    print(disp, row.names = FALSE)
  } else {
    wide <- tapply(tb$ppr, list(label(tb$parity), tb$group), identity)
    ord <- order(as.numeric(sub(" .*", "", rownames(wide))))
    wide <- wide[ord, unique(tb$group), drop = FALSE]
    shown <- ifelse(is.na(wide), "", sprintf("%.4f", wide))
    dimnames(shown) <- dimnames(wide)
    print(noquote(shown))
  }
  cat(strrep("-", 52), "\n", sep = "")
  sm <- x$summary
  for (i in seq_len(nrow(sm))) {
    who <- if (x$grouped) paste0("  ", sm$group[i], ": ") else "  "
    cat(sprintf("%smean parity %s%.3f, childless %.1f%%\n", who,
                if (sm$lower_bound[i]) ">= " else "", sm$mean_parity[i],
                100 * sm$childless[i]))
  }
  if (any(sm$lower_bound)) {
    cat("  (the open parity is counted at its lower bound; give 'open_mean'\n")
    cat("   for the exact mean)\n")
  }
  invisible(x)
}

#' @export
plot.dem_ppr <- function(x, ...) {
  if (is.null(x$plot)) stop("No plot available; call parity_progression(..., graph = TRUE).")
  x$plot
}


#' Child-Woman Ratio
#'
#' Computes the child-woman ratio: the number of young children per 1,000
#' women of childbearing age, a measure of recent fertility that needs only a
#' census age-sex distribution.
#'
#' @details
#' \deqn{CWR = 1000 \times \frac{P_{0-4}}{W_{15-49}},}
#' where \eqn{P_{0-4}} is the number of children of both sexes aged under 5
#' and \eqn{W_{15-49}} the number of women aged 15-49. It reflects fertility
#' over the five years before the census, but also infant and child mortality
#' and the under-enumeration of young children, both of which lower it; it is
#' a rough measure, useful mainly where births are not registered.
#'
#' The data may be in single years or in age groups. The ages used must be
#' made of whole rows: a row that straddles a boundary of `child_ages` or
#' `women_ages` is an error.
#'
#' @param data A data frame with one row per age (or age group).
#' @param age_col Column name for the age: its lower bound, or a label such as
#'   `"0-4"` or `"80+"`.
#' @param children_col Column name(s) for the counts that make up the children.
#'   Give two columns, such as `c("males", "females")`, to add the sexes.
#' @param women_col Column name for the number of women.
#' @param child_ages,women_ages The age ranges, in completed years, of the
#'   children (default 0-4) and of the women (default 15-49).
#' @param per Multiplier (default 1000).
#'
#' @return An object of class `dem_cwr`: a list with the `ratio`, the numbers
#'   of `children` and `women` it is based on, and the age ranges used.
#'
#' @examples
#' # Ghana, 2021 census, single years of age
#' data(ghpop2021)
#' wide <- reshape(ghpop2021, idvar = "Age", timevar = "Sex",
#'                 direction = "wide")
#' child_woman_ratio(wide, age_col = "Age",
#'                   children_col = c("Population.Male", "Population.Female"),
#'                   women_col = "Population.Female")
#'
#' @references
#' Shryock, H. S., & Siegel, J. S. (1976). \emph{The Methods and Materials of Demography}. New York: Academic Press.
#'
#' Siegel, J. S., & Swanson, D. A. (Eds.). (2004). \emph{The Methods and Materials of Demography} (2nd ed.). San Diego: Elsevier Academic Press. (Chapter 16.)
#'
#' @seealso [rele()], which converts the ratio into a TFR by allowing for
#'   child mortality.
#' @export
child_woman_ratio <- function(data, age_col, children_col, women_col,
                              child_ages = c(0, 4), women_ages = c(15, 49),
                              per = 1000) {
  .need_cols(data, c(age_col, children_col, women_col))
  iv <- .age_intervals(data[[age_col]], open_ended = FALSE)
  pick <- function(range, what) {
    if (!is.numeric(range) || length(range) != 2 || range[1] > range[2]) {
      stop("'", what, "' must be two ages, lowest first.")
    }
    inside <- iv$lower >= range[1] & iv$upper <= range[2]
    straddle <- iv$lower < range[1] & iv$upper >= range[1] |
      iv$lower <= range[2] & iv$upper > range[2]
    if (any(straddle)) {
      stop("The age group starting at ", iv$lower[which(straddle)[1]],
           " straddles a boundary of '", what, "' (", range[1], "-",
           range[2], "); use groups that fit within it.")
    }
    if (sum(iv$upper[inside] - iv$lower[inside] + 1) != diff(range) + 1) {
      stop("The data do not cover all of ages ", range[1], "-", range[2],
           " for '", what, "'.")
    }
    inside
  }
  kids <- pick(child_ages, "child_ages")
  wom <- pick(women_ages, "women_ages")
  children <- sum(vapply(children_col, function(nm) {
    sum(as.numeric(data[[nm]])[kids])
  }, numeric(1)))
  women <- sum(as.numeric(data[[women_col]])[wom])
  if (women <= 0) stop("There are no women in the age range.")

  out <- list(ratio = per * children / women, children = children,
              women = women, child_ages = child_ages,
              women_ages = women_ages, per = per)
  class(out) <- "dem_cwr"
  out
}

#' @export
print.dem_cwr <- function(x, ...) {
  fmt <- function(v) format(round(v), big.mark = ",", trim = TRUE,
                            scientific = FALSE)
  lab <- c(sprintf("children aged %g-%g", x$child_ages[1], x$child_ages[2]),
           sprintf("women aged %g-%g", x$women_ages[1], x$women_ages[2]))
  num <- c(fmt(x$children), fmt(x$women))
  cat("Child-woman ratio\n")
  cat(sprintf("  %s  %s\n", formatC(lab, width = -max(nchar(lab))),
              formatC(num, width = max(nchar(num)))), sep = "")
  cat(sprintf("  ratio: %.1f children per %s women\n", x$ratio, fmt(x$per)))
  invisible(x)
}


# Marital fertility of the Hutterites, married 1921-1930, by age group of
# women 15-19 to 45-49: the standard of the Princeton European Fertility
# Project (Coale 1969; Coale and Treadway 1986).
.hutterite <- c(0.300, 0.550, 0.502, 0.447, 0.406, 0.222, 0.061)

#' Coale's Indices of Fertility and Marriage
#'
#' Computes the four indices of the Princeton European Fertility Project:
#' overall fertility \eqn{I_f}, marital fertility \eqn{I_g}, non-marital
#' fertility \eqn{I_h} and the proportion married \eqn{I_m}, each measured
#' against the marital fertility of the Hutterites.
#'
#' @details
#' With \eqn{w_i} women and \eqn{m_i} married women in age group \eqn{i}
#' (15-19 to 45-49), \eqn{F_i} the Hutterite marital fertility rate, \eqn{B}
#' the births in the year and \eqn{B_m} those to married women,
#' \deqn{I_f = \frac{B}{\sum w_i F_i}, \quad
#'       I_g = \frac{B_m}{\sum m_i F_i}, \quad
#'       I_h = \frac{B - B_m}{\sum (w_i - m_i) F_i}, \quad
#'       I_m = \frac{\sum m_i F_i}{\sum w_i F_i}.}
#' Each is the ratio of the births that occurred to those the same women
#' would have had at the highest reliably recorded fertility, so the indices
#' run from 0 towards 1. They need only the numbers of women and married women
#' by age and the total births, not births by age of mother, which is why they
#' could be computed for historical populations. They are linked by
#' \deqn{I_f = I_g I_m + I_h (1 - I_m).}
#'
#' The Hutterite schedule is 0.300, 0.550, 0.502, 0.447, 0.406, 0.222 and
#' 0.061 births per married woman per year from 15-19 to 45-49. Supply
#' `standard` to measure against another schedule.
#'
#' @param data A data frame with one row for each of the age groups 15-19 to
#'   45-49.
#' @param age Column name for the age group: its lower bound (15, 20, ..., 45)
#'   or a label such as `"15-19"`.
#' @param women,married Column names for the number of women, and of married
#'   women, in each age group.
#' @param total_births Number of births in the year.
#' @param marital_births Optional number of those births that were to married
#'   women. Without it only \eqn{I_f} and \eqn{I_m} can be computed, and
#'   \eqn{I_g} and \eqn{I_h} are `NA`.
#' @param standard Optional standard marital fertility schedule, seven rates
#'   for ages 15-19 to 45-49; defaults to the Hutterite schedule.
#'
#' @return An object of class `dem_coale`: a list with `If`, `Ig`, `Ih` and
#'   `Im`, the `expected` births under the standard schedule (for all, married
#'   and unmarried women), and a `table` by age group.
#'
#' @examples
#' # An illustrative population before the fertility transition: women and
#' # married women by age, and the births of one year
#' pop <- data.frame(
#'   age     = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49"),
#'   women   = c(52000, 47000, 43000, 38000, 33000, 28000, 24000),
#'   married = c(9000, 27000, 34000, 33000, 29000, 24000, 20000)
#' )
#' coale_indices(pop, age = "age", women = "women", married = "married",
#'               total_births = 49500, marital_births = 47400)
#'
#' @references
#' Coale, A. J. (1969). The decline of fertility in Europe from the French Revolution to World War II. In S. J. Behrman, L. Corsa, & R. Freedman (Eds.), \emph{Fertility and Family Planning: A World View} (pp. 3-24). Ann Arbor: University of Michigan Press.
#'
#' Coale, A. J., & Treadway, R. (1986). A summary of the changing distribution of overall fertility, marital fertility, and the proportion married in the provinces of Europe. In A. J. Coale & S. C. Watkins (Eds.), \emph{The Decline of Fertility in Europe} (pp. 31-181). Princeton: Princeton University Press.
#'
#' @export
coale_indices <- function(data, age, women, married, total_births,
                          marital_births = NULL, standard = NULL) {
  .need_cols(data, c(age, women, married))
  ages <- .age_lower(data[[age]])
  if (!identical(as.numeric(ages), as.numeric(seq(15, 45, 5)))) {
    stop("'data' must have one row for each age group 15-19 to 45-49, in ",
         "that order.")
  }
  w <- as.numeric(data[[women]]); m <- as.numeric(data[[married]])
  if (anyNA(c(w, m)) || any(w < 0) || any(m < 0)) {
    stop("The numbers of women must be non-negative and not missing.")
  }
  if (any(m > w)) stop("There cannot be more married women than women.")
  Fs <- if (is.null(standard)) .hutterite else as.numeric(standard)
  if (length(Fs) != 7 || anyNA(Fs) || any(Fs < 0)) {
    stop("'standard' must be seven non-negative rates, for ages 15-19 to 45-49.")
  }
  if (!is.numeric(total_births) || length(total_births) != 1 ||
      is.na(total_births) || total_births < 0) {
    stop("'total_births' must be a single non-negative number.")
  }
  if (!is.null(marital_births) &&
      (!is.numeric(marital_births) || length(marital_births) != 1 ||
       is.na(marital_births) || marital_births < 0 ||
       marital_births > total_births)) {
    stop("'marital_births' must be a single number between 0 and 'total_births'.")
  }

  e_all <- sum(w * Fs); e_mar <- sum(m * Fs); e_unm <- e_all - e_mar
  if (e_all <= 0) stop("There are no women to measure against the standard.")
  If <- total_births / e_all
  Im <- e_mar / e_all
  Ig <- Ih <- NA_real_
  if (!is.null(marital_births)) {
    if (e_mar > 0) Ig <- marital_births / e_mar
    if (e_unm > 0) Ih <- (total_births - marital_births) / e_unm
  }

  tab <- data.frame(age = ages, women = w, married = m, standard = Fs,
                    expected_all = w * Fs, expected_married = m * Fs)
  out <- list(If = If, Ig = Ig, Ih = Ih, Im = Im,
              expected = c(all = e_all, married = e_mar, unmarried = e_unm),
              births = c(total = total_births,
                         marital = if (is.null(marital_births)) NA_real_
                                   else marital_births),
              table = tab, standard_is_hutterite = is.null(standard))
  class(out) <- "dem_coale"
  out
}

#' @export
print.dem_coale <- function(x, ...) {
  cat("Coale's indices of fertility and marriage\n")
  cat(sprintf("  measured against the %s marital fertility schedule\n",
              if (x$standard_is_hutterite) "Hutterite" else "supplied"))
  cat(strrep("-", 46), "\n", sep = "")
  show <- function(v) if (is.na(v)) "  (needs 'marital_births')" else sprintf("%.4f", v)
  cat(sprintf("  If, overall fertility       %s\n", show(x$If)))
  cat(sprintf("  Ig, marital fertility       %s\n", show(x$Ig)))
  cat(sprintf("  Ih, non-marital fertility   %s\n", show(x$Ih)))
  cat(sprintf("  Im, proportion married      %s\n", show(x$Im)))
  invisible(x)
}
