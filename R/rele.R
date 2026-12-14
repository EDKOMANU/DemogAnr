# Rele's method: fertility from the child-woman ratio through stable
# population theory.

# Age pattern of fertility used when none is given: the shares of the TFR by
# age group 15-19 to 45-49 in the Bangladesh 1974 schedule of United Nations
# Manual X (Chapter II), a typical high-fertility pattern with a mean age at
# childbearing of 29.2.
.rele_pattern <- local({
  w <- c(3014706, 2653155, 2607009, 2015663, 1771680, 1479505, 1135129)
  b <- c(320406, 609269, 561494, 367833, 237297, 95357, 38125)
  f <- b / w
  f / sum(f)
})

# Person-years lived in each five-year age group, per person born, from any
# of the package's life table objects (whatever their own age grouping).
.five_year_L <- function(lt, upto) {
  if (!inherits(lt, "dem_lifetable")) {
    stop("'", deparse(substitute(lt)), "' must be a life table from ",
         "lifetable(), model_lifetable() or brass_lifetable().")
  }
  tab <- lt$lifetable
  radix <- tab$lx[1]
  closed <- is.finite(tab$n)
  grp <- floor(tab$Age / 5) * 5
  starts <- seq(0, upto, 5)
  L <- vapply(starts, function(a) {
    rows <- grp == a & closed
    covered <- sum(tab$n[rows])
    if (covered != 5) {
      stop("The life table does not give person-years for all of ages ", a,
           "-", a + 4, " in closed age groups.")
    }
    sum(tab$Lx[rows])
  }, numeric(1))
  data.frame(age = starts, L = L / radix)
}

#' Rele's Method: Fertility from the Child-Woman Ratio
#'
#' Estimates the gross reproduction rate and the total fertility rate from the
#' ratio of young children to women in a census, allowing for the children
#' who died, by the stable population reasoning of Rele (1967).
#'
#' @details
#' The child-woman ratio measures recent fertility, but only through the
#' children who survived to be counted. Rele showed that in a stable
#' population the ratio is determined by the gross reproduction rate (GRR)
#' and the level of mortality, and is almost a linear function of the GRR
#' when mortality is fixed. He tabulated that line for Coale-Demeny West
#' model stable populations at female life expectancies from 20 to 70 years.
#'
#' This function does the calculation the table approximates. For the female
#' life table supplied, it finds the GRR whose stable population has the
#' observed ratio: a female fertility schedule of that GRR and the given age
#' pattern determines, through Lotka's equation, the intrinsic growth rate and
#' with it the stable age distribution, from which the ratio of children of
#' both sexes to women follows. The TFR is then \eqn{GRR \times (1 + SRB)}.
#' The result is exact under the stable assumptions rather than read from
#' Rele's lines, so it will differ slightly from estimates made with his
#' printed coefficients. The straight line through twelve stable populations
#' with GRRs from 0.75 to 3.5 is also returned, as `linear`: the equivalent
#' of Rele's coefficients for the mortality schedule given.
#'
#' The ratio of children aged 5-9 to women aged 20-54, or 10-14 to 25-59,
#' gives in the same way the fertility of about 5 to 10, or 10 to 15, years
#' before the census; with all three, one census shows a trend. Pass the
#' result of [child_woman_ratio()] computed for those ages.
#'
#' The method assumes that fertility and mortality have been roughly constant
#' in the recent past, that the population is closed to migration, and that
#' young children are completely counted at their true ages. Under-counting
#' or age misreporting of young children lowers the estimate, so the ages are
#' best smoothed first. The estimate depends on both the level of mortality
#' and the age pattern of fertility, by similar amounts: for Ghana's 2021
#' ratio, raising female life expectancy from 55 to 72 years lowers the GRR
#' by about 8 per cent, and a pattern of childbearing about five years younger
#' than the default lowers it by about 7 per cent. Supply `pattern` where
#' childbearing is markedly earlier or later than a mean age of 29.
#'
#' @param cwr The child-woman ratio: an object from [child_woman_ratio()],
#'   which carries its age ranges, or a number per `per` women.
#' @param lifetable A female life table from [lifetable()],
#'   [model_lifetable()] or [brass_lifetable()]. Give this or `e0`.
#' @param e0 Female life expectancy at birth, for which a model life table of
#'   `family` is built with [model_lifetable()]. That system covers 54 to 76
#'   years; for lower levels build one with [brass_lifetable()] and pass it as
#'   `lifetable`.
#' @param family Model life table family used with `e0` (default
#'   `"CD_West"`, the family of Rele's own tables).
#' @param children,women Age ranges of the ratio, in completed years, when
#'   `cwr` is a number (default 0-4 and 15-49). They must be whole five-year
#'   groups.
#' @param per The multiplier of `cwr` when it is a number (default 1000).
#' @param srb Sex ratio at birth (default 1.05).
#' @param pattern Optional age pattern of fertility: seven non-negative values
#'   for ages 15-19 to 45-49, rescaled to shares. Defaults to the pattern of
#'   Bangladesh 1974 (United Nations Manual X), with a mean age at
#'   childbearing of 29.2.
#' @param lifetable_male Optional male life table, so that the boys among the
#'   children are survived with male mortality. Without it they are survived
#'   with female mortality, which slightly overstates them.
#' @param graph Logical. If `TRUE` (default), a \pkg{ggplot2} plot of the
#'   ratio against the GRR in the stable populations, with the observed ratio
#'   marked, is attached as `$plot`; retrieve it with `plot()`.
#'
#' @return An object of class `dem_rele`: a list with the estimated `GRR` and
#'   `TFR`, the net reproduction rate `NRR` and intrinsic growth rate `r` of
#'   the stable population, the `observed` ratio (per woman) and the age
#'   ranges used, the female `e0` of the life table, and `linear`, the
#'   intercept, slope (per `per` women) and \eqn{R^2} of the straight line
#'   relating GRR to the ratio.
#'
#' @examples
#' # Ghana, 2021 census, with female mortality at e0 = 66
#' data(ghpop2021)
#' wide <- reshape(ghpop2021, idvar = "Age", timevar = "Sex",
#'                 direction = "wide")
#' cw <- child_woman_ratio(wide, "Age",
#'                         c("Population.Male", "Population.Female"),
#'                         "Population.Female")
#' rele(cw, e0 = 66)
#'
#' # The fertility of 5-10 years earlier, from children 5-9 per women 20-54
#' cw5 <- child_woman_ratio(wide, "Age",
#'                          c("Population.Male", "Population.Female"),
#'                          "Population.Female", child_ages = c(5, 9),
#'                          women_ages = c(20, 54))
#' rele(cw5, e0 = 66, graph = FALSE)$TFR
#'
#' @references
#' Rele, J. R. (1967). \emph{Fertility Analysis through Extension of Stable Population Concepts}. Population Monograph Series No. 2. Berkeley: Institute of International Studies, University of California.
#'
#' United Nations (1983). \emph{Manual X: Indirect Techniques for Demographic Estimation}. Population Studies No. 81. New York: United Nations.
#'
#' @seealso [child_woman_ratio()] for the ratio, [stable_population()], and
#'   [model_lifetable()] and [brass_lifetable()] for the life table.
#' @export
rele <- function(cwr, lifetable = NULL, e0 = NULL, family = "CD_West",
                 children = NULL, women = NULL, per = 1000, srb = 1.05,
                 pattern = NULL, lifetable_male = NULL, graph = TRUE) {
  if (inherits(cwr, "dem_cwr")) {
    observed <- cwr$ratio / cwr$per
    children <- cwr$child_ages; women <- cwr$women_ages
  } else {
    if (!is.numeric(cwr) || length(cwr) != 1 || is.na(cwr) || cwr <= 0) {
      stop("'cwr' must be a result of child_woman_ratio() or a positive number.")
    }
    if (!is.numeric(per) || length(per) != 1 || per <= 0) {
      stop("'per' must be a positive number.")
    }
    observed <- cwr / per
    if (is.null(children)) children <- c(0, 4)
    if (is.null(women)) women <- c(15, 49)
  }
  for (rg in list(children, women)) {
    if (!is.numeric(rg) || length(rg) != 2 || rg[1] %% 5 != 0 ||
        rg[2] %% 5 != 4 || rg[1] > rg[2]) {
      stop("The age ranges must be whole five-year groups, such as 0-4 or ",
           "15-49.")
    }
  }
  if (!is.numeric(srb) || length(srb) != 1 || srb <= 0) {
    stop("'srb' must be a positive number.")
  }

  if (is.null(lifetable) == is.null(e0)) {
    stop("Give either 'lifetable' or 'e0'.")
  }
  if (is.null(lifetable)) {
    lifetable <- model_lifetable(family, "female", e0 = e0, graph = FALSE)
  }
  upto <- max(children[2], women[2], 45) - 4
  Lf <- .five_year_L(lifetable, upto)
  s <- 1
  kid_groups <- Lf$age >= children[1] & Lf$age <= children[2]
  if (!is.null(lifetable_male)) {
    Lm <- .five_year_L(lifetable_male, upto)
    s <- sum(Lm$L[kid_groups]) / sum(Lf$L[kid_groups])
  }

  phi <- if (is.null(pattern)) .rele_pattern else as.numeric(pattern)
  if (length(phi) != 7 || anyNA(phi) || any(phi < 0) || sum(phi) <= 0) {
    stop("'pattern' must be seven non-negative values, for ages 15-19 to 45-49.")
  }
  phi <- phi / sum(phi)
  fert_rows <- match(seq(15, 45, 5), Lf$age)
  Lrep <- Lf$L[fert_rows]
  mid <- Lf$age + 2.5
  women_groups <- Lf$age >= women[1] & Lf$age <= women[2]

  stable <- function(g) {
    fF <- g * phi / 5                       # daughters per woman per year
    lotka <- function(r) sum(exp(-r * mid[fert_rows]) * Lrep * fF) - 1
    r <- stats::uniroot(lotka, c(-0.3, 0.3), tol = 1e-12)$root
    cx <- exp(-r * mid) * Lf$L              # stable female age distribution
    ratio <- sum(cx[kid_groups]) * (1 + srb * s) / sum(cx[women_groups])
    list(r = r, ratio = ratio, NRR = sum(Lrep * fF))
  }

  lo <- stable(0.05)$ratio; hi <- stable(10)$ratio
  if (observed <= lo || observed >= hi) {
    stop("The observed ratio (", signif(observed * per, 4), " per ", per,
         ") is outside what a stable population with this life table can ",
         "produce (", signif(lo * per, 4), " to ", signif(hi * per, 4), ").")
  }
  g <- stats::uniroot(function(g) stable(g)$ratio - observed, c(0.05, 10),
                      tol = 1e-12)$root
  st <- stable(g)

  grid <- seq(0.75, 3.5, by = 0.25)
  ratios <- vapply(grid, function(x) stable(x)$ratio, numeric(1))
  fit <- stats::lm(grid ~ I(ratios * per))
  linear <- c(a = unname(stats::coef(fit)[1]), b = unname(stats::coef(fit)[2]),
              r_squared = summary(fit)$r.squared)

  out <- list(GRR = g, TFR = g * (1 + srb), NRR = st$NRR, r = st$r,
              observed = observed, per = per, children = children,
              women = women, srb = srb,
              e0 = lifetable$metrics$LifeExpectancyAtBirth,
              linear = linear,
              curve = data.frame(GRR = grid, ratio = ratios))
  class(out) <- "dem_rele"
  if (graph) out$plot <- .plot_rele(out)
  out
}

#' @export
print.dem_rele <- function(x, ...) {
  cat("Rele's method: fertility from the child-woman ratio\n")
  cat(sprintf("  children %g-%g per woman %g-%g: %.1f per %s\n",
              x$children[1], x$children[2], x$women[1], x$women[2],
              x$observed * x$per, format(x$per, big.mark = ",")))
  cat(sprintf("  female life expectancy at birth: %.1f\n", x$e0))
  cat(strrep("-", 52), "\n", sep = "")
  cat(sprintf("  GRR  %.3f\n", x$GRR))
  cat(sprintf("  TFR  %.3f   (GRR x %.2f)\n", x$TFR, 1 + x$srb))
  cat(sprintf("  NRR  %.3f   intrinsic growth rate %.4f\n", x$NRR, x$r))
  cat(strrep("-", 52), "\n", sep = "")
  cat(sprintf("  Linear relation for this life table (as in Rele's tables):\n"))
  cat(sprintf("    GRR = %.4f + %.6f x ratio per %s   (R^2 = %.4f)\n",
              x$linear[["a"]], x$linear[["b"]], format(x$per, big.mark = ","),
              x$linear[["r_squared"]]))
  invisible(x)
}

#' @export
plot.dem_rele <- function(x, ...) {
  if (is.null(x$plot)) stop("No plot available; call rele(..., graph = TRUE).")
  x$plot
}
