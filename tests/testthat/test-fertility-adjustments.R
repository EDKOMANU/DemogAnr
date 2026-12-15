# Both adjustments are checked by building data from the model each assumes,
# with a known answer, and recovering that answer exactly; and against their
# formulas worked by hand.

# --- tempo_adjusted_tfr() ------------------------------------------------------

# Rates for one birth order in one year, at two adjacent single ages, whose
# mean age at birth (by midpoints) is exactly `mab` and whose total is `tfr`.
two_point <- function(year, order, tfr, mab) {
  a <- floor(mab - 0.5); p <- mab - 0.5 - a
  data.frame(year = year, order = order, age = c(a, a + 1),
             asfr = tfr * c(1 - p, p))
}
# A population with a constant quantum q[i] per order, postponing order i by
# r[i] years a year: the period TFR of order i is q[i] (1 - r[i]).
postponing <- function(years, q, mu, r) {
  do.call(rbind, lapply(years, function(y) do.call(rbind, lapply(
    seq_along(q), function(i) {
      two_point(y, i, q[i] * (1 - r[i]), mu[i] + r[i] * (y - years[1]))
    }))))
}

test_that("the quantum of a steadily postponing population is recovered exactly", {
  d <- postponing(2010:2016, q = c(0.95, 0.80, 0.35), mu = c(25.3, 28.6, 31.2),
                  r = c(0.30, 0.20, 0.10))
  t <- tempo_adjusted_tfr(d, "year", "age", "asfr", order = "order",
                          graph = FALSE)
  inner <- t$summary$year %in% 2011:2015
  expect_equal(t$summary$adjusted[inner], rep(2.10, 5))
  expect_equal(t$summary$TFR[inner],
               rep(0.95 * 0.7 + 0.80 * 0.8 + 0.35 * 0.9, 5))
  expect_true(all(is.na(t$summary$adjusted[!inner])))
  # order by order, r is the postponement and the adjusted TFR the quantum
  tb <- t$table[t$table$year == 2013, ]
  expect_equal(tb$r, c(0.30, 0.20, 0.10))
  expect_equal(tb$adjusted, c(0.95, 0.80, 0.35))
  # and births brought forward are adjusted the other way
  e <- postponing(2010:2014, q = c(1.0, 0.9), mu = c(27, 30), r = c(-0.25, -0.1))
  te <- tempo_adjusted_tfr(e, "year", "age", "asfr", order = "order",
                           graph = FALSE)
  expect_equal(te$summary$adjusted[2:4], rep(1.9, 3))
  expect_true(all(te$summary$tempo_effect[2:4] > 0))
})

test_that("with no change in timing the TFR is left as it is", {
  d <- postponing(2000:2004, q = c(1, 0.9), mu = c(26, 29), r = c(0, 0))
  t <- tempo_adjusted_tfr(d, "year", "age", "asfr", order = "order",
                          graph = FALSE)
  expect_equal(t$summary$adjusted[2:4], t$summary$TFR[2:4])
  expect_equal(t$summary$tempo_effect[2:4], rep(0, 3))
})

test_that("the adjustment follows the formula, including unequal spacing", {
  d <- postponing(c(2010, 2012, 2015, 2016), q = c(1, 0.8), mu = c(26, 29),
                  r = c(0.2, 0.1))
  t <- tempo_adjusted_tfr(d, "year", "age", "asfr", order = "order",
                          graph = FALSE)
  tb <- t$table
  mab <- function(y, o) tb$MAB[tb$year == y & tb$order == o]
  tfr <- function(y, o) tb$TFR[tb$year == y & tb$order == o]
  r12 <- (mab(2015, 1) - mab(2010, 1)) / 5
  expect_equal(tb$r[tb$year == 2012 & tb$order == 1], r12)
  expect_equal(tb$adjusted[tb$year == 2012 & tb$order == 1],
               tfr(2012, 1) / (1 - r12))
  r15 <- (mab(2016, 2) - mab(2012, 2)) / 4
  expect_equal(tb$adjusted[tb$year == 2015 & tb$order == 2],
               tfr(2015, 2) / (1 - r15))
  expect_equal(t$summary$adjusted[2],
               sum(tb$adjusted[tb$year == 2012]))
})

test_that("a smooth schedule shifting with age comes close to the quantum", {
  ages <- 15:49
  rates <- function(year, quantum, mean_age, r) {
    shape <- dnorm(ages + 0.5, mean_age + r * (year - 2015), 4.5)
    quantum * (1 - r) * shape / sum(shape)
  }
  d <- do.call(rbind, lapply(2015:2020, function(y) rbind(
    data.frame(year = y, order = 1, age = ages, asfr = rates(y, 1.0, 26, 0.3)),
    data.frame(year = y, order = 2, age = ages, asfr = rates(y, 0.8, 29, 0.2)))))
  t <- tempo_adjusted_tfr(d, "year", "age", "asfr", order = "order",
                          graph = FALSE)
  expect_equal(t$summary$TFR, rep(1.34, 6))
  expect_equal(t$summary$adjusted[2:5], rep(1.8, 4), tolerance = 0.02)
})

test_that("without birth order all births are adjusted as one", {
  one <- postponing(2010:2013, q = 1.7, mu = 27.5, r = 0.15)
  a <- tempo_adjusted_tfr(one, "year", "age", "asfr", order = "order",
                          graph = FALSE)
  b <- tempo_adjusted_tfr(one, "year", "age", "asfr", graph = FALSE)
  expect_equal(b$summary, a$summary)
  expect_null(b$table$order)
  expect_false(b$by_order)
})

test_that("tempo_adjusted_tfr() validates its inputs", {
  d <- postponing(2010:2014, q = c(1, 0.8), mu = c(26, 29), r = c(0.2, 0.1))
  expect_error(tempo_adjusted_tfr(d[d$year < 2012, ], "year", "age", "asfr",
                                  order = "order"), "three years")
  expect_error(tempo_adjusted_tfr(d[!(d$year == 2012 & d$order == 2), ],
                                  "year", "age", "asfr", order = "order"),
               "has no rates in 2012")
  dup <- rbind(d, d[1, ])
  expect_error(tempo_adjusted_tfr(dup, "year", "age", "asfr", order = "order"),
               "only once")
  neg <- d; neg$asfr[1] <- -0.1
  expect_error(tempo_adjusted_tfr(neg, "year", "age", "asfr", order = "order"),
               "non-negative")
  fast <- postponing(2010:2013, q = 1, mu = 25, r = 1.2)
  fast$asfr <- abs(fast$asfr)
  expect_warning(tf <- tempo_adjusted_tfr(fast, "year", "age", "asfr",
                                          graph = FALSE), "undefined")
  expect_true(all(is.na(tf$summary$adjusted)))
  expect_error(tempo_adjusted_tfr(d, "year", "age", "nope"), "Column not found")
})

# --- el_badry() ----------------------------------------------------------------

# A census in which a fraction alpha of women have parity genuinely unknown
# (distributed like everyone else) and a fraction k of the remaining childless
# women are recorded as "not stated" instead of zero.
census <- function(alpha, k, true_Z, true_P, W = rep(50000, length(true_Z))) {
  known <- (1 - alpha) * W
  data.frame(age = seq(15, by = 5, length.out = length(true_Z)),
             women = W,
             childless = (1 - k) * known * true_Z,
             not_stated = alpha * W + k * known * true_Z,
             ceb = known * true_P)
}
true_Z <- c(0.70, 0.32, 0.12, 0.06, 0.04, 0.035, 0.03)
true_P <- c(0.25, 1.30, 2.70, 3.80, 4.60, 5.10, 5.40)

test_that("the true childless proportion and mean parity are recovered exactly", {
  cen <- census(alpha = 0.02, k = 0.25, true_Z, true_P)
  eb <- el_badry(cen, "age", "women", "childless", "not_stated", ceb = "ceb",
                 graph = FALSE)
  expect_equal(eb$alpha, 0.02)
  expect_equal(eb$beta, 0.25 / 0.75)            # k / (1 - k)
  expect_equal(eb$table$childless, true_Z)
  expect_equal(eb$table$childless_all, 0.98 * true_Z)
  expect_equal(eb$table$parity, true_P)
  # the corrected mean lies between dropping and zeroing the not stated
  expect_true(all(eb$table$parity_stated > eb$table$parity))
  expect_true(all(eb$table$parity > eb$table$parity_as_zero))
})

test_that("the correction is the formula worked by hand", {
  cen <- census(alpha = 0.03, k = 0.15, true_Z, true_P)
  cen$not_stated <- cen$not_stated * c(1, 1.02, 0.98, 1, 1.01, 0.99, 1)
  eb <- el_badry(cen, "age", "women", "childless", "not_stated", ceb = "ceb",
                 graph = FALSE)
  Z <- cen$childless / cen$women; NS <- cen$not_stated / cen$women
  cf <- coef(lm(NS ~ Z))
  expect_equal(c(eb$alpha, eb$beta), unname(cf))
  expect_equal(eb$table$childless, (Z + NS - cf[[1]]) / (1 - cf[[1]]))
  expect_equal(eb$table$parity, cen$ceb / (cen$women * (1 - cf[[1]])))
  expect_equal(eb$table$parity_stated, cen$ceb / (cen$women - cen$not_stated))
})

test_that("the line can be fitted to selected age groups", {
  cen <- census(alpha = 0.02, k = 0.25, true_Z, true_P)
  cen$not_stated[7] <- cen$not_stated[7] * 3      # an oldest group off the line
  all_eb <- el_badry(cen, "age", "women", "childless", "not_stated",
                     graph = FALSE)
  sel <- el_badry(cen, "age", "women", "childless", "not_stated",
                  fit = seq(15, 40, 5), graph = FALSE)
  expect_false(isTRUE(all.equal(all_eb$alpha, 0.02)))
  expect_equal(sel$alpha, 0.02)
  expect_equal(sel$table$used, c(rep(TRUE, 6), FALSE))
  expect_equal(sel$table$childless[1:6], true_Z[1:6])
})

test_that("data the model does not describe are flagged", {
  cen <- census(alpha = 0.02, k = 0.25, true_Z, true_P)
  flat <- cen; flat$not_stated <- rev(sort(flat$not_stated))[c(7:1)]
  expect_warning(el_badry(flat, "age", "women", "childless", "not_stated",
                          graph = FALSE), "does not rise")
  low <- census(alpha = 0, k = 0.25, true_Z, true_P)
  low$not_stated <- pmax(0, low$not_stated - 0.01 * low$women)
  low$not_stated[1:2] <- low$not_stated[1:2] + 0.002 * low$women[1:2]
  expect_warning(el_badry(low, "age", "women", "childless", "not_stated",
                          graph = FALSE), "negative")
})

test_that("el_badry() validates its inputs", {
  cen <- census(alpha = 0.02, k = 0.25, true_Z, true_P)
  over <- cen; over$childless[1] <- over$women[1]
  expect_error(el_badry(over, "age", "women", "childless", "not_stated"),
               "cannot together exceed")
  expect_error(el_badry(cen, "age", "women", "childless", "not_stated",
                        fit = 15), "at least two")
  expect_error(el_badry(cen, "age", "women", "childless", "nope"),
               "Column not found")
  neg <- cen; neg$women[2] <- 0
  expect_error(el_badry(neg, "age", "women", "childless", "not_stated"),
               "some women")
})

test_that("the objects print and plot", {
  d <- postponing(2010:2014, q = c(1, 0.8), mu = c(26, 29), r = c(0.2, 0.1))
  t <- tempo_adjusted_tfr(d, "year", "age", "asfr", order = "order")
  expect_s3_class(t, "dem_tempo")
  expect_s3_class(plot(t), "ggplot")
  expect_true(any(grepl("by birth order", capture.output(print(t)))))

  cen <- census(alpha = 0.02, k = 0.25, true_Z, true_P)
  cen$age <- c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49")
  eb <- el_badry(cen, "age", "women", "childless", "not_stated", ceb = "ceb",
                 fit = seq(15, 30, 5))
  expect_s3_class(eb, "dem_el_badry")
  expect_s3_class(plot(eb), "ggplot")
  out <- capture.output(print(eb))
  expect_true(any(grepl("35-39\\*", out)))
  expect_true(any(grepl("not used to fit", out)))
  expect_error(plot(el_badry(cen, "age", "women", "childless", "not_stated",
                             graph = FALSE)), "No plot available")
})
