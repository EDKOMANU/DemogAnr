# No published worked examples are reproduced here: these measures are
# definitions, and are checked against what each must satisfy -- the
# identities that link them, known values recovered from constructed data,
# an independent implementation elsewhere in the package, and invariance to
# how the same population is grouped.

bangladesh <- data.frame(
  age    = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49"),
  women  = c(3014706, 2653155, 2607009, 2015663, 1771680, 1479505, 1135129),
  births = c(320406, 609269, 561494, 367833, 237297, 95357, 38125)
)

# --- childbearing_age() ------------------------------------------------------

test_that("the Bangladesh 1974 schedule is summarised as worked by hand", {
  cb <- childbearing_age(bangladesh, "age", births = "births", women = "women",
                         graph = FALSE)
  f <- bangladesh$births / bangladesh$women
  w <- 5 * f
  mid <- seq(17.5, 47.5, 5)
  # the TFR is Manual X's published 4.83, and the one dem.fert() gives
  expect_equal(round(cb$TFR, 2), 4.83)
  expect_equal(cb$TFR, dem.fert(bangladesh, type = "TFR", age_col = "age",
                                population_col = "women", women_col = "women",
                                births_col = "births", graph = FALSE)$results$TFR)
  expect_equal(cb$mean_age, sum(mid * w) / sum(w))
  # half the TFR is reached within 25-29
  cum <- cumsum(w)
  expect_equal(cb$median_age, 25 + 5 * (sum(w) / 2 - cum[2]) / w[3])
  expect_equal(cb$sd,
               sqrt(sum(w * ((mid - cb$mean_age)^2 + 25 / 12)) / sum(w)))
  expect_equal(sum(cb$table$share), 1)
  expect_equal(tail(cb$table$cumulative, 1), 1)
})

test_that("the mean age agrees with reproduction() when survival is flat", {
  # reproduction() computes the mean age of the net maternity schedule by its
  # own code; with every nLx equal, survival drops out and the two coincide
  d <- data.frame(age = seq(15, 45, 5),
                  f = bangladesh$births / bangladesh$women, L = 4.5)
  rep <- reproduction(d, "age", asfr = "f", nLx = "L", radix = 1,
                      graph = FALSE)
  cb <- childbearing_age(d, "age", asfr = "f", graph = FALSE)
  expect_equal(cb$mean_age, rep$mean_age)
  expect_equal(cb$TFR, rep$TFR)
})

test_that("the measures match numerical integration of the schedule", {
  # births spread evenly within groups, including groups of unequal width
  d <- data.frame(age = c(15, 20, 25, 35, 40), f = c(0.05, 0.21, 0.17, 0.06, 0.01),
                  n = c(5, 5, 10, 5, 10))
  cb <- childbearing_age(d, "age", asfr = "f", n = d$n, graph = FALSE)
  h <- 1e-4
  x <- seq(15 + h / 2, 50 - h / 2, by = h)
  dens <- d$f[findInterval(x, c(15, 20, 25, 35, 40))]
  m <- sum(x * dens) / sum(dens)
  expect_equal(cb$TFR, sum(dens) * h, tolerance = 1e-9)
  expect_equal(cb$mean_age, m, tolerance = 1e-8)
  expect_equal(cb$sd, sqrt(sum((x - m)^2 * dens) / sum(dens)), tolerance = 1e-6)
  cumd <- cumsum(dens) / sum(dens)
  expect_equal(cb$median_age, x[which(cumd >= 0.5)[1]], tolerance = 1e-3)
})

test_that("the measures behave as measures of location and spread should", {
  one <- data.frame(age = seq(15, 45, 5), f = c(0, 0, 0.3, 0, 0, 0, 0))
  cb1 <- childbearing_age(one, "age", asfr = "f", graph = FALSE)
  # all births in 25-29: mean and median at its middle, sd of a uniform
  expect_equal(cb1$mean_age, 27.5)
  expect_equal(cb1$median_age, 27.5)
  expect_equal(cb1$sd, 5 / sqrt(12))

  sym <- data.frame(age = seq(15, 45, 5), f = c(0.02, 0.1, 0.2, 0.25, 0.2, 0.1, 0.02))
  cbs <- childbearing_age(sym, "age", asfr = "f", graph = FALSE)
  expect_equal(cbs$median_age, cbs$mean_age)

  base <- childbearing_age(bangladesh, "age", births = "births",
                           women = "women", graph = FALSE)
  later <- bangladesh; later$age <- seq(20, 50, 5)
  cbl <- childbearing_age(later, "age", births = "births", women = "women",
                          graph = FALSE)
  expect_equal(cbl$mean_age, base$mean_age + 5)
  expect_equal(cbl$median_age, base$median_age + 5)
  expect_equal(cbl$sd, base$sd)

  # the level of fertility does not affect its timing
  half <- bangladesh; half$births <- half$births / 2
  cbh <- childbearing_age(half, "age", births = "births", women = "women",
                          graph = FALSE)
  expect_equal(cbh$TFR, base$TFR / 2)
  expect_equal(c(cbh$mean_age, cbh$median_age, cbh$sd),
               c(base$mean_age, base$median_age, base$sd))

  # rates or counts, the same answer
  rates <- data.frame(age = bangladesh$age,
                      f = bangladesh$births / bangladesh$women)
  cbr <- childbearing_age(rates, "age", asfr = "f", graph = FALSE)
  expect_equal(cbr$mean_age, base$mean_age)
})

test_that("childbearing_age() validates its inputs", {
  expect_error(childbearing_age(bangladesh, "age"), "either 'asfr'")
  neg <- data.frame(age = seq(15, 45, 5), f = c(-0.1, rep(0.1, 6)))
  expect_error(childbearing_age(neg, "age", asfr = "f"), "non-negative")
  zero <- data.frame(age = seq(15, 45, 5), f = 0)
  expect_error(childbearing_age(zero, "age", asfr = "f"), "zero at every age")
  expect_error(childbearing_age(bangladesh[7:1, ], "age", births = "births",
                                women = "women"), "increasing")
  expect_error(childbearing_age(bangladesh, "age", births = "births",
                                women = "women", n = c(5, 5)), "'n'")
  expect_error(childbearing_age(bangladesh, "nope", births = "births",
                                women = "women"), "Column not found")
})

# --- parity_progression() ------------------------------------------------------

# A cohort built from known progression ratios
cohort <- function(a, total = 1e5) {
  reach <- total * c(1, cumprod(a))          # women reaching each parity
  data.frame(parity = seq_along(reach) - 1,
             women = reach - c(reach[-1], 0))
}
true_a <- c(0.95, 0.92, 0.88, 0.80, 0.72, 0.65, 0.58, 0.50, 0.42, 0.35,
            0.30, 0.25)

test_that("known progression ratios are recovered exactly", {
  d <- cohort(true_a)
  pp <- parity_progression(d, "parity", "women", open_ended = FALSE,
                           graph = FALSE)
  k <- nrow(d)
  expect_equal(pp$table$ppr[-k], true_a)
  expect_equal(pp$table$ppr[k], 0)        # the exact top parity goes no further
  expect_equal(pp$table$at_least, c(1, cumprod(true_a)))
  expect_equal(pp$summary$childless, 1 - true_a[1])
})

test_that("mean parity is the sum of the products of the ratios", {
  # P = a0 + a0 a1 + a0 a1 a2 + ...
  d <- cohort(true_a)
  pp <- parity_progression(d, "parity", "women", open_ended = FALSE,
                           graph = FALSE)
  expect_equal(pp$summary$mean_parity, sum(cumprod(true_a)))
  expect_equal(pp$summary$mean_parity, sum(d$parity * d$women) / sum(d$women))
  expect_false(pp$summary$lower_bound)
  # and the table's own ratios multiply out to its proportions and its mean
  a <- head(pp$table$ppr, -1)
  expect_equal(pp$table$at_least, c(1, cumprod(a)))
  expect_equal(pp$summary$mean_parity, sum(cumprod(a)))
})

test_that("closing the distribution at an open parity changes nothing below it", {
  full <- cohort(true_a)
  open <- full[1:11, ]
  open$women[11] <- sum(full$women[11:13])           # parities 10, 11, 12
  open$parity <- c(0:9, "10+")
  mean_open <- sum(full$parity[11:13] * full$women[11:13]) /
    sum(full$women[11:13])

  a <- parity_progression(full, "parity", "women", open_ended = FALSE,
                          graph = FALSE)
  b <- parity_progression(open, "parity", "women", graph = FALSE)
  expect_equal(b$table$ppr[1:10], a$table$ppr[1:10])
  expect_true(is.na(b$table$ppr[11]))
  # counting the open parity at 10 understates the mean, and says so
  expect_lt(b$summary$mean_parity, a$summary$mean_parity)
  expect_true(b$summary$lower_bound)
  # given the mean of the open category, the exact mean is restored
  c <- parity_progression(open, "parity", "women", open_mean = mean_open,
                          graph = FALSE)
  expect_equal(c$summary$mean_parity, a$summary$mean_parity)
  expect_false(c$summary$lower_bound)
})

test_that("groups are computed separately and agree with separate calls", {
  d1 <- cohort(true_a[1:10]); d2 <- cohort(true_a[1:10] * 0.9)
  both <- rbind(data.frame(age = "40-44", d2), data.frame(age = "45-49", d1))
  pp <- parity_progression(both, "parity", "women", group = "age",
                           open_ended = FALSE, graph = FALSE)
  one <- parity_progression(d1, "parity", "women", open_ended = FALSE,
                            graph = FALSE)
  expect_equal(pp$table$ppr[pp$table$group == "45-49"], one$table$ppr)
  expect_equal(pp$summary$group, c("40-44", "45-49"))
  expect_equal(pp$summary$mean_parity[2], one$summary$mean_parity)
  # one open mean per group is accepted, in group order
  pp2 <- parity_progression(both, "parity", "women", group = "age",
                            open_mean = c(10.5, 11), graph = FALSE)
  expect_false(any(pp2$summary$lower_bound))
})

test_that("parity_progression() validates its inputs", {
  d <- cohort(true_a[1:5])
  gap <- d[-3, ]
  expect_error(parity_progression(gap, "parity", "women"), "without gaps")
  neg <- d; neg$women[2] <- -1
  expect_error(parity_progression(neg, "parity", "women"), "non-negative")
  none <- d; none$women <- 0
  expect_error(parity_progression(none, "parity", "women"), "no women")
  expect_error(parity_progression(d, "parity", "women", open_mean = 2),
               "at least the open parity")
  expect_error(parity_progression(d, "parity", "women", open_mean = c(6, 7)),
               "one per group")
  bad <- d; bad$parity <- as.character(bad$parity); bad$parity[1] <- "none"
  expect_error(parity_progression(bad, "parity", "women"),
               "Could not read a parity")
})

# --- child_woman_ratio() -------------------------------------------------------

data(ghpop2021, envir = environment())
wide <- reshape(ghpop2021, idvar = "Age", timevar = "Sex", direction = "wide")

test_that("the Ghana 2021 child-woman ratio is the ratio of the two sums", {
  cw <- child_woman_ratio(wide, "Age",
                          c("Population.Male", "Population.Female"),
                          "Population.Female")
  kids <- sum(ghpop2021$Population[ghpop2021$Age <= 4])
  women <- sum(ghpop2021$Population[ghpop2021$Sex == "Female" &
                                      ghpop2021$Age >= 15 &
                                      ghpop2021$Age <= 49])
  expect_equal(cw$children, kids)
  expect_equal(cw$women, women)
  expect_equal(cw$ratio, 1000 * kids / women)
})

test_that("single years and five-year groups give the same ratio", {
  g <- wide
  g$grp <- pmin(g$Age %/% 5 * 5, 80)
  five <- aggregate(cbind(Population.Male, Population.Female) ~ grp, g, sum)
  five$label <- ifelse(five$grp == 80, "80+",
                       paste0(five$grp, "-", five$grp + 4))
  a <- child_woman_ratio(wide, "Age", c("Population.Male", "Population.Female"),
                         "Population.Female")
  b <- child_woman_ratio(five, "label",
                         c("Population.Male", "Population.Female"),
                         "Population.Female")
  expect_equal(b$ratio, a$ratio)
  # other age ranges are honoured
  c <- child_woman_ratio(five, "label", "Population.Female",
                         "Population.Female", women_ages = c(15, 44))
  expect_gt(c$ratio, b$ratio / 2)
})

test_that("rows that straddle an age range are refused", {
  ten <- data.frame(age = c("0-9", "10-19", "20-29", "30-39", "40-49"),
                    kids = 100, women = 50)
  expect_error(child_woman_ratio(ten, "age", "kids", "women"), "straddles")
  short <- data.frame(age = 0:30, kids = 1, women = 1)
  expect_error(child_woman_ratio(short, "age", "kids", "women"),
               "do not cover")
  expect_error(child_woman_ratio(wide, "Age", "nope", "Population.Female"),
               "Column not found")
  expect_error(child_woman_ratio(wide, "Age", "Population.Male",
                                 "Population.Female", child_ages = c(4, 0)),
               "lowest first")
})

# --- coale_indices() -----------------------------------------------------------

pop <- data.frame(
  age     = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49"),
  women   = c(52000, 47000, 43000, 38000, 33000, 28000, 24000),
  married = c(9000, 27000, 34000, 33000, 29000, 24000, 20000)
)
hutt <- c(0.300, 0.550, 0.502, 0.447, 0.406, 0.222, 0.061)

test_that("the Hutterite standard is the published schedule", {
  # Hutterite marital fertility of 12.44 children from age 15, and 10.94
  # from age 20, as conventionally quoted
  expect_equal(.hutterite, hutt)
  expect_equal(5 * sum(.hutterite), 12.44)
  expect_equal(5 * sum(.hutterite[-1]), 10.94)
})

test_that("the indices are the ratios worked by hand", {
  ci <- coale_indices(pop, "age", "women", "married", total_births = 49500,
                      marital_births = 47400)
  e_all <- sum(pop$women * hutt); e_mar <- sum(pop$married * hutt)
  expect_equal(unname(ci$expected), c(e_all, e_mar, e_all - e_mar))
  expect_equal(ci$If, 49500 / e_all)
  expect_equal(ci$Ig, 47400 / e_mar)
  expect_equal(ci$Ih, 2100 / (e_all - e_mar))
  expect_equal(ci$Im, e_mar / e_all)
})

test_that("If = Ig Im + Ih (1 - Im) holds exactly", {
  set.seed(42)
  for (i in 1:20) {
    w <- round(runif(7, 1e4, 6e4)); m <- round(w * runif(7, 0.05, 0.95))
    d <- data.frame(age = seq(15, 45, 5), w = w, m = m)
    B <- runif(1, 5e3, 4e4); Bm <- B * runif(1, 0.5, 1)
    ci <- coale_indices(d, "age", "w", "m", total_births = B,
                        marital_births = Bm)
    expect_equal(ci$If, ci$Ig * ci$Im + ci$Ih * (1 - ci$Im))
  }
})

test_that("a population of married Hutterites scores one", {
  # every woman married and bearing at the Hutterite rates
  d <- data.frame(age = seq(15, 45, 5), w = 1000, m = 1000)
  B <- sum(1000 * hutt)
  ci <- coale_indices(d, "age", "w", "m", total_births = B, marital_births = B)
  expect_equal(c(ci$If, ci$Ig, ci$Im), c(1, 1, 1))
  expect_true(is.na(ci$Ih))                # no unmarried women to measure
  # without the marital births only If and Im can be formed
  ci2 <- coale_indices(pop, "age", "women", "married", total_births = 49500)
  expect_true(is.na(ci2$Ig) && is.na(ci2$Ih))
  expect_equal(ci2$If, 49500 / sum(pop$women * hutt))
})

test_that("another standard can be supplied", {
  natural <- c(0.30, 0.46, 0.431, 0.396, 0.321, 0.167, 0.024)
  ci <- coale_indices(pop, "age", "women", "married", total_births = 49500,
                      standard = natural)
  expect_equal(ci$If, 49500 / sum(pop$women * natural))
  expect_false(ci$standard_is_hutterite)
})

test_that("coale_indices() validates its inputs", {
  expect_error(coale_indices(pop[1:6, ], "age", "women", "married", 100),
               "15-19 to 45-49")
  bad <- pop; bad$married[3] <- bad$women[3] + 1
  expect_error(coale_indices(bad, "age", "women", "married", 100),
               "more married women")
  expect_error(coale_indices(pop, "age", "women", "married", 100,
                             marital_births = 200), "between 0")
  expect_error(coale_indices(pop, "age", "women", "married", c(1, 2)),
               "single non-negative")
  expect_error(coale_indices(pop, "age", "women", "married", 100,
                             standard = 1:3), "seven")
})

# --- printing and plotting ---------------------------------------------------

test_that("the objects print and plot", {
  cb <- childbearing_age(bangladesh, "age", births = "births", women = "women")
  expect_s3_class(cb, "dem_childbearing")
  expect_s3_class(plot(cb), "ggplot")
  out <- capture.output(print(cb))
  expect_true(any(grepl("Median age at childbearing", out)))

  pp <- parity_progression(cohort(true_a), "parity", "women")
  expect_s3_class(pp, "dem_ppr")
  expect_s3_class(plot(pp), "ggplot")
  expect_true(any(grepl("mean parity >=", capture.output(print(pp)))))
  two <- rbind(data.frame(g = "a", cohort(true_a[1:6])),
               data.frame(g = "b", cohort(true_a[1:6])))
  pg <- parity_progression(two, "parity", "women", group = "g")
  expect_s3_class(plot(pg), "ggplot")
  expect_true(any(grepl("0 -> 1", capture.output(print(pg)))))

  cw <- child_woman_ratio(wide, "Age", "Population.Female", "Population.Female")
  expect_true(any(grepl("children per 1,000 women", capture.output(print(cw)))))
  ci <- coale_indices(pop, "age", "women", "married", total_births = 49500)
  expect_true(any(grepl("needs 'marital_births'", capture.output(print(ci)))))

  expect_error(plot(childbearing_age(bangladesh, "age", births = "births",
                                     women = "women", graph = FALSE)),
               "No plot available")
  expect_error(plot(parity_progression(cohort(true_a), "parity", "women",
                                       graph = FALSE)), "No plot available")
})
