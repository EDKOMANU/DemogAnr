data(ghpop2021, envir = environment())
both <- aggregate(Population ~ Age, data = ghpop2021, FUN = sum)

group5 <- function(d) {
  d$grp <- pmin(d$Age %/% 5 * 5, 80)
  g <- aggregate(Population ~ grp, d, sum)
  g$label <- ifelse(g$grp == 80, "80+", paste0(g$grp, "-", g$grp + 4))
  g
}

test_that("a uniform population has mean and median age at its centre", {
  # equal numbers at each single year 0-99: ages run over exact ages 0 to 100
  u <- data.frame(age = 0:99, pop = 1000)
  s <- age_structure(u, "age", "pop", open_ended = FALSE)
  expect_equal(s$mean_age, 50)
  expect_equal(s$median_age, 50)
  # and the same in five-year groups
  g <- data.frame(age = paste0(seq(0, 95, 5), "-", seq(4, 99, 5)), pop = 5000)
  sg <- age_structure(g, "age", "pop", open_ended = FALSE)
  expect_equal(sg$mean_age, 50)
  expect_equal(sg$median_age, 50)
})

test_that("the median follows the interpolation formula worked by hand", {
  d <- data.frame(age = c("0-4", "5-9", "10-14", "15-19", "20-24", "25+"),
                  pop = c(300, 250, 200, 150, 60, 40))
  s <- age_structure(d, "age", "pop", young = 15, old = 25)
  # N = 1000; 550 are under 10, so the middle person is in 5-9:
  # L = 5, C = 300, f = 250, n = 5
  expect_equal(s$median_age, 5 + (500 - 300) / 250 * 5)
  # mean: midpoints 2.5 ... 22.5, and 27.5 for 25+ (as wide as 20-24)
  expect_equal(s$mean_age, sum(c(2.5, 7.5, 12.5, 17.5, 22.5, 27.5) * d$pop) / 1000)
  expect_equal(s$youth_dependency, 100 * 750 / 210)
  expect_equal(s$old_age_dependency, 100 * 40 / 210)
  expect_equal(s$total_dependency, s$youth_dependency + s$old_age_dependency)
  expect_equal(sum(s$shares), 1)
})

test_that("Ghana 2021 dependency ratios are the ratios of the sums", {
  s <- age_structure(both, "Age", "Population")
  young <- sum(both$Population[both$Age < 15])
  old <- sum(both$Population[both$Age >= 65])
  work <- sum(both$Population) - young - old
  expect_equal(s$youth_dependency, 100 * young / work)
  expect_equal(s$old_age_dependency, 100 * old / work)
  expect_equal(s$population, sum(ghpop2021$Population))
  # the median from single years, by the same formula
  cum <- cumsum(both$Population); N <- sum(both$Population)
  m <- which(cum >= N / 2)[1]
  expect_equal(s$median_age,
               both$Age[m] + (N / 2 - (cum[m] - both$Population[m])) /
                 both$Population[m])
})

test_that("grouping the ages leaves the dependency ratios unchanged", {
  a <- age_structure(both, "Age", "Population")
  g <- group5(both)
  b <- age_structure(g, "label", "Population")
  expect_equal(b$youth_dependency, a$youth_dependency)
  expect_equal(b$old_age_dependency, a$old_age_dependency)
  expect_equal(b$shares, a$shares)
  # the mean and median move only slightly with the grouping
  expect_lt(abs(b$mean_age - a$mean_age), 0.5)
  expect_lt(abs(b$median_age - a$median_age), 0.5)
})

test_that("other working-age bounds and the open group's mean are honoured", {
  s <- age_structure(both, "Age", "Population", young = 20, old = 60)
  expect_equal(s$youth_dependency,
               100 * sum(both$Population[both$Age < 20]) /
                 sum(both$Population[both$Age >= 20 & both$Age < 60]))
  a <- age_structure(both, "Age", "Population")
  b <- age_structure(both, "Age", "Population", open_mean_age = 85)
  expect_gt(b$mean_age, a$mean_age)
  expect_equal(b$median_age, a$median_age)
})

test_that("age_structure() refuses what it cannot compute", {
  g <- data.frame(age = c("0-9", "10-19", "20-29", "30-64", "65+"),
                  pop = c(10, 10, 10, 10, 10))
  expect_error(age_structure(g, "age", "pop"), "contains both ages 14 and 15")
  expect_error(age_structure(both[both$Age >= 15, ], "Age", "Population"),
               "starting at age 0")
  old <- data.frame(age = c("0-4", "5-9", "10+"), pop = c(10, 10, 100))
  expect_warning(s <- age_structure(old, "age", "pop", young = 5, old = 10),
                 "open-ended group")
  expect_true(is.na(s$median_age))
  expect_error(age_structure(both, "Age", "Population", young = 65, old = 15),
               "0 < young < old")
  expect_error(age_structure(both, "Age", "Population", open_mean_age = 50),
               "at least 80")
  gap <- data.frame(age = c("0-4", "10-14", "15+"), pop = 1)
  expect_error(age_structure(gap, "age", "pop"), "contiguous")
})

test_that("the object prints", {
  s <- age_structure(both, "Age", "Population")
  expect_s3_class(s, "dem_age_structure")
  out <- capture.output(print(s))
  expect_true(any(grepl("Median age", out)))
  expect_true(any(grepl("per 100 aged 15-64", out)))
})
