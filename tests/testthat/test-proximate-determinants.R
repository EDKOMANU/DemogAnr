# The model has no published worked example reproduced here; it is checked
# index by index against its formulas, against the identity that defines it,
# at the boundaries where each index must equal one, and by recovering the
# total fecundity of a population built from the model.

sched <- data.frame(
  age     = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49"),
  asfr    = c(0.076, 0.170, 0.195, 0.175, 0.130, 0.060, 0.016),
  married = c(0.25, 0.60, 0.80, 0.87, 0.88, 0.86, 0.82)
)
pd <- function(...) proximate_determinants(..., graph = FALSE)

test_that("each index is its formula, worked by hand", {
  p <- pd(sched, age = "age", asfr = "asfr", married = "married",
          contraception = 0.30, effectiveness = 0.85, abortion = 0.5,
          breastfeeding = 18)
  f <- sched$asfr; m <- sched$married
  tfr <- 5 * sum(f)
  expect_equal(p$indices[["Cm"]], sum(f) / sum(f / m))
  expect_equal(p$indices[["Cc"]], 1 - 1.08 * 0.30 * 0.85)
  expect_equal(p$indices[["Ca"]], tfr / (tfr + 0.4 * 1.30 * 0.5))
  i <- 1.753 * exp(0.1396 * 18 - 0.001872 * 18^2)
  expect_equal(p$inputs[["i"]], i)
  expect_equal(p$indices[["Ci"]], 20 / (18.5 + i))
  expect_equal(p$observed_tfr, tfr)
  expect_equal(p$inputs[["TMFR"]], 5 * sum(f / m))
})

test_that("TFR = Cm Cc Ca Ci TF, through the intermediate levels", {
  p <- pd(sched, age = "age", asfr = "asfr", married = "married",
          contraception = 0.42, effectiveness = 0.9, abortion = 0.3,
          infecundability = 9)
  ix <- p$indices; lv <- p$levels
  expect_equal(lv[["TF"]], 15.3)
  expect_equal(lv[["TN"]], ix[["Ci"]] * lv[["TF"]])
  expect_equal(lv[["TM"]], ix[["Cc"]] * ix[["Ca"]] * lv[["TN"]])
  expect_equal(lv[["TFR"]], ix[["Cm"]] * lv[["TM"]])
  expect_equal(lv[["TFR"]], prod(ix) * 15.3)
  # the shares split ln(TF / TFR) among the indices
  expect_equal(sum(p$shares), 1)
  expect_equal(unname(p$shares), unname(log(1 / ix) / log(15.3 / lv[["TFR"]])))
  expect_true(all(p$shares >= 0 & p$shares <= 1))
})

test_that("each index is one when its determinant is absent", {
  all_married <- transform(sched, married = 1)
  p <- pd(all_married, age = "age", asfr = "asfr", married = "married",
          contraception = 0, effectiveness = 0.9, abortion = 0,
          infecundability = 1.5)
  expect_equal(unname(p$indices), c(1, 1, 1, 1))
  expect_equal(p$levels[["TFR"]], 15.3)
  # nothing to share out, and no division by zero
  expect_equal(unname(p$shares), rep(0, 4))
  # with only contraception at work, it takes the whole reduction
  q <- pd(all_married, age = "age", asfr = "asfr", married = "married",
          contraception = 0.5, effectiveness = 0.9, infecundability = 1.5)
  expect_equal(q$shares[["Cc"]], 1)
})

test_that("the age schedule and the two totals give the same marriage index", {
  a <- pd(sched, age = "age", asfr = "asfr", married = "married",
          contraception = 0.3, effectiveness = 0.85, breastfeeding = 18)
  b <- pd(tfr = 5 * sum(sched$asfr),
          tmfr = 5 * sum(sched$asfr / sched$married),
          contraception = 0.3, effectiveness = 0.85, breastfeeding = 18)
  expect_equal(b$indices, a$indices)
  expect_equal(b$levels, a$levels)
  # an observed TFR given alongside the schedule is the one compared against
  c <- pd(sched, age = "age", asfr = "asfr", married = "married", tfr = 4.5,
          contraception = 0.3, effectiveness = 0.85, breastfeeding = 18)
  expect_equal(c$observed_tfr, 4.5)
  expect_equal(c$indices[["Cm"]], a$indices[["Cm"]])
})

test_that("the total fecundity of a population built by the model is recovered", {
  # choose the determinants, derive the TFR they imply, and feed it back
  for (TF in c(13, 15.3, 17)) {
    Cm <- 0.62; tmfr <- 7.4
    tfr <- Cm * tmfr
    p <- pd(tfr = tfr, tmfr = tmfr, contraception = 0.35, effectiveness = 0.88,
            infecundability = 10, total_fecundity = TF)
    target <- tfr / prod(p$indices)              # fecundity consistent with tfr
    q <- pd(tfr = prod(p$indices) * TF, tmfr = prod(p$indices) * TF / Cm,
            contraception = 0.35, effectiveness = 0.88, infecundability = 10)
    expect_equal(q$implied_fecundity, TF)
    expect_equal(p$implied_fecundity, target)
    expect_equal(p$levels[["TFR"]], prod(p$indices) * TF)
  }
})

test_that("postpartum infecundability rises with breastfeeding", {
  ii <- vapply(c(0, 6, 12, 18, 24, 30, 36), function(B) {
    pd(tfr = 4, tmfr = 6, contraception = 0.2, effectiveness = 0.9,
       breastfeeding = B)$inputs[["i"]]
  }, numeric(1))
  expect_equal(ii[1], 1.753)                 # without breastfeeding
  expect_true(all(diff(ii) > 0))
  # a measured duration takes precedence over the breastfeeding estimate
  p <- pd(tfr = 4, tmfr = 6, contraception = 0.2, effectiveness = 0.9,
          infecundability = 14, breastfeeding = 20)
  expect_equal(p$inputs[["i"]], 14)
})

test_that("proximate_determinants() validates its inputs", {
  expect_error(pd(contraception = 0.2, effectiveness = 0.9,
                  infecundability = 10), "either an age schedule")
  expect_error(pd(tfr = 5, tmfr = 4, contraception = 0.2, effectiveness = 0.9,
                  infecundability = 10), "cannot be below")
  expect_error(pd(tfr = 4, tmfr = 6, contraception = 1.2, effectiveness = 0.9,
                  infecundability = 10), "between 0 and 1")
  expect_error(pd(tfr = 4, tmfr = 6, contraception = 1, effectiveness = 1,
                  infecundability = 10), "must be below 1")
  expect_error(pd(tfr = 4, tmfr = 6, contraception = 0.2, effectiveness = 0.9),
               "infecundability")
  expect_error(pd(tfr = 4, tmfr = 6, contraception = 0.2, effectiveness = 0.9,
                  abortion = -1, infecundability = 10), "at least 0")
  bad <- sched; bad$married[1] <- 0
  expect_error(pd(bad, age = "age", asfr = "asfr", married = "married",
                  contraception = 0.2, effectiveness = 0.9,
                  infecundability = 10), "greater than 0")
  expect_error(pd(sched, age = "age", asfr = "asfr", contraception = 0.2,
                  effectiveness = 0.9, infecundability = 10),
               "'age', 'asfr' and 'married'")
  expect_error(pd(sched, age = "age", asfr = "nope", married = "married",
                  contraception = 0.2, effectiveness = 0.9,
                  infecundability = 10), "Column not found")
})

test_that("the object prints and plots", {
  p <- proximate_determinants(sched, age = "age", asfr = "asfr",
                              married = "married", contraception = 0.3,
                              effectiveness = 0.85, breastfeeding = 18)
  expect_s3_class(p, "dem_proximate")
  expect_s3_class(plot(p), "ggplot")
  out <- capture.output(print(p))
  expect_true(any(grepl("postpartum infecundability", out)))
  expect_true(any(grepl("implied total fecundity", out)))
  expect_false(any(grepl("-0.0%", out, fixed = TRUE)))
  expect_error(plot(pd(tfr = 4, tmfr = 6, contraception = 0.2,
                       effectiveness = 0.9, infecundability = 10)),
               "No plot available")
})
