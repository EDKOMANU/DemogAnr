# Rele's coefficients are not reproduced here: the function computes the
# stable-population relation they approximate. It is checked against the
# package's independent stable_population(), on the properties the relation
# must have, and on the Ghana 2021 census.

lt66 <- model_lifetable("CD_West", "female", e0 = 66, graph = FALSE)

# The ratio of children to women in a stable population built by
# stable_population(), with a known GRR.
stable_ratio <- function(g, lt, kids = c(0, 4), women = c(15, 49),
                         srb = 1.05) {
  L5 <- .five_year_L(lt, 75)
  asfr <- numeric(nrow(L5))
  asfr[match(seq(15, 45, 5), L5$age)] <- g * .rele_pattern / 5 * (1 + srb)
  d <- data.frame(age = L5$age, asfr = asfr, Lx = L5$L)
  sp <- stable_population(d, "age", "asfr", "Lx", radix = 1, srb = srb,
                          graph = FALSE)
  cx <- sp$table$cx
  in_rg <- function(rg) d$age >= rg[1] & d$age <= rg[2]
  list(ratio = sum(cx[in_rg(kids)]) * (1 + srb) / sum(cx[in_rg(women)]),
       r = sp$r)
}

test_that("the GRR of a stable population built independently is recovered", {
  for (g in c(1.1, 2.2, 3.3)) {
    st <- stable_ratio(g, lt66)
    r <- rele(st$ratio * 1000, lifetable = lt66, graph = FALSE)
    expect_equal(r$GRR, g, tolerance = 1e-8)
    expect_equal(r$r, st$r, tolerance = 1e-8)
    expect_equal(r$TFR, g * 2.05, tolerance = 1e-8)
  }
})

test_that("the older-children ratios recover the same GRR", {
  for (rg in list(list(c(5, 9), c(20, 54)), list(c(10, 14), c(25, 59)))) {
    st <- stable_ratio(2.4, lt66, kids = rg[[1]], women = rg[[2]])
    r <- rele(st$ratio * 1000, lifetable = lt66, children = rg[[1]],
              women = rg[[2]], graph = FALSE)
    expect_equal(r$GRR, 2.4, tolerance = 1e-8)
  }
})

test_that("the relation behaves as Rele's tables describe", {
  r <- rele(458.8, e0 = 66, graph = FALSE)
  # nearly a straight line, which is why Rele could tabulate it
  expect_gt(r$linear[["r_squared"]], 0.999)
  expect_true(all(diff(r$curve$ratio) > 0))
  # applying the line gives nearly the exact answer
  expect_equal(r$linear[["a"]] + r$linear[["b"]] * 458.8, r$GRR,
               tolerance = 0.01)
  # for the same ratio, more child deaths imply more births
  g <- vapply(c(55, 60, 66, 72), function(e) {
    rele(458.8, e0 = e, graph = FALSE)$GRR
  }, numeric(1))
  expect_true(all(diff(g) < 0))
})

test_that("a ratio from child_woman_ratio() is used with its own age ranges", {
  data(ghpop2021, envir = environment())
  wide <- reshape(ghpop2021, idvar = "Age", timevar = "Sex",
                  direction = "wide")
  kids <- c("Population.Male", "Population.Female")
  cw <- child_woman_ratio(wide, "Age", kids, "Population.Female")
  a <- rele(cw, lifetable = lt66, graph = FALSE)
  b <- rele(cw$ratio, lifetable = lt66, graph = FALSE)
  expect_equal(a$GRR, b$GRR)
  cw5 <- child_woman_ratio(wide, "Age", kids, "Population.Female",
                           child_ages = c(5, 9), women_ages = c(20, 54))
  a5 <- rele(cw5, lifetable = lt66, graph = FALSE)
  expect_equal(a5$children, c(5, 9))
  expect_equal(a5$GRR, rele(cw5$ratio, lifetable = lt66, children = c(5, 9),
                            women = c(20, 54), graph = FALSE)$GRR)
  # per woman and per 1,000 give the same estimate
  expect_equal(rele(cw$ratio / 1000, lifetable = lt66, per = 1,
                    graph = FALSE)$GRR, a$GRR)
})

test_that("Ghana's 2021 census shows fertility falling towards the census", {
  data(ghpop2021, envir = environment())
  wide <- reshape(ghpop2021, idvar = "Age", timevar = "Sex",
                  direction = "wide")
  kids <- c("Population.Male", "Population.Female")
  tfr <- vapply(list(list(c(0, 4), c(15, 49)), list(c(5, 9), c(20, 54)),
                     list(c(10, 14), c(25, 59))), function(rg) {
    cw <- child_woman_ratio(wide, "Age", kids, "Population.Female",
                            child_ages = rg[[1]], women_ages = rg[[2]])
    rele(cw, lifetable = lt66, graph = FALSE)$TFR
  }, numeric(1))
  expect_true(all(diff(tfr) > 0))       # older children, higher past fertility
  expect_true(all(tfr > 2.5 & tfr < 5))
})

test_that("the boys' mortality, the sex ratio and the fertility pattern count", {
  base <- rele(458.8, lifetable = lt66, graph = FALSE)
  # boys survive less well, so fewer of the children are boys and the same
  # ratio needs more births
  male <- rele(458.8, lifetable = lt66, graph = FALSE,
               lifetable_male = model_lifetable("CD_West", "male", e0 = 62,
                                                graph = FALSE))
  expect_gt(male$GRR, base$GRR)
  # more boys per girl: the same ratio needs fewer daughters per woman
  expect_lt(rele(458.8, lifetable = lt66, srb = 1.10, graph = FALSE)$GRR,
            base$GRR)
  # earlier childbearing produces more young children for the same GRR
  early <- c(0.25, 0.35, 0.22, 0.12, 0.05, 0.01, 0)
  late <- c(0.02, 0.12, 0.25, 0.27, 0.22, 0.10, 0.02)
  e <- rele(458.8, lifetable = lt66, pattern = early, graph = FALSE)$GRR
  l <- rele(458.8, lifetable = lt66, pattern = late, graph = FALSE)$GRR
  expect_lt(e, base$GRR)
  expect_gt(l, base$GRR)
  # a pattern given as rates rather than shares is rescaled, so only its
  # shape matters
  raw <- rele(458.8, lifetable = lt66, pattern = late * 0.37, graph = FALSE)$GRR
  expect_equal(raw, l)
  # the documented size of these effects
  expect_equal(e / base$GRR - 1, -0.07, tolerance = 0.2)
  g55 <- rele(458.8, e0 = 55, graph = FALSE)$GRR
  g72 <- rele(458.8, e0 = 72, graph = FALSE)$GRR
  expect_equal(g72 / g55 - 1, -0.08, tolerance = 0.2)
})

test_that("a life table built for a higher mortality level can be supplied", {
  b45 <- brass_lifetable(target_e0 = 45, standard = "GeneralUN",
                         sex = "female", graph = FALSE)
  r <- rele(458.8, lifetable = b45, graph = FALSE)
  expect_equal(r$e0, 45, tolerance = 1e-6)
  expect_gt(r$GRR, rele(458.8, lifetable = lt66, graph = FALSE)$GRR)
})

test_that("rele() validates its inputs", {
  expect_error(rele(458.8), "either 'lifetable' or 'e0'")
  expect_error(rele(458.8, lifetable = lt66, e0 = 66), "either 'lifetable'")
  expect_error(rele(458.8, e0 = 40), "outside the tabulated")
  expect_error(rele(458.8, lifetable = lt66, children = c(0, 3)),
               "five-year groups")
  expect_error(rele(5, lifetable = lt66), "outside what a stable population")
  expect_error(rele(-1, lifetable = lt66), "positive number")
  expect_error(rele(458.8, lifetable = lt66, pattern = 1:3), "seven")
  expect_error(rele(458.8, lifetable = data.frame(Age = 0)), "life table from")
})

test_that("the object prints and plots", {
  r <- rele(458.8, e0 = 66)
  expect_s3_class(r, "dem_rele")
  expect_s3_class(plot(r), "ggplot")
  out <- capture.output(print(r))
  expect_true(any(grepl("GRR  1.6", out)))
  expect_true(any(grepl("Linear relation", out)))
  expect_error(plot(rele(458.8, e0 = 66, graph = FALSE)), "No plot available")
})
