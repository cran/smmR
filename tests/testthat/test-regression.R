# Non-regression tests for the bugs fixed in smmR 1.0.6

states <- c("a", "c", "g", "t")
pij <- matrix(c(0, 0.2, 0.5, 0.3,
                0.2, 0, 0.3, 0.5,
                0.3, 0.5, 0, 0.2,
                0.4, 0.2, 0.4, 0), ncol = 4, byrow = TRUE)
smmspec <- smmparametric(states = states, init = rep(1/4, 4), ptrans = pij,
                         type.sojourn = "f", distr = "pois", param = c(2, NA))
seq5000 <- simulate(smmspec, nsim = 5000, seed = 150)
est <- suppressMessages(fitsmm(sequences = seq5000, states = states,
                               type.sojourn = "f", distr = "pois"))


test_that("logLik, AIC and BIC work for fitted semi-Markov models", {
  expect_equal(as.numeric(logLik(est)), -4593.57, tolerance = 1e-6)
  expect_equal(as.numeric(AIC(est)), 9189.141, tolerance = 1e-6)
  expect_equal(as.numeric(BIC(est)), 9195.658, tolerance = 1e-6)
  # the argument 'sequences' can be named or not
  expect_equal(logLik(est, sequences = seq5000), logLik(est))
  expect_equal(logLik(est, seq5000), logLik(est))
  expect_equal(AIC(est, sequences = seq5000), AIC(est))
  expect_equal(BIC(est, sequences = seq5000), BIC(est))
})


test_that("logLik, AIC and BIC work for specified models", {
  ll <- logLik(smmspec, sequences = seq5000)
  expect_true(is.finite(ll))
  expect_equal(AIC(smmspec, sequences = seq5000), -2 * ll + 2 * get.Kpar(smmspec))
  expect_error(logLik(smmspec), "must be given")
})


test_that("logLik, AIC and BIC work for Markov models", {
  mk <- mm(states = states, init = rep(1/4, 4), k = 1,
           ptrans = matrix(rep(1/4, 16), 4))
  sq <- simulate(mk, nsim = c(1000, 2000), seed = 1)
  em <- suppressMessages(fitmm(sequences = sq, states = states, k = 1))
  expect_equal(logLik(em, sequences = sq), logLik(em))
  expect_equal(AIC(em), -2 * logLik(em) + 2 * get.Kpar(em))
  expect_true(is.finite(BIC(mk, sequences = sq)))
})


test_that("the limit distribution is the limit of the transition function", {
  distr <- matrix(c(NA, "pois", "geom", "nbinom",
                    "geom", NA, "pois", "dweibull",
                    "pois", "pois", NA, "geom",
                    "pois", "geom", "geom", NA), 4, 4, byrow = TRUE)
  p1 <- matrix(c(NA, 2, 0.4, 4, 0.7, NA, 5, 0.6, 2, 3, NA, 0.6, 4, 0.3, 0.4, NA),
               4, 4, byrow = TRUE)
  p2 <- matrix(c(NA, NA, NA, 0.6, NA, NA, NA, 0.8, NA, NA, NA, NA, NA, NA, NA, NA),
               4, 4, byrow = TRUE)
  x <- smmparametric(states = states, init = rep(1/4, 4), ptrans = pij,
                     type.sojourn = "fij", distr = distr,
                     param = array(c(p1, p2), c(4, 4, 2)))
  pi <- get.limitDistribution(x)
  P <- get.P(x, k = 300)[1, , 301]
  expect_equal(unname(pi), P, tolerance = 1e-6)
  # pi_j = nu_j m_j / sum_l nu_l m_l
  nu <- get.stationaryDistribution(mm(states = states, init = rep(1/4, 4),
                                      ptrans = pij, k = 1))
  m <- meanSojournTimes(x)
  expect_equal(unname(pi), unname(nu * m / sum(nu * m)), tolerance = 1e-6)
})


test_that("sequences with one state only or of class integer are accepted", {
  p <- get.processes(list(c("a", "a", "a"), c("a", "b")))
  expect_equal(p$Xm[[1]], 3)
  expect_equal(p$Jm[[1]], "a")
  expect_silent(get.Niuj(list(c(1L, 1L, 2L), c(2L, 1L))))
  N <- get.Niuj(list(c("c", "c", "a", "a", "a", "g"), c("a", "g", "g")))
  expect_equal(dimnames(N)[[1]], c("c", "a", "g"))
  expect_equal(N["a", "0", "g"], 1)
})


test_that("output formats", {
  expect_null(dim(convolution(c(0.5, 0.5, 0), c(0.5, 0.5, 0))))
  expect_equal(convolution(c(0.5, 0.5, 0), c(0.5, 0.5, 0)), c(0.25, 0.5, 0.25))
  expect_null(dim(get.f(smmspec, k = 5)))
  expect_equal(names(meanSojournTimes(est)), states)
})


test_that("getKernel() and getProcesses() are deprecated", {
  expect_warning(k1 <- getKernel(est, k = 3), "deprecated")
  expect_equal(k1, get.kernel(est, k = 3))
  expect_warning(getProcesses(list(c("a", "b"))), "deprecated")
})


test_that("the variance of the RG-failure rate is given by the delta method", {
  bmp <- failureRate(est, k = 10, upstates = c("a", "c"), failure.rate = "BMP")
  rg <- failureRate(est, k = 10, upstates = c("a", "c"), failure.rate = "RG")
  expect_equal(unname(rg[, "RG"]), unname(-log(1 - bmp[, "BMP"])))
  expect_equal(unname(rg[, "sigma2"]), unname(bmp[, "sigma2"] / (1 - bmp[, "BMP"])^2))
})


test_that("lengths of the simulated sequences (issue #17)", {
  pij3 <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), 3, byrow = TRUE)
  for (cb in c(FALSE, TRUE)) for (ce in c(FALSE, TRUE)) {
    x <- smmparametric(c("a", "b", "c"), rep(1/3, 3), pij3, "fi",
                       c("geom", "pois", "dweibull"),
                       matrix(c(0.3, 2, 0.6, NA, NA, 0.8), 3),
                       cens.beg = cb, cens.end = ce)
    l <- sapply(1:30, function(s) lengths(simulate(x, nsim = c(100, 50), seed = s)))
    if (!cb && !ce) {
      expect_true(all(l >= c(100, 50)))
    } else {
      expect_true(all(l == c(100, 50)))
    }
  }
})


test_that("the counts are vectors, also when the package is loaded with load_all (issue #18)", {
  p <- get.processes(list(c("a", "b", "b", "a", "a")))
  expect_null(dim(p$counting$Ni))
  expect_null(dim(p$counting$Nk))
})
