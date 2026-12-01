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
  expect_equal(AIC(smmspec, sequences = seq5000), -2 * as.numeric(ll) + 2 * get.Kpar(smmspec))
  expect_error(logLik(smmspec), "must be given")
})


test_that("logLik, AIC and BIC work for Markov models", {
  mk <- mm(states = states, init = rep(1/4, 4), k = 1,
           ptrans = matrix(rep(1/4, 16), 4))
  sq <- simulate(mk, nsim = c(1000, 2000), seed = 1)
  em <- suppressMessages(fitmm(sequences = sq, states = states, k = 1))
  expect_equal(logLik(em, sequences = sq), logLik(em))
  expect_equal(AIC(em), -2 * as.numeric(logLik(em)) + 2 * get.Kpar(em))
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


test_that("log-likelihood of a non-parametric model censored at the end", {
  state <- cut(rouenRain$rr, breaks = c(-Inf, 1, 10, Inf), right = FALSE,
               labels = c("D", "W", "H"))
  summer <- format(rouenRain$date, "%m") %in% c("06", "07", "08")
  seqs <- split(as.character(state[summer]), format(rouenRain$date[summer], "%Y"))
  st <- c("D", "W", "H")
  np <- suppressMessages(fitsmm(seqs, st, "fij", cens.end = TRUE))
  ll <- logLik(np)
  expect_true(is.finite(ll))
  # equal to the maximum log-likelihood of the couple Markov chain (Z, U)
  N <- get.Niuj(seqs)[st, , st]
  Niu <- apply(N, c(1, 2), sum)
  m <- N > 0
  ll0 <- sum(N[m] * log((N / array(Niu, dim(N)))[m]))
  ns <- table(factor(sapply(seqs, `[`, 1), levels = st))
  mi <- ns > 0 & np$init > 0
  expect_equal(as.numeric(ll), ll0 + sum(ns[mi] * log(np$init[mi])),
               tolerance = 1e-8)
  # constrained model: smaller log-likelihood, no NaN
  np2 <- suppressMessages(fitsmm(seqs, st, "fi", cens.end = TRUE))
  expect_false(is.nan(logLik(np2)))
  expect_lt(logLik(np2), ll)
})


test_that("data set rouenRain", {
  expect_equal(dim(rouenRain), c(10958L, 2L))
  expect_false(anyNA(rouenRain$rr))
})


# New in smmR 1.0.7 -----------------------------------------------------------

test_that("logLik returns an object of class logLik (df, nobs), used by AIC and BIC", {
  ll <- logLik(est)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), get.Kpar(est))
  expect_equal(attr(ll, "nobs"), sum(lengths(seq5000)))
  expect_equal(nobs(est), sum(lengths(seq5000)))
  expect_equal(stats::AIC(ll), AIC(est))
  expect_equal(stats::BIC(ll), BIC(est))
  expect_s3_class(logLik(smmspec, sequences = seq5000), "logLik")
})


test_that("vcov: closed forms for the transition probabilities and the Poisson parameter", {
  V <- vcov(est)
  co <- coef(est)
  expect_equal(rownames(V), names(co))
  N <- get.processes(seq5000)$counting
  Ni <- N$Ni
  names(Ni) <- states
  # multinomial rows
  expect_equal(V["p(a,c)", "p(a,c)"], unname(co["p(a,c)"] * (1 - co["p(a,c)"]) / Ni["a"]),
               tolerance = 1e-4)
  expect_equal(V["p(a,c)", "p(a,g)"], unname(-co["p(a,c)"] * co["p(a,g)"] / Ni["a"]),
               tolerance = 1e-4)
  expect_equal(V["p(a,c)", "p(c,a)"], 0, tolerance = 1e-8)
  # shifted Poisson: var(lambda) = lambda / (number of sojourn times)
  expect_equal(V["lambda", "lambda"], unname(co["lambda"] / sum(Ni)), tolerance = 1e-4)
})


test_that("vcov of a Markov chain and of a censored parametric model", {
  mk <- mm(states = c("a", "b"), init = c(0.5, 0.5), k = 1,
           ptrans = matrix(c(0.9, 0.1, 0.3, 0.7), 2, byrow = TRUE))
  sq <- simulate(mk, nsim = 2000, seed = 1)
  em <- suppressMessages(fitmm(sq, c("a", "b"), k = 1))
  V <- vcov(em)
  Ni <- table(factor(head(sq[[1]], -1), levels = c("a", "b")))
  expect_equal(V["p(a,b)", "p(a,b)"], unname(em$ptrans[1, 2] * em$ptrans[1, 1] / Ni["a"]))
  pij3 <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), 3, byrow = TRUE)
  x <- smmparametric(c("a", "b", "c"), rep(1/3, 3), pij3, "fi",
                     c("geom", "pois", "dweibull"), matrix(c(0.3, 2, 0.6, NA, NA, 0.8), 3),
                     cens.beg = TRUE, cens.end = TRUE)
  sx <- simulate(x, nsim = rep(200, 20), seed = 2)
  ex <- suppressMessages(fitsmm(sx, c("a", "b", "c"), "fi", c("geom", "pois", "dweibull"),
                                cens.beg = TRUE, cens.end = TRUE))
  se <- sqrt(diag(vcov(ex)))
  expect_true(all(is.finite(se)))
  expect_true(all(se < 0.2))
  expect_error(vcov(suppressMessages(fitsmm(seq5000, states, "f"))), "parametric models only")
})


test_that("print and summary", {
  expect_output(print(smmspec), "Specified parametric semi-Markov model")
  expect_output(print(est), "log-likelihood")
  s <- summary(est)
  expect_s3_class(s, "summary.smmfit")
  expect_equal(colnames(s$coefficients), c("Estimate", "Std. Error"))
  expect_output(print(s), "Std. Error")
})


test_that("sequences given as factors", {
  f <- lapply(seq5000, factor)
  ef <- suppressMessages(fitsmm(f, states, type.sojourn = "f", distr = "pois"))
  expect_equal(coef(ef), coef(est))
  expect_equal(logLik(est, sequences = f), logLik(est))
})


test_that("the initial distribution must sum to one", {
  expect_error(smmparametric(states = states, init = rep(1/2, 4), ptrans = pij,
                             type.sojourn = "f", distr = "pois", param = c(2, NA)),
               "sum")
  expect_error(mm(states = c("a", "b"), init = c(0.7, 0.7), k = 1,
                  ptrans = matrix(c(0.9, 0.1, 0.3, 0.7), 2, byrow = TRUE)), "sum")
})
