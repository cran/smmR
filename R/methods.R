## __________________________________________________________
##
## Methods of generic functions of the package stats and base for the Markov
## and semi-Markov models: print, summary, coef, vcov, nobs
## (and the helper building the "logLik" objects)
## __________________________________________________________


## Builds an object of class "logLik" (attributes df and nobs), so that
## stats::AIC() and stats::BIC() also work on the value of logLik()
.asLogLik <- function(value, object, nobs) {
  structure(as.numeric(value), df = .get.Kpar(object), nobs = nobs,
            class = "logLik")
}


## __________________________________________________________
## Names of the parameters
## __________________________________________________________

## Names of the parameters of each distribution (first and second parameter)
.distrParamNames <- function(distr) {
  switch(distr,
         unif = c("n", NA),
         geom = c("theta", NA),
         pois = c("lambda", NA),
         dweibull = c("q", "beta"),
         nbinom = c("alpha", "prob"),
         c(NA, NA))
}

## Coefficients of a semi-Markov or Markov model, with a description of each
## of them used by vcov() (type, position in ptrans or param)
.coefTable <- function(x) {

  states <- x$states
  rows <- list()

  # Transition probabilities
  if (inherits(x, "mm")) {
    rn <- rownames(x$ptrans)
    if (is.null(rn)) rn <- words(length = x$k, alphabet = states)
    for (i in seq_len(nrow(x$ptrans))) {
      for (j in seq_len(ncol(x$ptrans))) {
        rows[[length(rows) + 1]] <- data.frame(
          name = paste0("p(", rn[i], ",", states[j], ")"), value = x$ptrans[i, j],
          type = "ptrans", i = i, j = j, l = NA, distr = NA, stringsAsFactors = FALSE)
      }
    }
  } else {
    for (i in seq_len(x$s)) {
      for (j in seq_len(x$s)) {
        if (i != j) {
          rows[[length(rows) + 1]] <- data.frame(
            name = paste0("p(", states[i], ",", states[j], ")"), value = x$ptrans[i, j],
            type = "ptrans", i = i, j = j, l = NA, distr = NA, stringsAsFactors = FALSE)
        }
      }
    }
  }

  # Parameters of the sojourn time distributions
  if (inherits(x, "smmparametric")) {
    add <- function(distr, val, lab, i, j) {
      nm <- .distrParamNames(distr)
      for (l in 1:2) {
        if (!is.na(nm[l])) {
          rows[[length(rows) + 1]] <<- data.frame(
            name = paste0(nm[l], lab), value = val[l], type = "param",
            i = i, j = j, l = l, distr = distr, stringsAsFactors = FALSE)
        }
      }
    }
    if (x$type.sojourn == "fij") {
      for (i in seq_len(x$s)) for (j in seq_len(x$s)) {
        if (!is.na(x$distr[i, j])) {
          add(x$distr[i, j], x$param[i, j, ], paste0("(", states[i], ",", states[j], ")"), i, j)
        }
      }
    } else if (x$type.sojourn %in% c("fi", "fj")) {
      for (i in seq_len(x$s)) {
        if (!is.na(x$distr[i])) {
          add(x$distr[i], x$param[i, ], paste0("(", states[i], ")"), i, NA)
        }
      }
    } else {
      add(x$distr, x$param, "", NA, NA)
    }
  }

  do.call(rbind, rows)
}


## __________________________________________________________
## coef
## __________________________________________________________

#' Coefficients, variance-covariance matrix and number of observations of a
#' Markov or semi-Markov model
#'
#' @description Methods of the generic functions [stats::coef],
#'   [stats::vcov] and [stats::nobs] for the Markov and semi-Markov models.
#'
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{p = (p_{ij})}{p = (p_ij)} is the transition matrix of the embedded
#'   Markov chain (of the Markov chain for a model of class `mm`),
#'   \eqn{N_i}{N_i} the number of visits of the state (or word) \eqn{i} followed
#'   by a transition and \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#'   `coef()` returns the transition probabilities \eqn{p_{ij}}{p_ij},
#'   \eqn{i \neq j}{i != j}, named `p(i,j)` (all the \eqn{p_{ij}}{p_ij} for a
#'   Markov model, where \eqn{i} is a word of length \eqn{k}), followed, for a
#'   parametric semi-Markov model, by the parameters of the sojourn time
#'   distributions, named after the parameter and the state(s) concerned:
#'   `n` (uniform), `theta` (geometric), `lambda` (Poisson), `q` and `beta`
#'   (discrete Weibull), `alpha` and `prob` (negative binomial), with the
#'   notation of [smmparametric]; for instance
#'   `lambda(a,b)` for a Poisson distribution of \eqn{f_{ab}}{f_ab}
#'   (`type.sojourn = "fij"`), `q(a)` for a discrete Weibull distribution of
#'   \eqn{f_{a\bullet}}{f_a.} or \eqn{f_{\bullet a}}{f_.a} (`"fi"` or `"fj"`)
#'   and `lambda` for \eqn{f} (`"f"`). The initial distribution is not
#'   included. For a non-parametric semi-Markov model, only the transition
#'   probabilities are returned; the sojourn time distributions are given by
#'   [get.f].
#'
#'   `vcov()` returns the estimated asymptotic variance-covariance matrix of the
#'   maximum likelihood estimators returned by `coef()`, for a fitted model:
#'   \itemize{
#'     \item for a Markov model (class `mmfit`), the transition probabilities
#'       of each row are multinomial:
#'       \eqn{\widehat{\textrm{cov}}(\hat p_{ij}, \hat p_{il}) = \hat p_{ij}
#'       (\mathbf{1}_{\{j = l\}} - \hat p_{il}) / N_i}{cov(p_ij, p_il) =
#'       p_ij (1{j = l} - p_il) / N_i}, and the rows are independent;
#'     \item for a parametric semi-Markov model (class `smmfit`), the matrix is
#'       the inverse of the observed Fisher information, that is of the
#'       Hessian of minus the log-likelihood (including the censored sojourn
#'       times, if any) with respect to the free parameters, computed by
#'       numerical differentiation at the estimate. In each row of \eqn{p},
#'       one probability is computed from the others, so that the matrix of the
#'       \eqn{p_{ij}}{p_ij} is singular. The variances are `NA` for the
#'       parameters of the uniform distributions (an integer parameter, whose
#'       estimator is the largest observed sojourn time) and for the
#'       transition probabilities estimated as 0 or 1;
#'     \item for a non-parametric semi-Markov model, no variance-covariance
#'       matrix is returned (an error is given): the asymptotic variances of
#'       the estimated semi-Markov kernel and of the reliability indicators are
#'       given by [get.kernel], [reliability], [availability], etc. with the
#'       argument `var = TRUE` or in their columns `sigma2`.
#'   }
#'
#'   `nobs()` returns the total length of the sequences used for the
#'   estimation, used by [BIC].
#'
#' @param object An object of S3 class `mm`, `mmfit`, `smm`
#'   ([smmparametric] or [smmnonparametric]) or `smmfit` (`coef()`), or of
#'   class `mmfit` or `smmfit` (`vcov()`, `nobs()`).
#' @param ... Not used.
#'
#' @return `coef()`: a named numeric vector. `vcov()`: a square matrix whose
#'   rows and columns are named as the coefficients. `nobs()`: an integer.
#'
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov
#' Models Toward Applications - Their Use in Reliability and DNA Analysis.
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#'
#' @seealso [summary.smmfit], [fitsmm], [fitmm], [logLik.smmfit]
#'
#' @usage
#' \method{coef}{smm}(object, ...)
#' \method{coef}{mm}(object, ...)
#' \method{vcov}{smmfit}(object, ...)
#' \method{vcov}{mmfit}(object, ...)
#' \method{nobs}{smmfit}(object, ...)
#' \method{nobs}{mmfit}(object, ...)
#'
#' @aliases coef.smm coef.mm vcov.smmfit vcov.mmfit nobs.smmfit nobs.mmfit
#'
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"),
#'                    param = matrix(c(0.3, 2, 0.6, NA, NA, 0.8), nrow = 3))
#' seqs <- simulate(x, nsim = 5000, seed = 1)
#' est <- fitsmm(sequences = seqs, states = states, type.sojourn = "fi",
#'               distr = c("geom", "pois", "dweibull"))
#' coef(est)
#' sqrt(diag(vcov(est)))   # standard errors
#' nobs(est)
#'
#' @testexamples
#' expect_equal(names(coef(est))[7:10], c("theta(a)", "lambda(b)", "q(c)", "beta(c)"))
#' expect_equal(dim(vcov(est)), c(10, 10))
#' expect_equal(nobs(est), sum(lengths(seqs)))
#'
#' @export
#'
coef.smm <- function(object, ...) {
  tab <- .coefTable(object)
  stats::setNames(tab$value, tab$name)
}


#' @export
coef.mm <- function(object, ...) {
  tab <- .coefTable(object)
  stats::setNames(tab$value, tab$name)
}


## __________________________________________________________
## nobs
## __________________________________________________________

#' @export
nobs.smmfit <- function(object, ...) {
  object$M
}

#' @export
nobs.mmfit <- function(object, ...) {
  object$M
}


## __________________________________________________________
## vcov
## __________________________________________________________

#' @export
vcov.mmfit <- function(object, ...) {

  tab <- .coefTable(object)
  processes <- processesMarkov(sequences = object$sequences, states = object$states,
                               k = object$k, verbose = FALSE)
  Ni <- processes$Ni

  V <- matrix(0, nrow(tab), nrow(tab), dimnames = list(tab$name, tab$name))
  for (a in seq_len(nrow(tab))) {
    for (b in seq_len(nrow(tab))) {
      i <- tab$i[a]
      if (tab$i[b] == i && Ni[i] > 0) {
        V[a, b] <- tab$value[a] * ((tab$j[a] == tab$j[b]) - tab$value[b]) / Ni[i]
      }
    }
  }
  V[tab$i %in% which(Ni == 0), ] <- NA
  V[, tab$i %in% which(Ni == 0)] <- NA

  return(V)
}


#' @export
vcov.smmfit <- function(object, ...) {

  if (!inherits(object, "smmparametric")) {
    stop("vcov() is available for the parametric models only. For a non-parametric ",
         "model, the asymptotic variances of the estimated kernel and of the ",
         "reliability indicators are given by get.kernel(var = TRUE), reliability(), ",
         "availability(), etc.")
  }

  tab <- .coefTable(object)
  processes <- processesSemiMarkov(sequences = object$sequences, states = object$states,
                                   verbose = FALSE)

  # Free parameters: in each row of ptrans, the positive probabilities except
  # the last one (computed from the others); the parameters of the
  # distributions other than the uniform one, which are not on the boundary
  isp <- tab$type == "ptrans"
  free <- rep(FALSE, nrow(tab))
  ref <- rep(NA_integer_, nrow(tab)) # index of the reference probability of the row
  for (i in unique(tab$i[isp])) {
    pos <- which(isp & tab$i == i & tab$value > 0 & tab$value < 1)
    if (length(pos) >= 2) {
      free[pos[-length(pos)]] <- TRUE
      ref[pos] <- pos[length(pos)]
    }
  }
  lower <- c(unif = NA, geom = 0, pois = 0, dweibull = 0, nbinom = 0)
  upper <- c(unif = NA, geom = 1, pois = Inf, dweibull = 1, nbinom = Inf)
  for (a in which(!isp)) {
    d <- tab$distr[a]
    if (d != "unif") {
      up <- if (d == "nbinom" && tab$l[a] == 2) 1 else upper[[d]]
      if (d == "dweibull" && tab$l[a] == 2) up <- Inf
      free[a] <- tab$value[a] > lower[[d]] && tab$value[a] < up
    }
  }

  theta0 <- tab$value[free]
  idx <- which(free)

  # Log-likelihood as a function of the free parameters
  setTheta <- function(theta) {
    x <- object
    val <- tab$value
    val[idx] <- theta
    for (a in which(isp & !is.na(ref) & !free)) {
      row <- which(isp & ref %in% a & free)
      val[a] <- 1 - sum(val[row])
    }
    for (a in which(isp)) {
      x$ptrans[tab$i[a], tab$j[a]] <- val[a]
    }
    for (a in which(!isp)) {
      if (x$type.sojourn == "fij") {
        x$param[tab$i[a], tab$j[a], tab$l[a]] <- val[a]
      } else if (x$type.sojourn %in% c("fi", "fj")) {
        x$param[tab$i[a], tab$l[a]] <- val[a]
      } else {
        x$param[tab$l[a]] <- val[a]
      }
    }
    x
  }
  ll <- function(theta) .logLik.smmparametric(x = setTheta(theta), processes = processes)

  # Hessian by central differences
  m <- length(theta0)
  h <- 1e-4 * pmax(abs(theta0), 1e-2)
  H <- matrix(0, m, m)
  f0 <- ll(theta0)
  for (a in seq_len(m)) {
    ea <- replace(numeric(m), a, h[a])
    H[a, a] <- (ll(theta0 + ea) - 2 * f0 + ll(theta0 - ea)) / h[a]^2
    for (b in seq_len(a - 1)) {
      eb <- replace(numeric(m), b, h[b])
      H[a, b] <- H[b, a] <- (ll(theta0 + ea + eb) - ll(theta0 + ea - eb) -
                               ll(theta0 - ea + eb) + ll(theta0 - ea - eb)) / (4 * h[a] * h[b])
    }
  }

  Vfree <- tryCatch(solve(-H), error = function(e) NULL)
  if (is.null(Vfree) || any(!is.finite(Vfree))) {
    warning("The observed Fisher information is not invertible: the variances are NA")
    Vfree <- matrix(NA_real_, m, m)
  }

  # Jacobian of all the coefficients with respect to the free parameters
  J <- matrix(0, nrow(tab), m)
  J[cbind(idx, seq_len(m))] <- 1
  for (a in which(isp & !is.na(ref) & !free)) {
    J[a, ] <- -colSums(J[which(isp & ref %in% a & free), , drop = FALSE])
  }
  V <- J %*% Vfree %*% t(J)
  dimnames(V) <- list(tab$name, tab$name)

  # Coefficients without variance: uniform parameters, parameters on the
  # boundary, transition probabilities equal to 0 or 1
  none <- !free & !(isp & !is.na(ref))
  V[none, ] <- NA
  V[, none] <- NA

  return(V)
}


## __________________________________________________________
## print
## __________________________________________________________

.printVector <- function(v, digits) {
  print(round(v, digits))
}

.printSojourn <- function(x, digits) {
  if (inherits(x, "smmparametric")) {
    cat("Sojourn time distributions (", x$type.sojourn, "):\n", sep = "")
    tab <- .coefTable(x)
    tab <- tab[tab$type == "param", ]
    if (x$type.sojourn == "fij") {
      lab <- paste0(x$states[tab$i], " -> ", x$states[tab$j])
    } else if (x$type.sojourn == "fi") {
      lab <- paste0("from ", x$states[tab$i])
    } else if (x$type.sojourn == "fj") {
      lab <- paste0("to ", x$states[tab$i])
    } else {
      lab <- rep("all", nrow(tab))
    }
    out <- tapply(seq_len(nrow(tab)), factor(lab, levels = unique(lab)), function(r) {
      paste0(tab$distr[r[1]], "(", paste0(sub("\\(.*", "", tab$name[r]), " = ",
                                         signif(tab$value[r], digits), collapse = ", "), ")")
    })
    out <- data.frame(distribution = as.vector(out), row.names = names(out))
    print(out, right = FALSE)
  } else {
    cat("Sojourn time distributions (", x$type.sojourn,
        "): non-parametric, on {1, ..., ", x$kmax, "} (see get.f())\n", sep = "")
  }
}

#' Print a Markov or semi-Markov model
#'
#' @description Methods of the generic function [print] for the Markov and
#'   semi-Markov models, specified ([mm], [smmparametric],
#'   [smmnonparametric]) or fitted ([fitmm], [fitsmm]): the state space, the
#'   initial distribution, the transition matrix, the sojourn time
#'   distributions and, for a fitted model, the log-likelihood and the number
#'   of sequences and of observations.
#'
#' @param x An object of S3 class `mm`, `mmfit`, `smm` or `smmfit`.
#' @param digits Number of significant digits.
#' @param ... Not used.
#' @return `x`, invisibly. The components of `x` are obtained by `x$...`, or
#'   listed by `str(unclass(x))`.
#'
#' @usage
#' \method{print}{smm}(x, digits = 4, ...)
#' \method{print}{smmfit}(x, digits = 4, ...)
#' \method{print}{mm}(x, digits = 4, ...)
#' \method{print}{mmfit}(x, digits = 4, ...)
#'
#' @aliases print.smm print.smmfit print.mm print.mmfit
#'
#' @examples
#' x <- smmparametric(states = c("a", "b"), init = c(0.5, 0.5),
#'                    ptrans = matrix(c(0, 1, 1, 0), 2),
#'                    type.sojourn = "fi", distr = c("geom", "pois"),
#'                    param = matrix(c(0.3, 2, NA, NA), 2))
#' x
#' fitsmm(simulate(x, nsim = 1000, seed = 1), c("a", "b"), "fi",
#'        distr = c("geom", "pois"))
#'
#' @export
#'
print.smm <- function(x, digits = 4, ...) {
  fitted <- inherits(x, "smmfit")
  cat(if (fitted) "Fitted" else "Specified",
      if (inherits(x, "smmparametric")) "parametric" else "non-parametric",
      "semi-Markov model\n")
  cat("States:", x$states, "\n")
  cens <- c("beginning", "end")[c(x$cens.beg, x$cens.end)]
  if (length(cens)) cat("Sequences censored at the", paste(cens, collapse = " and the "), "\n")
  cat("\nInitial distribution:\n")
  .printVector(x$init, digits)
  cat("\nTransition matrix of the embedded Markov chain:\n")
  .printVector(x$ptrans, digits)
  cat("\n")
  .printSojourn(x, digits)
  if (fitted) {
    cat("\nEstimated on ", length(x$sequences), " sequence(s), ", x$M,
        " observations; log-likelihood: ", format(x$logLik, digits = digits + 3),
        " (", .get.Kpar(x), " parameters)\n", sep = "")
  }
  invisible(x)
}

#' @export
print.smmfit <- function(x, digits = 4, ...) {
  print.smm(x, digits = digits, ...)
}

#' @export
print.mm <- function(x, digits = 4, ...) {
  fitted <- inherits(x, "mmfit")
  cat(if (fitted) "Fitted" else "Specified", "Markov chain of order", x$k, "\n")
  cat("States:", x$states, "\n")
  cat("\nInitial distribution:\n")
  .printVector(x$init, digits)
  cat("\nTransition matrix:\n")
  .printVector(x$ptrans, digits)
  if (fitted) {
    cat("\nEstimated on ", length(x$sequences), " sequence(s), ", x$M,
        " observations; log-likelihood: ", format(x$logLik, digits = digits + 3),
        " (", .get.Kpar(x), " parameters)\n", sep = "")
  }
  invisible(x)
}

#' @export
print.mmfit <- function(x, digits = 4, ...) {
  print.mm(x, digits = digits, ...)
}


## __________________________________________________________
## summary
## __________________________________________________________

#' Summary of a fitted Markov or semi-Markov model
#'
#' @description Methods of the generic function [summary] for the fitted
#'   Markov and semi-Markov models ([fitmm], [fitsmm]): the table of the
#'   estimated coefficients with their standard errors (see [coef.smm] and
#'   [vcov.smmfit]), the log-likelihood, the AIC and the BIC.
#'
#' @param object An object of S3 class `mmfit` or `smmfit`.
#' @param x An object of class `summary.smmfit` or `summary.mmfit`.
#' @param digits Number of significant digits.
#' @param ... Not used.
#'
#' @return An object of class `summary.smmfit` or `summary.mmfit`, a list
#'   with the components `model` (description of the model), `coefficients`
#'   (matrix with the columns `Estimate` and `Std. Error`; `NULL` for a
#'   non-parametric semi-Markov model), `nseq` (number of sequences), `nobs`,
#'   `logLik`, `AIC` and `BIC`.
#'
#' @usage
#' \method{summary}{smmfit}(object, ...)
#' \method{summary}{mmfit}(object, ...)
#' \method{print}{summary.smmfit}(x, digits = 4, ...)
#' \method{print}{summary.mmfit}(x, digits = 4, ...)
#'
#' @aliases summary.smmfit summary.mmfit print.summary.smmfit print.summary.mmfit
#'
#' @seealso [coef.smm], [vcov.smmfit], [logLik.smmfit]
#'
#' @examples
#' x <- smmparametric(states = c("a", "b", "c"), init = rep(1/3, 3),
#'                    ptrans = matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0),
#'                                    3, byrow = TRUE),
#'                    type.sojourn = "fi", distr = c("geom", "pois", "dweibull"),
#'                    param = matrix(c(0.3, 2, 0.6, NA, NA, 0.8), nrow = 3))
#' seqs <- simulate(x, nsim = 5000, seed = 1)
#' est <- fitsmm(seqs, c("a", "b", "c"), "fi", distr = c("geom", "pois", "dweibull"))
#' summary(est)
#'
#' @export
#'
summary.smmfit <- function(object, ...) {
  co <- NULL
  if (inherits(object, "smmparametric")) {
    est <- coef(object)
    se <- suppressWarnings(sqrt(diag(vcov(object))))
    co <- cbind(Estimate = est, `Std. Error` = se)
  }
  ll <- logLik(object)
  ans <- list(
    model = paste0(if (inherits(object, "smmparametric")) "parametric" else "non-parametric",
                   " semi-Markov model, sojourn times of type ", object$type.sojourn),
    states = object$states,
    coefficients = co,
    nseq = length(object$sequences),
    nobs = attr(ll, "nobs"),
    logLik = ll,
    AIC = AIC(object),
    BIC = BIC(object)
  )
  class(ans) <- "summary.smmfit"
  ans
}

#' @export
summary.mmfit <- function(object, ...) {
  est <- coef(object)
  se <- sqrt(diag(vcov(object)))
  ll <- logLik(object)
  ans <- list(
    model = paste("Markov chain of order", object$k),
    states = object$states,
    coefficients = cbind(Estimate = est, `Std. Error` = se),
    nseq = length(object$sequences),
    nobs = attr(ll, "nobs"),
    logLik = ll,
    AIC = AIC(object),
    BIC = BIC(object)
  )
  class(ans) <- "summary.mmfit"
  ans
}

#' @export
print.summary.smmfit <- function(x, digits = 4, ...) {
  cat("Fitted", x$model, "\n")
  cat("States:", x$states, "\n")
  if (!is.null(x$coefficients)) {
    cat("\nCoefficients:\n")
    print(signif(x$coefficients, digits))
  } else {
    cat("\n", paste(strwrap(paste(
      "Non-parametric sojourn time distributions: see get.f(). Asymptotic",
      "variances of the kernel and of the reliability indicators: see",
      "get.kernel(var = TRUE), reliability(), ...")), collapse = "\n"), "\n", sep = "")
  }
  cat("\n", x$nseq, " sequence(s), ", x$nobs, " observations\n", sep = "")
  cat("Log-likelihood: ", format(as.numeric(x$logLik), digits = digits + 3),
      " (df = ", attr(x$logLik, "df"), ")\n", sep = "")
  cat("AIC: ", format(x$AIC, digits = digits + 3), ", BIC: ",
      format(x$BIC, digits = digits + 3), "\n", sep = "")
  invisible(x)
}

#' @export
print.summary.mmfit <- function(x, digits = 4, ...) {
  print.summary.smmfit(x, digits = digits, ...)
}
