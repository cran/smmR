#' Log-likelihood, AIC and BIC of a Markov or semi-Markov model
#'
#' @description Methods of the generic functions [stats::logLik],
#'   [stats::AIC] and [stats::BIC] for the Markov and semi-Markov models of
#'   the package: models specified by the user ([mm], [smmparametric],
#'   [smmnonparametric]) and fitted models ([fitmm], [fitsmm]).
#'
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{\mathcal{L}}{L} is the likelihood, \eqn{K} the number of parameters of
#'   the model (see [get.Kpar]), \eqn{n} the total length of the sequences and
#'   \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#'   The log-likelihood \eqn{\log \mathcal{L}}{log L} is computed on
#'   the sequences given in the argument `sequences`. For a fitted model
#'   (class `mmfit` or `smmfit`), this argument is optional: by default, the
#'   value computed at the estimation, on the sequences used for the
#'   estimation, is returned. The information criteria are
#'   \deqn{AIC = -2 \log \mathcal{L} + 2 K, \qquad BIC = -2 \log \mathcal{L} + \log(n)\, K,}{AIC = -2 log L + 2 K,  BIC = -2 log L + log(n) K,}
#'   where \eqn{K} is the number of parameters of the model (see [get.Kpar])
#'   and \eqn{n} the total length of the sequences.
#'
#'   For a non-parametric model censored at the end (`cens.end = TRUE`), the
#'   log-likelihood is the one of the Markov chain (state, backward recurrence
#'   time) (Barbu and Limnios, 2008, Proposition 6.1, p. 137). It is `-Inf` if
#'   the model gives a probability 0 to an observed sojourn time, for instance
#'   when the last, censored, sojourn time of a sequence is longer than all the
#'   complete sojourn times used to estimate the model.
#'
#' @param object An object of S3 class `mm`, `mmfit`, `smm`
#'   ([smmparametric] or [smmnonparametric]) or `smmfit`.
#' @param ... The argument `sequences`: a list of vectors representing the
#'   sequences for which the log-likelihood is computed (named
#'   `sequences = ` or given as the first unnamed argument). Required for the
#'   models specified by the user, optional for the fitted models.
#'
#' @return A numeric value: the log-likelihood, the AIC or the BIC.
#'
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov
#' Models Toward Applications - Their Use in Reliability and DNA Analysis.
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#'
#' @seealso [get.Kpar], [fitsmm], [fitmm]
#'
#' @usage
#' \method{logLik}{smmparametric}(object, ...)
#' \method{logLik}{smmnonparametric}(object, ...)
#' \method{logLik}{smmfit}(object, ...)
#' \method{logLik}{mm}(object, ...)
#' \method{logLik}{mmfit}(object, ...)
#'
#' \method{AIC}{smmparametric}(object, ...)
#' \method{AIC}{smmnonparametric}(object, ...)
#' \method{AIC}{smmfit}(object, ...)
#' \method{AIC}{mm}(object, ...)
#' \method{AIC}{mmfit}(object, ...)
#'
#' \method{BIC}{smmparametric}(object, ...)
#' \method{BIC}{smmnonparametric}(object, ...)
#' \method{BIC}{smmfit}(object, ...)
#' \method{BIC}{mm}(object, ...)
#' \method{BIC}{mmfit}(object, ...)
#'
#'
#' @aliases logLik.smmfit AIC.smmfit BIC.smmfit logLik.smmparametric AIC.smmparametric BIC.smmparametric logLik.smmnonparametric AIC.smmnonparametric BIC.smmnonparametric logLik.mm AIC.mm BIC.mm logLik.mmfit AIC.mmfit BIC.mmfit
#'
#' @examples
#' states <- c("a", "c", "g", "t")
#' pij <- matrix(c(0, 0.2, 0.5, 0.3,
#'                 0.2, 0, 0.3, 0.5,
#'                 0.3, 0.5, 0, 0.2,
#'                 0.4, 0.2, 0.4, 0), ncol = 4, byrow = TRUE)
#' x <- smmparametric(states = states, init = rep(1/4, 4), ptrans = pij,
#'                    type.sojourn = "f", distr = "pois", param = c(2, NA))
#' seqs <- simulate(x, nsim = 5000, seed = 150)
#' est <- fitsmm(sequences = seqs, states = states, type.sojourn = "f",
#'               distr = "pois")
#'
#' # Fitted model: value at the estimation
#' logLik(est)
#' AIC(est)
#' BIC(est)
#'
#' # Model specified by the user: the sequences must be given
#' logLik(x, sequences = seqs)
#' AIC(x, sequences = seqs)
#'
#' @name logLik.smm
NULL
