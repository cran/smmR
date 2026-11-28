# Method to get the conditional sojourn time distribution f
.get.f <- function(x, k) {
  UseMethod(".get.f", x)
}


#' Conditional sojourn time distributions
#'
#' @description Returns the values at times \eqn{1, \dots, k}{1, ..., k} of the
#'   conditional sojourn time distributions of a semi-Markov chain:
#'   \deqn{f_{ij}(l) = P(X_{n + 1} = l \mid J_n = i, J_{n + 1} = j), \quad l \ge 1,}{f_ij(l) = P(X_{n+1} = l | J_n = i, J_{n+1} = j), l >= 1,}
#'   (Barbu and Limnios, 2008, Definition 3.3, p. 46) or, depending on the
#'   type of the model (`type.sojourn`), \eqn{f_i(l)} (depending on the
#'   current state), \eqn{f_j(l)} (depending on the next state) or
#'   \eqn{f(l)} (depending on neither) (Remark 3.3, p. 47). The semi-Markov
#'   kernel is \eqn{q_{ij}(l) = p_{ij} f_{ij}(l)}{q_ij(l) = p_ij f_ij(l)}.
#'
#' @details Notation (see [smmR-package] for the complete description of the
#'   models): \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N} is the embedded Markov
#'   chain with transition matrix \eqn{p} (`ptrans`), \eqn{(X_n)_{n \in
#'   \mathbb{N}^*}}{(X_n), n in N*} the sojourn times and \eqn{s =
#'   \textrm{card}(E)}{s = card(E)}.
#'
#'   There are no instantaneous transitions, so that
#'   \eqn{f(0) = 0}: the values start at time 1. For a nonparametric model
#'   ([smmnonparametric]), the values beyond the maximal sojourn time
#'   \eqn{k_{max}}{kmax} of the model are 0. For a parametric model
#'   ([smmparametric]), the distributions are those of `distr` shifted to
#'   \eqn{\{1, 2, \dots\}}{{1, 2, ...}} (see [smmparametric]); the entries
#'   corresponding to `NA` in `distr` (e.g. the diagonal for `"fij"`) are 0.
#'
#' @param x An object of S3 class `smm` ([smmparametric] or
#'   [smmnonparametric]) or `smmfit` (see [fitsmm]).
#' @param k A strictly positive integer giving the time horizon.
#'
#' @return The values \eqn{f(1), \dots, f(k)}{f(1), ..., f(k)}, with
#'   \eqn{s = \textrm{card}(E)}{s = card(E)}, according to `type.sojourn`:
#'   \item{"fij"}{An array of dimension \eqn{(s, s, k)} whose element
#'     `[i, j, l]` is \eqn{f_{ij}(l)}{f_ij(l)};}
#'   \item{"fi", "fj"}{A matrix of dimension \eqn{(s, k)} whose element
#'     `[i, l]` is \eqn{f_i(l)} (or \eqn{f_j(l)});}
#'   \item{"f"}{A vector of length \eqn{k} whose element \eqn{l} is \eqn{f(l)}.}
#'
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov
#' Models Toward Applications - Their Use in Reliability and DNA Analysis.
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#'
#' @seealso [smmparametric], [smmnonparametric], [fitsmm], [get.kernel]
#'
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' f <- get.f(x, k = 10)   # matrix (3, 10): f_i(l), l = 1, ..., 10
#' round(f, 3)
#' rowSums(get.f(x, k = 200))   # close to 1
#'
#' @export
#'
get.f <- function(x, k) {
  UseMethod("get.f", x)
}


# Method to get the number of parameters of the semi-Markov chain
.get.Kpar <- function(x) {
  UseMethod(".get.Kpar", x)
}


#' Number of parameters of a Markov or semi-Markov model
#'
#' @description Returns the number of parameters of a Markov or semi-Markov
#'   model, used in the computation of the information criteria AIC and BIC
#'   (see [logLik.smm]).
#'
#' @details Notation (see [smmR-package] for the complete description of the
#'   models): \eqn{s = \textrm{card}(E)}{s = card(E)} is the number of states,
#'   \eqn{k} the order of a Markov chain and \eqn{k_{max}}{kmax} the maximal
#'   sojourn time of a nonparametric semi-Markov model.
#'
#'   The number of parameters is:
#'   * Markov chain of order \eqn{k} (`mm`, `mmfit`): the number of free
#'     transition probabilities, \eqn{(s - 1) s^k}{(s - 1) s^k};
#'   * parametric semi-Markov model (`smmparametric`): the number of
#'     parameters of the sojourn time distributions, i.e. the sum over the
#'     distributions of `distr` of 1 (`"geom"`, `"pois"`, `"unif"`) or 2
#'     (`"nbinom"`, `"dweibull"`);
#'   * nonparametric semi-Markov model (`smmnonparametric`) with maximal
#'     sojourn time \eqn{k_{max}}{kmax}: \eqn{s (s - 2) (k_{max} - 1)}{s (s - 2) (kmax - 1)}
#'     for `"fij"`, \eqn{s (k_{max} - 1)}{s (kmax - 1)} for `"fi"` and
#'     `"fj"`, and \eqn{k_{max} - 1}{kmax - 1} for `"f"`.
#'
#' @param x An object of S3 class `mm`, `mmfit`, `smm` ([smmparametric] or
#'   [smmnonparametric]) or `smmfit`.
#'
#' @return A positive integer giving the number of parameters.
#'
#' @seealso [logLik.smm], [mm], [smmparametric], [smmnonparametric]
#'
#' @examples
#' # Markov chain of order 2 on 2 states: (2 - 1) * 2^2 = 4 parameters
#' x <- mm(states = c("a", "b"), init = rep(1/4, 4), k = 2,
#'         ptrans = matrix(c(0.9, 0.1, 0.5, 0.5, 0.2, 0.8, 0.3, 0.7),
#'                         nrow = 4, byrow = TRUE))
#' get.Kpar(x)
#'
#' # Parametric semi-Markov model: geom (1) + pois (1) + dweibull (2) = 4
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' y <- smmparametric(states = c("a", "b", "c"), init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#' get.Kpar(y)
#'
#' @export
#'
get.Kpar <- function(x) {
  UseMethod("get.Kpar", x)
}


#' Limit distribution of a semi-Markov chain
#'
#' @description Computes the limit distribution \eqn{\pi}{pi} of an ergodic
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N},
#'   \eqn{\pi_j = \lim_{k \to \infty} P(Z_k = j)}{pi_j = lim_{k -> infinity} P(Z_k = j)}
#'   (Barbu and Limnios, 2008, Definition 3.14 and Proposition 3.9,
#'   Equation (3.42), p. 65):
#'   \deqn{\pi_j = \frac{\nu_j\, m_j}{\sum_{l \in E} \nu_l\, m_l}, \quad j \in E,}{pi_j = nu_j m_j / sum_{l in E} nu_l m_l, j in E,}
#'   where \eqn{\nu}{nu} is the stationary distribution of the embedded Markov
#'   chain \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N} (transition matrix
#'   `ptrans`) and \eqn{m_j} the mean sojourn time in state \eqn{j} (see
#'   [meanSojournTimes]).
#'
#' @details Notation (see [smmR-package] for the complete description of the
#'   models): \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov
#'   chain, \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N} its embedded Markov
#'   chain, \eqn{m_j} the mean sojourn time in \eqn{j} and \eqn{s =
#'   \textrm{card}(E)}{s = card(E)}.
#'
#'   The mean sojourn times are computed from the semi-Markov kernel up
#'   to time `klim` (the series are truncated). The limit distribution of a
#'   semi-Markov chain is in general different from the stationary
#'   distribution \eqn{\nu}{nu} of its embedded Markov chain: the states with
#'   long sojourns have a larger weight. The Markov renewal chain is assumed
#'   aperiodic, irreducible and with finite mean sojourn times (assumptions of
#'   Proposition 3.9).
#'
#' @param x An object of S3 class `smm` ([smmparametric] or
#'   [smmnonparametric]) or `smmfit` (see [fitsmm]).
#' @param klim Optional. The time horizon used to approximate the series in the
#'   computation of the mean sojourn times \eqn{m} (cf. [meanSojournTimes]).
#'
#' @return A vector of length \eqn{s = \textrm{card}(E)}{s = card(E)} giving
#'   the values of the limit distribution.
#'
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov
#' Models Toward Applications - Their Use in Reliability and DNA Analysis.
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#'
#' @seealso [meanSojournTimes], [get.P], [get.stationaryDistribution]
#'
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' get.limitDistribution(x)
#'
#' # Each row of the transition function P(k) tends to the limit distribution
#' get.P(x, k = 300)[, , 301]
#'
#' @export
#'
get.limitDistribution <- function(x, klim = 10000) {
  UseMethod("get.limitDistribution", x)
}


#' Stationary distribution of a Markov chain
#'
#' @description Computes the stationary distribution \eqn{\mu}{mu} of a Markov
#'   chain \eqn{(Z_n)_{n \in \mathbb{N}}}{(Z_n), n in N} with transition
#'   matrix \eqn{P}, i.e. the probability vector solution of
#'   \eqn{\mu P = \mu}{mu P = mu}.
#'
#' @details Notation (see [smmR-package] for the complete description of the
#'   models): \eqn{(Z_n)_{n \in \mathbb{N}}}{(Z_n), n in N} is a Markov chain of
#'   order \eqn{k} on \eqn{E}, with \eqn{s = \textrm{card}(E)}{s = card(E)} and
#'   transition matrix `ptrans` of dimension \eqn{(s^k, s)}.
#'
#'   For a Markov chain of order \eqn{k > 1}, `ptrans` (of dimension
#'   \eqn{(s^k, s)}{(s^k, s)}) is first written as the transition matrix of
#'   the Markov chain of order 1 of the words of length \eqn{k}, of dimension
#'   \eqn{(s^k, s^k)}{(s^k, s^k)}; the stationary distribution is then a
#'   distribution on these words.
#'
#'   The chain is assumed irreducible, so that the stationary distribution is
#'   unique. For semi-Markov chains, see [get.limitDistribution].
#'
#' @param x An object of S3 class `mm` (see [mm]) or `mmfit` (see [fitmm]).
#'
#' @return A vector of length \eqn{s^k} (named with the words of length
#'   \eqn{k} for \eqn{k > 1}) giving the values of the stationary
#'   distribution; for \eqn{k = 1}, a vector of length
#'   \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#' @seealso [mm], [fitmm], [get.limitDistribution]
#'
#' @examples
#' x <- mm(states = c("a", "b"), init = c(0.5, 0.5), k = 1,
#'         ptrans = matrix(c(0.9, 0.1, 0.3, 0.7), nrow = 2, byrow = TRUE))
#' get.stationaryDistribution(x)   # 0.75 0.25
#'
#' # Order 2: distribution on the words "aa", "ab", "ba", "bb"
#' y <- mm(states = c("a", "b"), init = rep(1/4, 4), k = 2,
#'         ptrans = matrix(c(0.9, 0.1, 0.5, 0.5, 0.2, 0.8, 0.3, 0.7),
#'                         nrow = 4, byrow = TRUE))
#' get.stationaryDistribution(y)
#'
#' @export
#'
get.stationaryDistribution <- function(x) {
  UseMethod("get.stationaryDistribution", x)
}


#' Log-likelihood Function
#' 
#' @description Computation of the log-likelihood for a semi-Markov model
#' 
#' @param x An object for which the log-likelihood can be computed.
#' @param processes An object of class `processes`.
#' 
#' @noRd
#' 
.logLik <- function(x, processes) {
  UseMethod(".logLik", x)
}

#' Method to get the semi-Markov kernel \eqn{q}
#' 
#' @description Computes the semi-Markov kernel \eqn{q_{ij}(k)}.
#' 
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N} its embedded Markov chain
#'   (initial distribution `init`, transition matrix \eqn{p} = `ptrans`),
#'   \eqn{(X_n)_{n \in \mathbb{N}^*}}{(X_n), n in N*} the sojourn times,
#'   \eqn{q_{ij}(k) = p_{ij} f_{ij}(k)}{q_ij(k) = p_ij f_ij(k)} the semi-Markov
#'   kernel and \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param k A positive integer giving the time horizon.
#' @param var Logical. If `TRUE` the asymptotic variance is computed.
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function) for the asymptotic variance.
#' @return An array giving the value of \eqn{q_{ij}(k)} at each time between 0 
#'   and `k` if `var = FALSE`. If `var = TRUE`, a list containing the 
#'   following components:
#'   \describe{
#'    \item{x: }{an array giving the value of \eqn{q_{ij}(k)} at each time 
#'      between 0 and `k`;}
#'    \item{sigma2: }{an array giving the asymptotic variance of the estimator 
#'      \eqn{\sigma_{q}^{2}(i, j, k)}.}
#'  }
#'  
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' q <- get.kernel(x, k = 5)
#' q[, , 3]   # q(2)
#'
#' # The kernel sums to 1 over the next states and the times (k large)
#' rowSums(apply(get.kernel(x, k = 200), c(1, 2), sum))
#'
#' @export
#' 
get.kernel <- function(x, k, var = FALSE, klim = 10000) {
  UseMethod("get.kernel", x)
}

#' Mean Sojourn Times Function
#' 
#' @description The mean sojourn time is the mean time spent in each state.
#' 
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N} is the embedded Markov chain,
#'   \eqn{(X_n)_{n \in \mathbb{N}^*}}{(X_n), n in N*} the sojourn times, \eqn{H_i}
#'   the cumulative distribution function of the sojourn time in state \eqn{i} and
#'   \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#'   Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}.
#'   
#'   We are interested in investigating the mean sojourn times of a 
#'   discrete-time semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose
#'   that the evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The state of the system is given 
#'   at each instant \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}.
#'   
#'   Let \eqn{T = (T_{n})_{n \in \mathbb{N}}} denote the successive time points when 
#'   state changes in \eqn{(Z_{n})_{n \in \mathbb{N}}} occur and let also 
#'   \eqn{J = (J_{n})_{n \in \mathbb{N}}} denote the successively visited states at 
#'   these time points.
#'   
#'   The mean sojourn times vector is defined as follows:
#'   
#'   \deqn{m_{i} = E[T_{1} | Z_{0} = j] = \sum_{k \geq 0} (1 - P(T_{n + 1} - T_{n} \leq k | J_{n} = j)) = \sum_{k \geq 0} (1 - H_{j}(k)),\ i \in E}
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param states Vector giving the states for which the mean sojourn time 
#'   should be computed. `states` is a subset of \eqn{E}.
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function).
#' @return A vector of length \eqn{s = \textrm{card}(E)}{s = card(E)} giving the values of the 
#'   mean sojourn times for each state \eqn{i \in E}.
#' 
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' meanSojournTimes(x)
#' meanSojournTimes(x, states = c("a", "b"))
#'
#' @export
#' 
meanSojournTimes <- function(x, states = x$states, klim = 10000) {
  UseMethod("meanSojournTimes", x)
}


#' Method to get the mean recurrence times \eqn{\mu}
#' 
#' @description Method to get the mean recurrence times \eqn{\mu}.
#' 
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N} is the embedded Markov chain,
#'   \eqn{(X_n)_{n \in \mathbb{N}^*}}{(X_n), n in N*} the sojourn times, \eqn{H_i}
#'   the cumulative distribution function of the sojourn time in state \eqn{i} and
#'   \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#'   Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}.
#'   
#'   We are interested in investigating the mean recurrence times of a 
#'   discrete-time semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose
#'   that the evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The state of the system is given 
#'   at each instant \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}.
#'   
#'   Let \eqn{T = (T_{n})_{n \in \mathbb{N}}} denote the successive time points when 
#'   state changes in \eqn{(Z_{n})_{n \in \mathbb{N}}} occur and let also 
#'   \eqn{J = (J_{n})_{n \in \mathbb{N}}} denote the successively visited states at 
#'   these time points.
#'   
#'   The mean recurrence of an arbitrary state \eqn{j \in E} is given by:
#'   
#'   \deqn{\mu_{jj} = \frac{\sum_{i \in E} \nu(i) m_{i}}{\nu(j)}}
#'   
#'   where \eqn{(\nu(1),\dots,\nu(s))} is the stationary distribution of the 
#'   embedded Markov chain \eqn{(J_{n})_{n \in \mathbb{N}}} and \eqn{m_{i}} is the mean 
#'   sojourn time in state \eqn{i \in E} (see [meanSojournTimes] function for 
#'   the computation).
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function).
#' @return A vector giving the mean recurrence time 
#'   \eqn{(\mu_{i})_{i \in [1,\dots,s]}}.
#' 
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' meanRecurrenceTimes(x)
#'
#' @export
#' 
meanRecurrenceTimes <- function(x, klim = 10000) {
  UseMethod("meanRecurrenceTimes", x)
}

#' Reliability Function
#' 
#' @description Consider a system \eqn{\mathcal{S}}{S} starting to function at time 
#'   \eqn{k = 0}. The reliability or the survival function of \eqn{\mathcal{S}}{S} 
#'   at time \eqn{k \in \mathbb{N}} is the probability that the system has functioned 
#'   without failure in the period \eqn{[0, k]}.
#'   
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{E = U \cup D}{E = U u D} the partition into up and down states, \eqn{s =
#'   \textrm{card}(E)}{s = card(E)}, \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}
#'   and \eqn{T_D} the first passage time to \eqn{D}.
#'
#'   Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}. 
#'   Denote by \eqn{U = \{1,\dots,s_1\}} the subset of operational states of 
#'   the system (the up states) and by \eqn{D = \{s_1 + 1,\dots, s\}} the 
#'   subset of failure states (the down states), with \eqn{0 < s_1 < s} 
#'   (obviously, \eqn{E = U \cup D} and \eqn{U \cap D = \emptyset}, 
#'   \eqn{U \neq \emptyset,\ D \neq \emptyset}). One can think of the states 
#'   of \eqn{U} as different operating modes or performance levels of the 
#'   system, whereas the states of \eqn{D} can be seen as failures of the 
#'   systems with different modes.
#'   
#'   We are interested in investigating the reliability of a discrete-time 
#'   semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose that the 
#'   evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The system starts to work at 
#'   instant \eqn{0} and the state of the system is given at each instant 
#'   \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}, for a certain 
#'   \eqn{i \in U}, means that the system \eqn{\mathcal{S}}{S} is in operating mode 
#'   \eqn{i} at time \eqn{k}, whereas \eqn{\{Z_k = j\}}, for a certain 
#'   \eqn{j \in D}, means that the system is not operational at time \eqn{k} 
#'   due to the mode of failure \eqn{j} or that the system is under the 
#'   repairing mode \eqn{j}.
#'   
#'   Let \eqn{T_D} denote the first passage time in subset \eqn{D}, called 
#'   the lifetime of the system, i.e.,
#'   
#'  \deqn{T_D := \textrm{inf}\{ n \in \mathbb{N};\ Z_n \in D\}\ \textrm{and}\ \textrm{inf}\ \emptyset := \infty.}
#'  
#'  The reliability or the survival function at time \eqn{k \in \mathbb{N}} of a 
#'  discrete-time semi-Markov system is:
#'  
#'  \deqn{R(k) := P(T_D > k) = P(Zn \in U,n = 0,\dots,k)}
#'  
#'  which can be rewritten as follows:
#'  
#'  \deqn{R(k) = \sum_{i \in U} P(Z_0 = i) P(T_D > k | Z_0 = i) = \sum_{i \in U} \alpha_i P(T_D > k | Z_0 = i)}
#'  
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param k A positive integer giving the period \eqn{[0, k]} on which the 
#'   reliability should be computed.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#' @param level Confidence level of the asymptotic confidence interval. Helpful
#'   for an object `x` of class `smmfit`.
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes][meanSojournTimes] function) for the asymptotic 
#'   variance.
#' @return A matrix with \eqn{k + 1} rows, and with columns giving values of 
#'   the reliability, asymptotic variances (`sigma2`), lower (`lwr`) and upper (`upr`) asymptotic confidence limits 
#'   (if `x` is an object of class `smmfit`).
#'  
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov 
#' Models Toward Applications - Their Use in Reliability and DNA Analysis. 
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#' 
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' # Up states "a" and "b", down state "c"
#' reliability(x, k = 10, upstates = c("a", "b"))
#'
#' # Estimation on a simulated sequence
#' seqs <- simulate(x, nsim = 5000, seed = 1)
#' est <- fitsmm(sequences = seqs, states = states, type.sojourn = "fi",
#'               distr = c("geom", "pois", "dweibull"))
#'
#' # Estimated reliability with asymptotic confidence intervals
#' head(reliability(est, k = 10, upstates = c("a", "b")))
#'
#' @export
#' 
reliability <- function(x, k, upstates = x$states, level = 0.95, klim = 10000) {
  UseMethod("reliability", x)
}


#' Maintainability Function
#' 
#' @description For a reparable system \eqn{\mathcal{S}}{S} for which the failure 
#'   occurs at time \eqn{k = 0}, its maintainability at time \eqn{k \in \mathbb{N}} is 
#'   the probability that the system is repaired up to time \eqn{k}, given that
#'   it has failed at time \eqn{k = 0}.
#'   
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{E = U \cup D}{E = U u D} the partition into up and down states, \eqn{s =
#'   \textrm{card}(E)}{s = card(E)}, \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}
#'   and \eqn{T_D} the first passage time to \eqn{D}.
#'
#'   Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}. 
#'   Denote by \eqn{U = \{1,\dots,s_1\}} the subset of operational states of 
#'   the system (the up states) and by \eqn{D = \{s_1 + 1,\dots, s\}} the 
#'   subset of failure states (the down states), with \eqn{0 < s_1 < s} 
#'   (obviously, \eqn{E = U \cup D} and \eqn{U \cap D = \emptyset}, 
#'   \eqn{U \neq \emptyset,\ D \neq \emptyset}). One can think of the states 
#'   of \eqn{U} as different operating modes or performance levels of the 
#'   system, whereas the states of \eqn{D} can be seen as failures of the 
#'   systems with different modes.
#'   
#'   We are interested in investigating the maintainability of a discrete-time 
#'   semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose that the 
#'   evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The system starts to fail at 
#'   instant \eqn{0} and the state of the system is given at each instant 
#'   \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}, for a certain 
#'   \eqn{i \in U}, means that the system \eqn{\mathcal{S}}{S} is in operating mode 
#'   \eqn{i} at time \eqn{k}, whereas \eqn{\{Z_k = j\}}, for a certain 
#'   \eqn{j \in D}, means that the system is not operational at time \eqn{k} 
#'   due to the mode of failure \eqn{j} or that the system is under the 
#'   repairing mode \eqn{j}.
#'   
#'   Thus, we take \eqn{(\alpha_{i} := P(Z_{0} = i))_{i \in U} = 0} and we 
#'   denote by \eqn{T_U} the first hitting time of subset \eqn{U}, called the 
#'   duration of repair or repair time, that is,
#'   
#'   \deqn{T_U := \textrm{inf}\{ n \in \mathbb{N};\ Z_n \in U\}\ \textrm{and}\ \textrm{inf}\ \emptyset := \infty.}
#'   
#'   The maintainability at time \eqn{k \in \mathbb{N}} of a discrete-time semi-Markov 
#'   system is 
#'   
#'   \deqn{M(k) = P(T_U \leq k) = 1 - P(T_{U} > k) = 1 - P(Z_{n} \in D,\ n = 0,\dots,k).}
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param k A positive integer giving the period \eqn{[0, k]} on which the 
#'   maintainability should be computed.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#' @param level Confidence level of the asymptotic confidence interval. Helpful
#'   for an object `x` of class `smmfit`.
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function) for the asymptotic variance.
#' @return A matrix with \eqn{k + 1} rows, and with columns giving values of 
#'   the maintainability, asymptotic variances (`sigma2`), lower (`lwr`) and upper (`upr`) asymptotic confidence limits 
#'   (if `x` is an object of class `smmfit`).
#'  
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov 
#' Models Toward Applications - Their Use in Reliability and DNA Analysis. 
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#' 
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' # Up states "a" and "b", down state "c"
#' maintainability(x, k = 10, upstates = c("a", "b"))
#'
#' @export
#' 
maintainability <- function(x, k, upstates = x$states, level = 0.95, klim = 10000) {
  UseMethod("maintainability", x)
}


#' Availability Function
#' 
#' @description The pointwise (or instantaneous) availability of a system 
#'   \eqn{\mathcal{S}}{S} at time \eqn{k \in \mathbb{N}} is the probability that the system 
#'   is operational at time \eqn{k} (independently of the fact that the system 
#'   has failed or not in \eqn{[0, k)}).
#' 
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{E = U \cup D}{E = U u D} the partition into up and down states, \eqn{s =
#'   \textrm{card}(E)}{s = card(E)}, \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}
#'   and \eqn{T_D} the first passage time to \eqn{D}.
#'
#'   Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}. 
#'   Denote by \eqn{U = \{1,\dots,s_1\}} the subset of operational states of 
#'   the system (the up states) and by \eqn{D = \{s_1 + 1,\dots,s\}} the 
#'   subset of failure states (the down states), with \eqn{0 < s_1 < s} 
#'   (obviously, \eqn{E = U \cup D} and \eqn{U \cap D = \emptyset}, 
#'   \eqn{U \neq \emptyset,\ D \neq \emptyset}). One can think of the states 
#'   of \eqn{U} as different operating modes or performance levels of the 
#'   system, whereas the states of \eqn{D} can be seen as failures of the 
#'   systems with different modes.
#'   
#'   We are interested in investigating the availability of a discrete-time 
#'   semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose that the 
#'   evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The state of the system is given 
#'   at each instant \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}, 
#'   for a certain \eqn{i \in U}, means that the system \eqn{\mathcal{S}}{S} is in 
#'   operating mode \eqn{i} at time \eqn{k}, whereas \eqn{\{Z_k = j\}}, for a 
#'   certain \eqn{j \in D}, means that the system is not operational at time 
#'   \eqn{k} due to the mode of failure \eqn{j} or that the system is under the
#'   repairing mode \eqn{j}.
#'   
#'   The pointwise (or instantaneous) availability of a system \eqn{\mathcal{S}}{S} 
#'   at time \eqn{k \in \mathbb{N}} is the probability that the system is operational 
#'   at time \eqn{k} (independently of the fact that the system has failed or 
#'   not in \eqn{[0, k)}).
#'   
#'   Thus, the pointwise availability of a semi-Markov system at time 
#'   \eqn{k \in \mathbb{N}} is
#'   
#'   \deqn{A(k) = P(Z_k \in U) = \sum_{i \in E} \alpha_i A_i(k),}
#'   
#'   where we have denoted by \eqn{A_i(k)} the conditional availability of the 
#'   system at time \eqn{k \in \mathbb{N}}, given that it starts in state \eqn{i \in E},
#'   
#'   \deqn{A_i(k) = P(Z_k \in U | Z_0 = i).}
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param k A positive integer giving the time at which the availability 
#'   should be computed.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#' @param level Confidence level of the asymptotic confidence interval. Helpful
#'   for an object `x` of class `smmfit`.
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function) for the asymptotic variance.
#' @return A matrix with \eqn{k + 1} rows, and with columns giving values of 
#'   the availability, asymptotic variances (`sigma2`), lower (`lwr`) and upper (`upr`) asymptotic confidence limits 
#'   (if `x` is an object of class `smmfit`).
#'  
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov 
#' Models Toward Applications - Their Use in Reliability and DNA Analysis. 
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#' 
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' # Up states "a" and "b", down state "c"
#' availability(x, k = 10, upstates = c("a", "b"))
#'
#' # Estimation on a simulated sequence
#' seqs <- simulate(x, nsim = 5000, seed = 1)
#' est <- fitsmm(sequences = seqs, states = states, type.sojourn = "fi",
#'               distr = c("geom", "pois", "dweibull"))
#'
#' # Estimated availability with asymptotic confidence intervals
#' head(availability(est, k = 10, upstates = c("a", "b")))
#'
#' @export
#' 
availability <- function(x, k, upstates = x$states, level = 0.95, klim = 10000) {
  UseMethod("availability", x)
}


#' BMP-Failure Rate Function
#' 
#' @description Consider a system \eqn{\mathcal{S}}{S} starting to work at time 
#'   \eqn{k = 0}. The BMP-failure rate at time \eqn{k \in \mathbb{N}} is the conditional 
#'   probability that the failure of the system occurs at time \eqn{k}, given 
#'   that the system has worked until time \eqn{k - 1}.
#' 
#' @details Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}. 
#'   Denote by \eqn{U = \{1,\dots,s_1\}} the subset of operational states of 
#'   the system (the up states) and by \eqn{D = \{s_1 + 1,\dots,s\}} the 
#'   subset of failure states (the down states), with \eqn{0 < s_1 < s} 
#'   (obviously, \eqn{E = U \cup D} and \eqn{U \cap D = \emptyset}, 
#'   \eqn{U \neq \emptyset,\ D \neq \emptyset}). One can think of the states 
#'   of \eqn{U} as different operating modes or performance levels of the 
#'   system, whereas the states of \eqn{D} can be seen as failures of the 
#'   systems with different modes.
#'   
#'   We are interested in investigating the failure rate of a discrete-time 
#'   semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose that the 
#'   evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The system starts to work at 
#'   instant \eqn{0} and the state of the system is given at each instant 
#'   \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}, for a certain 
#'   \eqn{i \in U}, means that the system \eqn{\mathcal{S}}{S} is in operating mode 
#'   \eqn{i} at time \eqn{k}, whereas \eqn{\{Z_k = j\}}, for a certain 
#'   \eqn{j \in D}, means that the system is not operational at time \eqn{k} 
#'   due to the mode of failure \eqn{j} or that the system is under the 
#'   repairing mode \eqn{j}.
#'   
#'   The BMP-failure rate at time \eqn{k \in \mathbb{N}} is the conditional probability 
#'   that the failure of the system occurs at time \eqn{k}, given that the 
#'   system has worked until time \eqn{k - 1}.
#'   
#'   Let \eqn{T_D} denote the first passage time in subset \eqn{D}, called 
#'   the lifetime of the system, i.e.,
#'   
#'   \deqn{T_D := \textrm{inf}\{ n \in \mathbb{N};\ Z_n \in D\}\ \textrm{and}\ \textrm{inf}\ \emptyset := \infty.}
#'   
#'   For a discrete-time semi-Markov system, the failure rate at time 
#'   \eqn{k \geq 1} has the expression:
#'   
#'   \deqn{\lambda(k) := P(T_{D} = k | T_{D} \geq k)}
#'   
#'   We can rewrite it as follows :
#'   
#'   \deqn{\lambda(k) = 1 - \frac{R(k)}{R(k - 1)},\ \textrm{if } R(k - 1) \neq 0;\ \lambda(k) = 0, \textrm{otherwise}}
#'   
#'   The failure rate at time \eqn{k = 0} is defined by \eqn{\lambda(0) := 1 - R(0)},
#'   with \eqn{R} being the reliability function (see [reliability] function).
#'   
#'   The calculation of the reliability \eqn{R} involves the computation of 
#'   many convolutions. It implies that the computation error may be higher 
#'   (in value) than the "true" reliability itself for reliability close to 0.
#'   In order to avoid inconsistent values of the BMP-failure rate, we use the 
#'   following formula:
#'   
#'   \deqn{\lambda(k) = 1 - \frac{R(k)}{R(k - 1)},\ \textrm{if } R(k - 1) \geq \epsilon;\ \lambda(k) = 0, \textrm{otherwise}}
#'   
#'   with \eqn{\epsilon}, the threshold, the parameter `epsilon` in the 
#'   function `failureRateBMP`.
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param k A positive integer giving the period \eqn{[0, k]} on which the 
#'   BMP-failure rate should be computed.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#' @param level Confidence level of the asymptotic confidence interval. Helpful
#'   for an object `x` of class `smmfit`.
#' @param epsilon Threshold below which the reliability is supposed to be 0
#'   because of computation errors (see Details).
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function) for the asymptotic variance.
#' @return A matrix with \eqn{k + 1} rows, and with columns giving values of 
#'   the BMP-failure rate, asymptotic variances (`sigma2`), lower (`lwr`) and upper (`upr`) asymptotic confidence 
#'   limits (if `x` is an object of class `smmfit`).
#'  
#' @noRd
#' 
.failureRateBMP <- function(x, k, upstates = x$states, level = 0.95, epsilon = 1e-3, klim = 10000) {
  UseMethod(".failureRateBMP", x)
}


#' RG-Failure Rate Function
#' 
#' @description Discrete-time adapted failure rate, proposed by D. Roy and 
#'   R. Gupta. Classification of discrete lives. Microelectronics Reliability, 
#'   32(10):1459--1473, 1992.
#'   We call it the RG-failure rate and denote it by \eqn{r(k),\ k \in \mathbb{N}}.
#' 
#' @details Expressing \eqn{r(k)} in terms of the reliability \eqn{R} we obtain 
#'   that the RG-failure rate function for a discrete-time system is given by:
#'   
#'   \deqn{r(k) = - \ln \frac{R(k)}{R(k - 1)},\ \textrm{if } k \geq 1;\ r(k) = - \ln R(0),\ \textrm{if } k = 0}
#'   
#'   for \eqn{R(k) \neq 0}. If \eqn{R(k) = 0}, we set \eqn{r(k) := 0}.
#'   
#'   Note that the RG-failure rate is related to the BMP-failure rate 
#'   (see `.failureRateBMP()` function) by:
#'   
#'   \deqn{r(k) = - \ln (1 - \lambda(k)),\ k \in \mathbb{N}}
#'   
#'   The computation of the RG-failure rate is based on the `.failureRateBMP()` 
#'   function (See `.failureRateBMP()` for details about the parameter `epsilon`).
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param k A positive integer giving the period \eqn{[0, k]} on which the 
#'   RG-failure rate should be computed.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#' @param level Confidence level of the asymptotic confidence interval. Helpful
#'   for an object `x` of class `smmfit`.
#' @param epsilon Threshold below which the reliability is supposed to be 0
#'   because of computation errors (see Details).
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function) for the asymptotic variance.
#' @return A matrix with \eqn{k + 1} rows, and with columns giving values of 
#'   the RG-failure rate, asymptotic variances (`sigma2`), lower (`lwr`) and upper (`upr`) asymptotic confidence 
#'   limits (if `x` is an object of class `smmfit`).
#'  
#' @noRd
#' 
.failureRateRG <- function(x, k, upstates = x$states, level = 0.95, epsilon = 1e-3, klim = 10000) {
  UseMethod(".failureRateRG", x)
}


#' Failure Rate Function
#' 
#' @description Function to compute the BMP-failure rate or the RG-failure rate.
#' 
#'   Consider a system \eqn{\mathcal{S}}{S} starting to work at time 
#'   \eqn{k = 0}. The BMP-failure rate at time \eqn{k \in \mathbb{N}} is the conditional 
#'   probability that the failure of the system occurs at time \eqn{k}, given 
#'   that the system has worked until time \eqn{k - 1}.
#'   
#'   The RG-failure rate is a discrete-time adapted failure rate, proposed by 
#'   D. Roy and R. Gupta. Classification of discrete lives. Microelectronics 
#'   Reliability, 32(10):1459--1473, 1992. We call it the RG-failure rate and 
#'   denote it by \eqn{r(k),\ k \in \mathbb{N}}.
#' 
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{E = U \cup D}{E = U u D} the partition into up and down states, \eqn{s =
#'   \textrm{card}(E)}{s = card(E)}, \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}
#'   and \eqn{T_D} the first passage time to \eqn{D}.
#'
#'   Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}. 
#'   Denote by \eqn{U = \{1,\dots,s_1\}} the subset of operational states of 
#'   the system (the up states) and by \eqn{D = \{s_1 + 1,\dots,s\}} the 
#'   subset of failure states (the down states), with \eqn{0 < s_1 < s} 
#'   (obviously, \eqn{E = U \cup D} and \eqn{U \cap D = \emptyset}, 
#'   \eqn{U \neq \emptyset,\ D \neq \emptyset}). One can think of the states 
#'   of \eqn{U} as different operating modes or performance levels of the 
#'   system, whereas the states of \eqn{D} can be seen as failures of the 
#'   systems with different modes.
#'   
#'   We are interested in investigating the failure rate of a discrete-time 
#'   semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose that the 
#'   evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The system starts to work at 
#'   instant \eqn{0} and the state of the system is given at each instant 
#'   \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}, for a certain 
#'   \eqn{i \in U}, means that the system \eqn{\mathcal{S}}{S} is in operating mode 
#'   \eqn{i} at time \eqn{k}, whereas \eqn{\{Z_k = j\}}, for a certain 
#'   \eqn{j \in D}, means that the system is not operational at time \eqn{k} 
#'   due to the mode of failure \eqn{j} or that the system is under the 
#'   repairing mode \eqn{j}.
#'   
#'   The BMP-failure rate at time \eqn{k \in \mathbb{N}} is the conditional probability 
#'   that the failure of the system occurs at time \eqn{k}, given that the 
#'   system has worked until time \eqn{k - 1}.
#'   
#'   Let \eqn{T_D} denote the first passage time in subset \eqn{D}, called 
#'   the lifetime of the system, i.e.,
#'   
#'   \deqn{T_D := \textrm{inf}\{ n \in \mathbb{N};\ Z_n \in D\}\ \textrm{and}\ \textrm{inf}\ \emptyset := \infty.}
#'   
#'   For a discrete-time semi-Markov system, the failure rate at time 
#'   \eqn{k \geq 1} has the expression:
#'   
#'   \deqn{\lambda(k) := P(T_{D} = k | T_{D} \geq k)}
#'   
#'   We can rewrite it as follows :
#'   
#'   \deqn{\lambda(k) = 1 - \frac{R(k)}{R(k - 1)},\ \textrm{if } R(k - 1) \neq 0;\ \lambda(k) = 0, \textrm{otherwise}}
#'   
#'   The failure rate at time \eqn{k = 0} is defined by \eqn{\lambda(0) := 1 - R(0)},
#'   with \eqn{R} being the reliability function (see [reliability] function).
#'   
#'   The calculation of the reliability \eqn{R} involves the computation of 
#'   many convolutions. It implies that the computation error may be higher 
#'   (in value) than the "true" reliability itself for reliability close to 0.
#'   In order to avoid inconsistent values of the BMP-failure rate, we use the 
#'   following formula:
#'   
#'   \deqn{\lambda(k) = 1 - \frac{R(k)}{R(k - 1)},\ \textrm{if } R(k - 1) \geq \epsilon;\ \lambda(k) = 0, \textrm{otherwise}}
#'   
#'   with \eqn{\epsilon}, the threshold, the parameter `epsilon` in the 
#'   function `failureRate`.
#'   
#'   
#'   Expressing the RG-failure rate \eqn{r(k)} in terms of the reliability 
#'   \eqn{R} we obtain that the RG-failure rate function for a discrete-time 
#'   system is given by:
#'   
#'   \deqn{r(k) = - \ln \frac{R(k)}{R(k - 1)},\ \textrm{if } k \geq 1;\ r(k) = - \ln R(0),\ \textrm{if } k = 0}
#'   
#'   for \eqn{R(k) \neq 0}. If \eqn{R(k) = 0}, we set \eqn{r(k) := 0}.
#'   
#'   Note that the RG-failure rate is related to the BMP-failure rate by:
#'   
#'   \deqn{r(k) = - \ln (1 - \lambda(k)),\ k \in \mathbb{N}}
#'   
#'   For an estimated model (class `smmfit`), the asymptotic variance
#'   \eqn{\sigma_{\lambda}^2(k)}{sigma_lambda^2(k)} of the estimator of the
#'   BMP-failure rate is given by Barbu and Limnios (2008, Theorem 5.4 and
#'   Equation (5.35), p. 119), and the asymptotic variance of the estimator of
#'   the RG-failure rate is obtained by the delta method (Corollary 5.1,
#'   p. 121):
#'   
#'   \deqn{\sigma_r^2(k) = \frac{\sigma_{\lambda}^2(k)}{(1 - \lambda(k))^2}.}{sigma_r^2(k) = sigma_lambda^2(k) / (1 - lambda(k))^2.}
#'   
#'   The confidence limits are
#'   \eqn{\hat{\lambda}(k) \pm z \sqrt{\sigma_{\lambda}^2(k) / M}}{lambda(k) +/- z sqrt(sigma_lambda^2(k) / M)}
#'   (or the same with \eqn{r} and \eqn{\sigma_r^2}{sigma_r^2}), where \eqn{M} is
#'   the total length of the sequences used for the estimation and \eqn{z} the
#'   quantile of order \eqn{(1 + level) / 2} of the standard normal
#'   distribution.
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param k A positive integer giving the period \eqn{[0, k]} on which the 
#'   failure rate should be computed.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#' @param failure.rate Type of failure rate to compute. If `failure.rate = "BMP"` 
#'   (default value), then BMP-failure-rate is computed. If `failure.rate = "RG"`, 
#'   the RG-failure rate is computed.
#' @param level Confidence level of the asymptotic confidence interval. Helpful
#'   for an object `x` of class `smmfit`.
#' @param epsilon Threshold below which the reliability is supposed to be 0
#'   because of computation errors (see Details).
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function) for the asymptotic variance.
#' @return A matrix with \eqn{k + 1} rows, and with columns giving values of 
#'   the BMP-failure rate or RG-failure rate, asymptotic variances (`sigma2`), lower (`lwr`) and upper (`upr`) 
#'   asymptotic confidence limits (if `x` is an object of class `smmfit`).
#'  
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov 
#' Models Toward Applications - Their Use in Reliability and DNA Analysis. 
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#' 
#' R.E. Barlow, A.W. Marshall, and F. Proschan. (1963). Properties of probability 
#' distributions with monotone hazard rate. Ann. Math. Statist., 34, 375-389.
#' 
#' D. Roy and R. Gupta. (1992). Classification of discrete lives. 
#' Microelectron. Reliabil., 32 (10), 1459-1473.
#' 
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' # Up states "a" and "b", down state "c"
#' failureRate(x, k = 10, upstates = c("a", "b"), failure.rate = "BMP")
#' failureRate(x, k = 10, upstates = c("a", "b"), failure.rate = "RG")
#'
#' @export
#' 
failureRate <- function(x, k, upstates = x$states, failure.rate = c("BMP", "RG"), level = 0.95, epsilon = 1e-3, klim = 10000) {
  UseMethod("failureRate", x)
}


#' Mean Time To Failure (MTTF) Function
#' 
#' @description Consider a system \eqn{\mathcal{S}}{S} starting to work at time 
#'   \eqn{k = 0}. The mean time to failure (MTTF) is defined as the mean 
#'   lifetime.
#' 
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{E = U \cup D}{E = U u D} the partition into up and down states, \eqn{s =
#'   \textrm{card}(E)}{s = card(E)}, \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}
#'   and \eqn{T_D} the first passage time to \eqn{D}.
#'
#'   Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}. 
#'   Denote by \eqn{U = \{1,\dots,s_1\}} the subset of operational states of 
#'   the system (the up states) and by \eqn{D = \{s_1 + 1,\dots,s\}} the 
#'   subset of failure states (the down states), with \eqn{0 < s_1 < s} 
#'   (obviously, \eqn{E = U \cup D} and \eqn{U \cap D = \emptyset}, 
#'   \eqn{U \neq \emptyset,\ D \neq \emptyset}). One can think of the states 
#'   of \eqn{U} as different operating modes or performance levels of the 
#'   system, whereas the states of \eqn{D} can be seen as failures of the 
#'   systems with different modes.
#'   
#'   We are interested in investigating the mean time to failure of a 
#'   discrete-time semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose
#'   that the evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The system starts to work at 
#'   instant \eqn{0} and the state of the system is given at each instant 
#'   \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}, for a certain 
#'   \eqn{i \in U}, means that the system \eqn{\mathcal{S}}{S} is in operating mode 
#'   \eqn{i} at time \eqn{k}, whereas \eqn{\{Z_k = j\}}, for a certain 
#'   \eqn{j \in D}, means that the system is not operational at time \eqn{k} 
#'   due to the mode of failure \eqn{j} or that the system is under the 
#'   repairing mode \eqn{j}.
#'   
#'   Let \eqn{T_D} denote the first passage time in subset \eqn{D}, called 
#'   the lifetime of the system, i.e.,
#'   
#'   \deqn{T_D := \textrm{inf}\{ n \in \mathbb{N};\ Z_n \in D\}\ \textrm{and}\ \textrm{inf}\ \emptyset := \infty.}
#'   
#'   The mean time to failure (MTTF) is defined as the mean lifetime, i.e., the
#'   expectation of the hitting time to down set \eqn{D},
#'   
#'   \deqn{MTTF = E[T_{D}]}
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#' @param level Confidence level of the asymptotic confidence interval. Helpful
#'   for an object `x` of class `smmfit`.
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function) for the asymptotic variance.
#' @return A matrix with \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)} rows, and with columns 
#'   giving values of the mean time to failure for each state \eqn{i \in U}, 
#'   asymptotic variances (`sigma2`), lower (`lwr`) and upper (`upr`) asymptotic confidence limits (if `x` is an 
#'   object of class `smmfit`).
#' 
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov 
#' Models Toward Applications - Their Use in Reliability and DNA Analysis. 
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#' 
#' I. Votsi & A. Brouste (2019) Confidence interval for the mean time to 
#' failure in semi-Markov models: an application to wind energy production, 
#' Journal of Applied Statistics, 46:10, 1756-1773
#' 
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' # Up states "a" and "b", down state "c"
#' mttf(x, upstates = c("a", "b"))
#'
#' # Estimation on a simulated sequence
#' seqs <- simulate(x, nsim = 5000, seed = 1)
#' est <- fitsmm(sequences = seqs, states = states, type.sojourn = "fi",
#'               distr = c("geom", "pois", "dweibull"))
#'
#' mttf(est, upstates = c("a", "b"))
#'
#' @export
#' 
mttf <- function(x, upstates = x$states, level = 0.95, klim = 10000) {
  UseMethod("mttf", x)
}


#' Mean Time To Repair (MTTR) Function
#' 
#' @description Consider a system \eqn{\mathcal{S}}{S} that has just failed at time 
#'   \eqn{k = 0}. The mean time to repair (MTTR) is defined as the mean of the 
#'   repair duration.
#'   
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{E = U \cup D}{E = U u D} the partition into up and down states, \eqn{s =
#'   \textrm{card}(E)}{s = card(E)}, \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}
#'   and \eqn{T_D} the first passage time to \eqn{D}.
#'
#'   Consider a system (or a component) \eqn{\mathcal{S}}{S} whose possible 
#'   states during its evolution in time are \eqn{E = \{1,\dots,s\}}. 
#'   Denote by \eqn{U = \{1,\dots,s_1\}} the subset of operational states of 
#'   the system (the up states) and by \eqn{D = \{s_1 + 1,\dots,s\}} the 
#'   subset of failure states (the down states), with \eqn{0 < s_1 < s} 
#'   (obviously, \eqn{E = U \cup D} and \eqn{U \cap D = \emptyset}, 
#'   \eqn{U \neq \emptyset,\ D \neq \emptyset}). One can think of the states 
#'   of \eqn{U} as different operating modes or performance levels of the 
#'   system, whereas the states of \eqn{D} can be seen as failures of the 
#'   systems with different modes.
#'   
#'   We are interested in investigating the mean time to repair of a 
#'   discrete-time semi-Markov system \eqn{\mathcal{S}}{S}. Consequently, we suppose
#'   that the evolution in time of the system is governed by an E-state space 
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}. The system has just failed at 
#'   instant 0 and the state of the system is given at each instant 
#'   \eqn{k \in \mathbb{N}} by \eqn{Z_k}: the event \eqn{\{Z_k = i\}}, for a certain 
#'   \eqn{i \in U}, means that the system \eqn{\mathcal{S}}{S} is in operating mode 
#'   \eqn{i} at time \eqn{k}, whereas \eqn{\{Z_k = j\}}, for a certain 
#'   \eqn{j \in D}, means that the system is not operational at time \eqn{k} 
#'   due to the mode of failure \eqn{j} or that the system is under the 
#'   repairing mode \eqn{j}.
#'   
#'   Let \eqn{T_U} denote the first passage time in subset \eqn{U}, called the 
#'   duration of repair or repair time, i.e.,
#'   
#'   \deqn{T_U := \textrm{inf}\{ n \in \mathbb{N};\ Z_n \in U\}\ \textrm{and}\ \textrm{inf}\ \emptyset := \infty.}
#'   
#'   The mean time to repair (MTTR) is defined as the mean of the repair 
#'   duration, i.e., the expectation of the hitting time to up set \eqn{U},
#'   
#'   \deqn{MTTR = E[T_{U}]}
#'   
#' @param x An object of S3 class `smmfit` or `smm`.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#' @param level Confidence level of the asymptotic confidence interval. Helpful
#'   for an object `x` of class `smmfit`.
#' @param klim Optional. The time horizon used to approximate the series in the 
#'   computation of the mean sojourn times vector \eqn{m} (cf. 
#'   [meanSojournTimes] function) for the asymptotic variance.
#' @return A matrix with \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)} rows, and with columns 
#'   giving values of the mean time to repair for each state \eqn{i \in U}, 
#'   asymptotic variances (`sigma2`), lower (`lwr`) and upper (`upr`) asymptotic confidence limits (if `x` is an 
#'   object of class `smmfit`).
#'  
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov 
#' Models Toward Applications - Their Use in Reliability and DNA Analysis. 
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#' 
#' I. Votsi & A. Brouste (2019) Confidence interval for the mean time to 
#' failure in semi-Markov models: an application to wind energy production, 
#' Journal of Applied Statistics, 46:10, 1756-1773
#' 
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#'
#' # Up states "a" and "b", down state "c"
#' mttr(x, upstates = c("a", "b"))
#'
#' @export
#' 
mttr <- function(x, upstates = x$states, level = 0.95, klim = 10000) {
  UseMethod("mttr", x)
}
