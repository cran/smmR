#' Function to check if an object is of class `smm`
#' 
#' @description `is.smm` returns `TRUE` if `x` is an object of class `smm`.
#' 
#' @param x An arbitrary R object.
#' @return `is.smm` returns `TRUE` or `FALSE` depending on whether `x` is an 
#'   object of class `smm` or not.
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
#' is.smm(x)
#' is.smm("a")
#'
#' @export
#' 
is.smm <- function(x) {
  inherits(x, "smm")
}


# Method to get the limit (stationary) distribution
#' @export
get.limitDistribution.smm <- function(x, klim = 10000) {
  
  p <- .limitDistribution(q = get.kernel(x, k = klim), ptrans = x$ptrans)
  
  return(p)
}


# Method to get the semi-Markov kernel \eqn{q_{Y}}
.get.qy <- function(x, k, upstates = x$states) {
  
  u <- length(upstates)
  
  q <- get.kernel(x = x, k = k)
  
  q11 <- q[which(x$states %in% upstates), which(x$states %in% upstates), , drop = FALSE]
  q12 <- q[which(x$states %in% upstates), which(!(x$states %in% upstates)), , drop = FALSE]
  colq12 <- apply(X = q12, MARGIN = c(1, 3), sum)
  
  qy <-
    array(data = sapply(
      X = 1:(k + 1),
      FUN = function(l)
        rbind(cbind(q11[, , l], colq12[, l]), 0)
    ),
    dim = c(u + 1, u + 1, k + 1))
  
  return(qy)
  
}


#' Semi-Markov kernel \ifelse{html}{\out{q<sub>Y</sub>}}{q_Y} of the chain absorbed in the down states
#'
#' @description For a partition \eqn{E = U \cup D}{E = U u D} of the state
#'   space into up states \eqn{U} (`upstates`) and down states \eqn{D}, computes
#'   the semi-Markov kernel \eqn{q_Y} of the chain
#'   \eqn{(Y_k)_{k \in \mathbb{N}}}{(Y_k), k in N} which coincides with the
#'   semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} up to the
#'   first passage time \eqn{T_D} to \eqn{D}, and which is then absorbed in a
#'   state \eqn{\Delta}{Delta} gathering the states of \eqn{D} (Barbu and
#'   Limnios, 2008, Proposition 5.1 and its second proof, pp. 105-106):
#'   \deqn{q_Y(k) = \left(\begin{array}{cc} q_{11}(k) & q_{12}(k)\, \mathbf{1}_{s - s_1} \\ \mathbf{0} & 0 \end{array}\right),}{q_Y(k) = [ q_11(k)  q_12(k) 1 ; 0  0 ],}
#'   where \eqn{q_{11}}{q_11} and \eqn{q_{12}}{q_12} are the blocks
#'   \eqn{U \times U}{U x U} and \eqn{U \times D}{U x D} of the kernel \eqn{q},
#'   \eqn{s = \textrm{card}(E)}{s = card(E)}, \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}
#'   and \eqn{\mathbf{1}_{s - s_1}}{1} is a column vector of ones.
#'
#' @details Notation (see [smmR-package] for the complete description of the
#'   models): \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov
#'   chain, \eqn{q} its kernel, \eqn{E = U \cup D}{E = U u D} the partition into
#'   up and down states, \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)} and \eqn{T_D} the
#'   first passage time to \eqn{D}.
#'
#'   The chain \eqn{(Y_k)_{k \in \mathbb{N}}}{(Y_k), k in N} is used to
#'   compute the reliability of the system: \eqn{T_D > k} if and only if
#'   \eqn{Y_k \neq \Delta}{Y_k != Delta} (see [get.Py] and [reliability]). The
#'   rows and columns of \eqn{q_Y} are the up states, in the order of
#'   `x$states` (not of `upstates`), followed by \eqn{\Delta}{Delta}.
#'
#' @param x An object of S3 class `smm` ([smmparametric] or
#'   [smmnonparametric]) or `smmfit` (see [fitsmm]).
#' @param k A positive integer giving the time horizon.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#'
#' @return A numeric array of dimension \eqn{(s_1 + 1, s_1 + 1, k + 1)}, where
#'   \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)} is the number of up states,
#'   whose slice \eqn{l + 1} is the matrix \eqn{q_Y(l)}, for
#'   \eqn{l = 0, \dots, k}{l = 0, ..., k}.
#'
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov
#' Models Toward Applications - Their Use in Reliability and DNA Analysis.
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#'
#' @seealso [get.kernel], [get.Py], [reliability], [failureRate]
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
#' # Up states "a" and "b", down state "c" (gathered in Delta)
#' qy <- get.qy(x, k = 10, upstates = c("a", "b"))
#' qy[, , 3]   # q_Y(2): rows/columns "a", "b", Delta
#'
#' @export
#'
get.qy <- function(x, k, upstates = x$states) {
  
  #############################
  # Checking parameters k
  #############################
  
  if (!is.numeric(k)) {
    stop("'k' must be a positive integer")
  }
  
  if ((!((k >= 0) && ((k %% 1) == 0)))) {
    stop("'k' must be a positive integer")
  }
  
  #############################
  # Checking parameters upstates
  #############################
  
  if (!(is.vector(upstates) && (length(unique(upstates)) == length(upstates)))) {
    stop("The subset of state space 'upstates' is not a vector of unique elements")
  }
  
  if (!all(upstates %in% x$states)) {
    stop("Every element of 'upstates' must be in 'states' ('upstates' is a subset of 'states')")
  }
  
  qy <- .get.qy(x = x, k = k, upstates = upstates)
  
  return(qy)
  
}


# Method to compute the value of \eqn{P}
.get.P <- function(x, k, states = x$states, var = FALSE, klim = 10000) {
  
  ###########################################################
  # Compute P, the transition function
  ###########################################################
  
  q <- get.kernel(x = x, k = k)
  q11 <- q[which(x$states %in% states), which(x$states %in% states), , drop = FALSE]
  
  psi <- .get.psi(q = q11)
  
  H <- .get.H(q = q)
  H1 <- H[which(x$states %in% states), which(x$states %in% states), , drop = FALSE]
  B <- array(data = diag(nrow(H1)), dim = dim(H1)) - H1
  
  p <- C_matrixConvolution(psi, B)
  
  
  ###########################################################
  # Compute the variance (See equation (4.29), p.91)
  ###########################################################
  
  if (var) {
    
    Psi <- aperm(a = apply(X = psi, MARGIN = c(1, 2), cumsum), perm = c(2, 3, 1))
    mu <- meanRecurrenceTimes(x = x, klim = klim)
    
    sigma2 <- varP(mu, q, psi, Psi, H)
    sigma2[sigma2 < 0] <- 0 # Handle potential computation errors
    
    return(list(x = p, sigma2 = sigma2))
    
  } else {
    
    return(p)
    
  }
  
}


#' Transition function of a semi-Markov chain
#'
#' @description Computes the transition function \eqn{P} of the semi-Markov
#'   chain \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N},
#'   \eqn{P_{ij}(k) = P(Z_k = j \mid Z_0 = i)}{P_ij(k) = P(Z_k = j | Z_0 = i)}
#'   (Barbu and Limnios, 2008, Definition 3.8, p. 51, and Equation (3.33),
#'   p. 59):
#'   \deqn{P = \psi * (I - H),}{P = psi * (I - H),}
#'   where \eqn{\psi}{psi} is the Markov renewal function ([get.psi]), \eqn{H}
#'   the diagonal matrix of the sojourn time cumulative distribution functions
#'   ([get.H]) and \eqn{*} the matrix convolution product
#'   ([matrixConvolution]).
#'
#' @details Notation (see [smmR-package] for the complete description of the
#'   models): \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov
#'   chain, \eqn{q} its kernel, \eqn{H} and \eqn{\psi}{psi} are defined in [get.H]
#'   and [get.psi], and \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#'   When `states` is a strict subset \eqn{A} of \eqn{E}, the function
#'   computes \eqn{\psi_{AA} * (I - H)_{AA}}{psi_AA * (I - H)_AA}, where
#'   \eqn{\psi_{AA}}{psi_AA} is the Markov renewal function of the restriction
#'   \eqn{q_{AA}}{q_AA} of the kernel to \eqn{A}: its element \eqn{(i, j)} at
#'   time \eqn{k} is the probability that the chain stays in \eqn{A} up to
#'   time \eqn{k} and is in state \eqn{j} at time \eqn{k}, given
#'   \eqn{Z_0 = i}:
#'   \deqn{P(Z_k = j,\ Z_l \in A,\ l = 0, \dots, k \mid Z_0 = i), \quad i, j \in A.}{P(Z_k = j, Z_l in A, l = 0, ..., k | Z_0 = i), i, j in A.}
#'   With \eqn{A = U}, the set of up states, this is the function
#'   \eqn{P_{11}}{P_11} of Barbu and Limnios (2008, Proposition 5.1 and its
#'   second proof, pp. 105-106), and the sum over \eqn{j} of these
#'   probabilities is the reliability of the system starting from \eqn{i}
#'   (see [reliability]).
#'
#'   With `var = TRUE`, the asymptotic variance of the estimator of
#'   \eqn{P_{ij}(k)}{P_ij(k)} is computed (Barbu and Limnios, 2008, Equation
#'   (4.29), p. 91); this is relevant for a fitted model (class `smmfit`).
#'
#' @param x An object of S3 class `smm` ([smmparametric] or
#'   [smmnonparametric]) or `smmfit` (see [fitsmm]).
#' @param k A positive integer giving the time horizon.
#' @param states Vector giving the subset \eqn{A} of states for which the
#'   transition function is computed (by default, all the states; see
#'   Details).
#' @param var Logical. If `TRUE` the asymptotic variance is computed.
#' @param klim Optional. The time horizon used to approximate the series in the
#'   computation of the mean recurrence times (cf. [meanRecurrenceTimes]) for
#'   the asymptotic variance.
#'
#' @return If `var = FALSE`, a numeric array of dimension
#'   \eqn{(a, a, k + 1)}, where \eqn{a = \textrm{card}(A)}{a = card(A)}
#'   (\eqn{a = s} by default), whose slice \eqn{l + 1} is the matrix
#'   \eqn{P(l)}, for \eqn{l = 0, \dots, k}{l = 0, ..., k}; the rows and columns
#'   follow the order of `x$states`. If `var = TRUE`, a list with the
#'   following components:
#'   \item{x}{The array described above;}
#'   \item{sigma2}{An array of the same dimension giving the asymptotic
#'     variances \eqn{\sigma_{P}^{2}(i, j, k)}{sigma_P^2(i, j, k)}.}
#'
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov
#' Models Toward Applications - Their Use in Reliability and DNA Analysis.
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#'
#' @seealso [get.psi], [get.H], [matrixConvolution], [availability],
#'   [reliability], [get.limitDistribution]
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
#' P <- get.P(x, k = 20)
#' P[, , 6]                 # P(5)
#' rowSums(P[, , 21])       # each P(k) is a stochastic matrix
#'
#' # Probability to stay in {"a", "b"} up to time 5
#' Pab <- get.P(x, k = 5, states = c("a", "b"))
#' rowSums(Pab[, , 6])
#'
#' @export
#'
get.P <- function(x, k, states = x$states, var = FALSE, klim = 10000) {
  
  #############################
  # Checking parameters k
  #############################
  
  if (!is.numeric(k)) {
    stop("'k' must be a positive integer")
  }
  
  if ((!((k >= 0) && ((k %% 1) == 0)))) {
    stop("'k' must be a positive integer")
  }
  
  #############################
  # Checking parameters states
  #############################
  
  if (!(is.vector(states) && (length(unique(states)) == length(states)))) {
    stop("The subset of state space 'states' is not a vector of unique elements")
  }
  
  if (!all(states %in% x$states)) {
    stop("Every element of 'states' must be in 'x$states'")
  }
  
  #############################
  # Checking parameters var
  #############################
  
  if (!is.logical(var)) {
    stop("'var' must be equal to TRUE or FALSE")
  }
  
  #############################
  # checking parameters klim
  #############################
  
  if (!is.null(klim)) {
    if (!((klim > 0) && ((klim %% 1) == 0))) {
      stop("'klim' must be a strictly positive integer")
    }
  }
  
  P <- .get.P(x = x, k = k, states = states, var = var, klim = klim)
  
  return(P)
  
}


# Method to compute the value of \eqn{P_{Y}}
.get.Py <- function(x, k, upstates = x$states) {
  
  ###########################################################
  # Compute P, the transition function
  ###########################################################
  
  qy <- .get.qy(x = x, k = k, upstates = upstates)
  
  psi <- .get.psi(qy)
  
  H <- .get.H(q = qy)
  B <- array(data = diag(nrow(H)), dim = dim(H)) - H
  
  p <- C_matrixConvolution(psi, B)
  
  return(p)
  
}


#' Transition function \ifelse{html}{\out{P<sub>Y</sub>}}{P_Y} of the chain absorbed in the down states
#'
#' @description Computes the transition function of the semi-Markov chain
#'   \eqn{(Y_k)_{k \in \mathbb{N}}}{(Y_k), k in N} absorbed in
#'   \eqn{\Delta}{Delta} at the first passage to the down states (see
#'   [get.qy]) (Barbu and Limnios, 2008, Proposition 5.1 and its second proof,
#'   pp. 105-106):
#'   \deqn{P_Y = \psi_Y * (I - H_Y),}{P_Y = psi_Y * (I - H_Y),}
#'   where \eqn{\psi_Y}{psi_Y} and \eqn{H_Y} are computed from the kernel
#'   \eqn{q_Y} as in [get.psi] and [get.H].
#'
#' @details Notation (see [smmR-package] for the complete description of the
#'   models): \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov
#'   chain, \eqn{E = U \cup D}{E = U u D} the partition into up and down states,
#'   \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}, \eqn{T_D} the first passage time to
#'   \eqn{D} and \eqn{q_Y} the kernel of [get.qy].
#'
#'   For an up state \eqn{i \in U}{i in U},
#'   \eqn{P_Y(k)_{i \Delta} = P(T_D \le k \mid Z_0 = i)}{P_Y(k)[i, Delta] = P(T_D <= k | Z_0 = i)},
#'   where \eqn{T_D} is the first passage time to \eqn{D}, so that the
#'   reliability of the system is
#'   \deqn{R(k) = \sum_{i \in U} \alpha_i \left(1 - P_Y(k)_{i \Delta}\right),}{R(k) = sum_{i in U} alpha_i (1 - P_Y(k)[i, Delta]),}
#'   with \eqn{\alpha}{alpha} the initial distribution (see [reliability]).
#'   The rows and columns are the up states, in the order of `x$states`,
#'   followed by \eqn{\Delta}{Delta}.
#'
#' @param x An object of S3 class `smm` ([smmparametric] or
#'   [smmnonparametric]) or `smmfit` (see [fitsmm]).
#' @param k A positive integer giving the time horizon.
#' @param upstates Vector giving the subset of operational states \eqn{U}.
#'
#' @return A numeric array of dimension \eqn{(s_1 + 1, s_1 + 1, k + 1)}, where
#'   \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)} is the number of up states,
#'   whose slice \eqn{l + 1} is the matrix \eqn{P_Y(l)}, for
#'   \eqn{l = 0, \dots, k}{l = 0, ..., k}.
#'
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov
#' Models Toward Applications - Their Use in Reliability and DNA Analysis.
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#'
#' @seealso [get.qy], [get.P], [reliability]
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
#' up <- c("a", "b")
#' Py <- get.Py(x, k = 10, upstates = up)
#' Py[, , 11]   # P_Y(10): rows/columns "a", "b", Delta
#'
#' # Reliability at time 10
#' sum(x$init[1:2] * (1 - Py[1:2, 3, 11]))
#' reliability(x, k = 10, upstates = up)[11, ]
#'
#' @export
#'
get.Py <- function(x, k, upstates = x$states) {
  
  #############################
  # Checking parameters k
  #############################
  
  if (!is.numeric(k)) {
    stop("'k' must be a positive integer")
  }
  
  if ((!((k >= 0) && ((k %% 1) == 0)))) {
    stop("'k' must be a positive integer")
  }
  
  #############################
  # Checking parameters upstates
  #############################
  
  if (!(is.vector(upstates) && (length(unique(upstates)) == length(upstates)))) {
    stop("The subset of state space 'upstates' is not a vector of unique elements")
  }
  
  if (!all(upstates %in% x$states)) {
    stop("Every element of 'upstates' must be in 'states' ('upstates' is a subset of 'states')")
  }
  
  Py <- .get.Py(x = x, k = k, upstates = upstates)
  
  return(Py)
  
}


#' @export
meanSojournTimes.smm <- function(x, states = x$states, klim = 10000) {
  
  #############################
  # Checking parameters states
  #############################
  
  if (!(is.vector(states) && (length(unique(states)) == length(states)))) {
    stop("The subset of state space 'states' is not a vector of unique elements")
  }
  
  if (!all(states %in% x$states)) {
    stop("Every element of 'states' must be in the state space of x")
  }
  
  
  q <- get.kernel(x = x, k = klim)
  H1 <- .get.H(q)[which(x$states %in% states), which(x$states %in% states), , drop = FALSE]
  
  if (dim(H1)[1] != 1) {
    m1 <- apply(1 - apply(H1, 3, diag), 1, sum)
  } else {
    m1 <- sum(1 - H1)
  }
  
  names(m1) <- x$states[which(x$states %in% states)]
  
  return(m1)
}


#' @export
meanRecurrenceTimes.smm <- function(x, klim = 10000) {
  
  nu <- .stationaryDistribution(ptrans = x$ptrans)
  m <- meanSojournTimes(x = x, klim = klim)
  mu <- sum(nu * m) / nu
  
  return(mu)
  
}


#' @export
reliability.smm <- function(x, k, upstates = x$states, level = 0.95, klim = 10000) {
  
  #############################
  # Checking parameters k
  #############################
  
  if (!is.numeric(k)) {
    stop("'k' must be a positive integer")
  }
  
  if ((!((k >= 0) && ((k %% 1) == 0)))) {
    stop("'k' must be a positive integer")
  }
  
  #############################
  # Checking parameters upstates
  #############################
  
  if (!(is.vector(upstates) && (length(unique(upstates)) == length(upstates)))) {
    stop("The subset of state space 'upstates' is not a vector of unique elements")
  }
  
  if (!all(upstates %in% x$states)) {
    stop("Every element of 'upstates' must be in 'states' ('upstates' is a subset of 'states')")
  }
  
  #############################
  # Checking parameters level
  #############################
  
  if (!all(is.numeric(level), length(level) == 1, level >= 0, level <= 1)) {
    stop("'level' must be a numeric value between [0, 1]")
  }
  
  #############################
  # Checking parameters klim
  #############################
  
  if (!is.null(klim)) {
    if (!((klim > 0) && ((klim %% 1) == 0))) {
      stop("'klim' must be a strictly positive integer")
    }
  }
  
  
  ###########################################################
  # Compute R, the reliability
  ###########################################################
  
  # alpha1 <- x$init[which(x$states %in% upstates)]
  # P11 <- .get.P(x = x, k = k, states = upstates)
  # 
  # reliab <-
  #   apply(X = P11, MARGIN = 3, function(x)
  #     rowSums(t(alpha1) %*% x))
  
  alpha1 <- x$init[which(x$states %in% upstates)]
  u <- length(upstates)
  Py <- .get.Py(x = x, k = k, upstates = upstates)
  
  reliab <-
    apply(X = Py, MARGIN = 3, function(x)
      rowSums(t(c(alpha1, 0)) %*% x[, 1:u, drop = FALSE]))
  
  reliab[reliab < 0] <- 0 # Handle potential computation errors when R is close to 0
  
  ###########################################################
  # Compute the variance (See equation (5.29), p.116)
  ###########################################################
  
  q <- .get.qy(x = x, k =  k, upstates = upstates)
  Q <- aperm(apply(q, c(1, 2), cumsum), c(2, 3, 1))
  psi <- .get.psi(q = q)
  Psi <- aperm(a = apply(X = psi, MARGIN = c(1, 2), cumsum), perm = c(2, 3, 1))
  H <- .get.H(q)
  mu1 <- meanRecurrenceTimes(x = x, klim = klim)[which(x$states %in% upstates)]
  
  sigma2 <- as.numeric(varR(alpha1, mu1, q, psi, Psi, H, Q))
  sigma2[sigma2 < 0] <- 0 # Handle potential computation errors
  
  out <- cbind(reliab, sigma2)
  colnames(out) <- c("reliability", "sigma2")
  row.names(out) <- 0:k
  
  return(out)
  
}


#' @export
maintainability.smm <- function(x, k, upstates = x$states, level = 0.95, klim = 10000) {
  
  #############################
  # Checking parameters k
  #############################
  
  if (!is.numeric(k)) {
    stop("'k' must be a positive integer")
  }
  
  if ((!((k >= 0) && ((k %% 1) == 0)))) {
    stop("'k' must be a positive integer")
  }
  
  #############################
  # Checking parameters upstates
  #############################
  
  if (!(is.vector(upstates) && (length(unique(upstates)) == length(upstates)))) {
    stop("The subset of state space 'upstates' is not a vector of unique elements")
  }
  
  if (!all(upstates %in% x$states)) {
    stop("Every element of 'upstates' must be in 'states' ('upstates' is a subset of 'states')")
  }
  
  #############################
  # Checking parameters level
  #############################
  
  if (!all(is.numeric(level), length(level) == 1, level >= 0, level <= 1)) {
    stop("'level' must be a numeric value between [0, 1]")
  }
  
  #############################
  # Checking parameters klim
  #############################
  
  if (!is.null(klim)) {
    if (!((klim > 0) && ((klim %% 1) == 0))) {
      stop("'klim' must be a strictly positive integer")
    }
  }
  
  
  downstates <- x$states[!(x$states %in% upstates)]
  
  reliab <- reliability.smm(x = x, k = k, upstates = downstates, level = level, klim = klim)
  
  out <- cbind(1 - reliab[, 1], reliab[, 2])
  colnames(out) <- c("maintainability", "sigma2")
  row.names(out) <- 0:k
  
  return(out)
  
}


#' @export
availability.smm <- function(x, k, upstates = x$states, level = 0.95, klim = 10000) {
  
  #############################
  # Checking parameters k
  #############################
  
  if (!is.numeric(k)) {
    stop("'k' must be a positive integer")
  }
  
  if ((!((k >= 0) && ((k %% 1) == 0)))) {
    stop("'k' must be a positive integer")
  }
  
  #############################
  # Checking parameters upstates
  #############################
  
  if (!(is.vector(upstates) && (length(unique(upstates)) == length(upstates)))) {
    stop("The subset of state space 'upstates' is not a vector of unique elements")
  }
  
  if (!all(upstates %in% x$states)) {
    stop("Every element of 'upstates' must be in 'states' ('upstates' is a subset of 'states')")
  }
  
  #############################
  # Checking parameters level
  #############################
  
  if (!all(is.numeric(level), length(level) == 1, level >= 0, level <= 1)) {
    stop("'level' must be a numeric value between [0, 1]")
  }
  
  #############################
  # checking parameters klim
  #############################
  
  if (!is.null(klim)) {
    if (!((klim > 0) && ((klim %% 1) == 0))) {
      stop("'klim' must be a strictly positive integer")
    }
  }
  
  
  ###########################################################
  # Compute A, the availability
  ###########################################################
  
  P <- .get.P(x = x, k = k)
  
  avail <-
    apply(X = P[which(x$states %in% upstates), which(x$states %in% upstates), , drop = FALSE],
          MARGIN = 3, function(y)
            rowSums(t(x$init[which(x$states %in% upstates)]) %*% y))
  
  avail[avail < 0] <- 0 # Handle potential computation errors when A is close to 0
  
  ###########################################################
  # Compute the variance (See equation (5.34), p.118)
  ###########################################################
  
  indices_u <- which(x$states %in% upstates) - 1
  
  alpha <- x$init
  
  q <- get.kernel(x = x, k = k)
  Q <- aperm(apply(q, c(1, 2), cumsum), c(2, 3, 1))
  
  psi <- .get.psi(q = q)
  Psi <- aperm(a = apply(X = psi, MARGIN = c(1, 2), cumsum), perm = c(2, 3, 1))
  
  H <- .get.H(q = q)
  mu <- meanRecurrenceTimes(x = x, klim = klim)
  
  sigma2 <- as.numeric(varA(indices_u, alpha, mu, q, psi, Psi, H, Q))
  sigma2[sigma2 < 0] <- 0 # Handle potential computation errors
  
  out <- cbind(avail, sigma2)
  colnames(out) <- c("availability", "sigma2")
  row.names(out) <- 0:k
  
  return(out)
  
}


.failureRateBMP.smm <- function(x, k, upstates = x$states, level = 0.95, epsilon = 1e-3, klim = 10000) {
  
  ###########################################################
  # Compute \lambda, the BMP-failure rate
  ###########################################################
  
  reliab <- reliability(x = x, k = k, upstates = upstates)
  reliab[reliab < epsilon] <- 0
  
  lbda <- rep.int(0, k + 1)
  lbda[1] <- 1 - reliab[1] # k = 0
  
  for (j in 2:(k + 1)) {
    lbda[j] <- ifelse(reliab[j - 1] != 0, 1 - reliab[j] / reliab[j - 1], 0)
  }
  
  lbda[lbda < 0] <- 0 # Handle potential computation errors when \lambda is close to 0
  
  ###########################################################
  # Compute the variance (See equation (5.35), p.119)
  ###########################################################
  
  alpha1 <- x$init[which(x$states %in% upstates)]
  mu1 <- meanRecurrenceTimes(x = x, klim = klim)[which(x$states %in% upstates)]
  
  qy <- .get.qy(x = x, k =  k, upstates = upstates)
  Q <- aperm(apply(qy, c(1, 2), cumsum), c(2, 3, 1))
  
  psi <- .get.psi(q = qy)
  Psi <- aperm(a = apply(X = psi, MARGIN = c(1, 2), cumsum), perm = c(2, 3, 1))
  
  H <- .get.H(qy)
  
  sigma2 <- as.numeric(varBMP(reliab, alpha1, mu1, qy, psi, Psi, H, Q))
  sigma2[sigma2 < 0] <- 0 # Handle potential computation errors
  
  out <- cbind(lbda, sigma2)
  colnames(out) <- c("BMP", "sigma2")
  row.names(out) <- 0:k
  
  return(out)
  
}


.failureRateRG.smm <- function(x, k, upstates = x$states, level = 0.95, epsilon = 1e-3, klim = 10000) {
  
  lbda <- .failureRateBMP.smm(x = x, k = k, upstates = upstates, level = level, epsilon = epsilon, klim = klim)
  
  # r(k) = -log(1 - lambda(k)) and, by the delta method, 
  # sigma_r^2(k) = sigma_lambda^2(k) / (1 - lambda(k))^2 
  # (See Corollary 5.1, p.121)
  out <- cbind(-log(1 - lbda[, 1]), lbda[, 2] / (1 - lbda[, 1])^2)
  colnames(out) <- c("RG", "sigma2")
  row.names(out) <- 0:k
  
  return(out)
  
}


#' @export
failureRate.smm <- function(x, k, upstates = x$states, failure.rate = c("BMP", "RG"), level = 0.95, epsilon = 1e-3, klim = 10000) {
  
  #############################
  # Checking parameters failure.rate
  #############################
  
  failure.rate <- match.arg(failure.rate)
  
  
  if (failure.rate == "BMP") {
    out <- .failureRateBMP.smm(x = x, k = k, upstates = upstates, level = level, epsilon = epsilon, klim = klim)
  } else {
    out <- .failureRateRG.smm(x = x, k = k, upstates = upstates, level = level, epsilon = epsilon, klim = klim)
  }
  
  return(out)
  
}


#' @export
mttf.smm <- function(x, upstates = x$states, level = 0.95, klim = 10000) {
  
  #############################
  # Checking parameters upstates
  #############################
  
  if (!(is.vector(upstates) && (length(unique(upstates)) == length(upstates)))) {
    stop("The subset of state space 'upstates' is not a vector of unique elements")
  }
  
  if (!all(upstates %in% x$states)) {
    stop("Every element of 'upstates' must be in 'states' ('upstates' is a subset of 'states')")
  }
  
  #############################
  # Checking parameters level
  #############################
  
  if (!all(is.numeric(level), length(level) == 1, level >= 0, level <= 1)) {
    stop("'level' must be a numeric value between [0, 1]")
  }
  
  #############################
  # checking parameters klim
  #############################
  
  if (!is.null(klim)) {
    if (!((klim > 0) && ((klim %% 1) == 0))) {
      stop("'klim' must be a strictly positive integer")
    }
  }
  
  
  p11 <- x$ptrans[which(x$states %in% upstates), which(x$states %in% upstates), drop = FALSE]
  
  m1 <- meanSojournTimes(x = x, states = upstates, klim = klim)
  
  if (length(m1) != 1) {
    mttf <- as.vector(solve(diag(nrow(p11)) - p11) %*% m1)
  } else {
    mttf <- as.vector(solve(diag(nrow(p11)) - p11) * m1)
  }
  names(mttf) <- upstates
  
  
  indices_u <- which(x$states %in% upstates) - 1
  indices_d <- which(!(x$states %in% upstates)) - 1
  
  m <- meanSojournTimes(x = x, klim = klim)
  mu <- meanRecurrenceTimes(x = x, klim = klim)
  
  q <- get.kernel(x = x, k = klim)
  
  sigma2 <- as.numeric(varMTTF(indices_u, indices_d, m, mu, x$ptrans, q))
  sigma2[sigma2 < 0] <- 0 # Handle potential computation errors
  
  out <- cbind(mttf, sigma2)
  colnames(out) <- c("mttf", "sigma2")
  
  return(out)
  
}


#' @export
mttr.smm <- function(x, upstates = x$states, level = 0.95, klim = 10000) {
  
  #############################
  # Checking parameters upstates
  #############################
  
  if (!(is.vector(upstates) && (length(unique(upstates)) == length(upstates)))) {
    stop("The subset of state space 'upstates' is not a vector of unique elements")
  }
  
  if (!all(upstates %in% x$states)) {
    stop("Every element of 'upstates' must be in 'states' ('upstates' is a subset of 'states')")
  }
  
  downstates <- x$states[!(x$states %in% upstates)]
  
  out <- mttf.smm(x = x, upstates = downstates, klim = klim, level = 0.95)
  colnames(out) <- c("mttr", "sigma2")
  
  return(out)
  
}


#' Plot function for an object of class smm
#' 
#' @description Displays the densities for the conditional sojourn time 
#'   distributions depending on the current state `i` and on the next state 
#'   `j`.
#'   
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N} its embedded Markov chain
#'   (initial distribution `init`, transition matrix \eqn{p} = `ptrans`),
#'   \eqn{(X_n)_{n \in \mathbb{N}^*}}{(X_n), n in N*} the sojourn times,
#'   \eqn{q_{ij}(k) = p_{ij} f_{ij}(k)}{q_ij(k) = p_ij f_ij(k)} the semi-Markov
#'   kernel and \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#' @param x An object of S3 class `smm` (inheriting from the S3 class 
#'   [smmnonparametric] or [smmparametric]).
#' @param i An element of the state space vector `x$states` giving the current 
#'   state in the following cases: `type.sojourn = "fij"` or `type.sojourn = "fi"`, 
#'   otherwise, `i` is ignored.
#' @param j An element of the state space vector `x$states` giving the next 
#'   state in the following cases: `type.sojourn = "fij"` or `type.sojourn = "fj"`, 
#'   otherwise, `j` is ignored.
#' @param klim An integer giving the limit value for which the density will be 
#'   plotted. If `klim` is `NULL`, then quantile or order 0.95 is used.
#' @param ... Arguments passed to plot.
#' @return None.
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
#' # Sojourn time distribution in state "a" before a transition to "b"
#' plot(x, i = "a", j = "b", klim = 15)
#'
#' @export
#' 
#' @import graphics
#' 
plot.smm <- function(x, i, j, klim = NULL, ...) {
  NextMethod(x)
}


#' Simulates semi-Markov chains
#' 
#' @description Simulates sequences from a semi-Markov model.
#' 
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} is the semi-Markov chain,
#'   \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N} its embedded Markov chain
#'   (initial distribution `init`, transition matrix \eqn{p} = `ptrans`),
#'   \eqn{(X_n)_{n \in \mathbb{N}^*}}{(X_n), n in N*} the sojourn times,
#'   \eqn{q_{ij}(k) = p_{ij} f_{ij}(k)}{q_ij(k) = p_ij f_ij(k)} the semi-Markov
#'   kernel and \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#'   If `nsim` is a single integer then one sequence is simulated; if `nsim`
#'   is a vector of integers, then `length(nsim)` sequences are simulated,
#'   `nsim` giving their respective lengths.
#'
#'   The length of the simulated sequences depends on the censoring of the
#'   model (arguments `cens.beg` and `cens.end` of [smmparametric] and
#'   [smmnonparametric], or of [fitsmm]):
#'   * without censoring (`cens.beg = FALSE` and `cens.end = FALSE`, the
#'     default), all the sojourn times are entirely simulated, the last one
#'     included, so that a sequence can be longer than requested: it stops
#'     at the end of the sojourn in progress at the requested length;
#'   * with censoring at the beginning and/or at the end, the sequences have
#'     exactly the requested lengths (the first and/or the last sojourn times
#'     are cut).
#' 
#' @param object An object of S3 class `smm` (inheriting from the S3 class 
#'   [smmnonparametric] or [smmparametric]).
#' @param nsim An integer or vector of integers (for multiple sequences) 
#'   specifying the length of the sequence(s) (see Details: without
#'   censoring, the sequences can be longer).
#' @param seed Optional. `seed` for the random number generator. 
#'   If no `seed` is given, then seed is set by using the command 
#'   `set.seed(round(as.numeric(Sys.time()))`.
#' @param ... further arguments passed to or from other methods.
#' @return A list of vectors representing the sequences.
#' 
#' @seealso [smmparametric], [smmnonparametric], [fitsmm]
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
#' # Three sequences of lengths 100, 200 and 50
#' seqs <- simulate(x, nsim = c(100, 200, 50), seed = 1)
#' lengths(seqs)
#' head(seqs[[1]], 20)
#'
#' @export
#' 
simulate.smm <- function(object, nsim = 1, seed = NULL, ...) {
  NextMethod(object)
}
