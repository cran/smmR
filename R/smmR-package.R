#' smmR : Semi-Markov Models, Markov Models and Reliability
#' 
#' @description This package performs parametric and non-parametric estimation 
#' and simulation for multi-state discrete-time semi-Markov processes. For the 
#' parametric estimation, several discrete distributions are considered for the
#' sojourn times: Uniform, Geometric, Poisson, Discrete Weibull and Negative 
#' Binomial. The non-parametric estimation concerns the sojourn time 
#' distributions, where no assumptions are done on the shape of distributions. 
#' Moreover, the estimation can be done on the basis of one or several sample 
#' paths, with or without censoring at the beginning or/and at the end of the 
#' sample paths. Estimation and simulation of discrete-time k-th order Markov 
#' chains are also considered.
#' 
#' Semi-Markov models are specified by using the functions `smmparametric()` 
#' and `smmnonparametric()` for parametric and non-parametric specifications 
#' respectively. These functions return objects of S3 class (`smm`, 
#' `smmparametric`) and (`smm`, `smmnonparametric`) respectively (`smm` class 
#' inherits from S3 classes `smmparametric` or `smmnonparametric`). Thus, `smm` 
#' is like a wrapper class for semi-Markov model specifications.
#' 
#' Based on a model specification (an object of class `smm`), it is possible to:
#' \itemize{
#'   \item **simulate** one or several sequences with the method 
#'     `simulate.smm()`;
#'   \item **plot** conditional sojourn time distributions (method 
#'     `plot.smm()`);
#'   \item compute **log-likelihood**, **AIC** and **BIC** criteria (methods 
#'     `logLik()`, `AIC()`, `BIC()`);
#'   \item compute **reliability**, **maintainability**, **availability**, 
#'     **failure rates** (methods `reliability()`, `maintainability()`, 
#'     `availability()`, `failureRate()`).
#' }
#' 
#' Estimations of parametric and non-parametric semi-Markov models can be done 
#' by using the function `fitsmm()`. This function returns an 
#' object of S3 class `smmfit`. The class `smmfit` inherits from classes 
#' (`smm`, `smmparametric`) or (`smm`, `smmnonparametric`).
#' 
#' Based on a fitted/estimated semi-Markov model (an object of class `smmfit`),
#' it is possible to:
#' \itemize{
#'   \item **simulate** one or several sequences with the method 
#'     `simulate.smmfit()`;
#'   \item **plot** estimated conditional sojourn time distributions 
#'     (method `plot.smmfit()`);
#'   \item compute **log-likelihood**, **AIC** and **BIC** criteria (methods 
#'     `logLik()`, `AIC()`, `BIC()`);
#'   \item compute estimated **reliability**, **maintainability**, 
#'     **availability**, **failure rates** and their **confidence intervals** 
#'     (methods `reliability()`, `maintainability()`, `availability()`, 
#'     `failureRate()`).
#' }
#' 
#' @section Notation:
#' The models and the notation follow Barbu and Limnios (2008). The other help
#' pages of the package only recall the notation they use.
#'
#' \subsection{State space}{
#' The state space is a finite set \eqn{E} (the vector `states`) with
#' \eqn{s = \textrm{card}(E)}{s = card(E)} elements; when needed, the states
#' are identified with \eqn{1, \dots, s}{1, ..., s}, in the order of `states`.
#' }
#'
#' \subsection{Semi-Markov chain}{
#' A Markov renewal chain \eqn{(J_n, S_n)_{n \in \mathbb{N}}}{(J_n, S_n), n in N}
#' (Barbu and Limnios, 2008, Definition 3.2, p. 45) is made of:
#' * the successively visited states \eqn{(J_n)_{n \in \mathbb{N}}}{(J_n), n in N},
#'   a Markov chain called the embedded Markov chain, with initial distribution
#'   \eqn{\alpha}{alpha} (`init`) and transition matrix
#'   \eqn{p = (p_{ij})_{i, j \in E}}{p = (p_ij)} (`ptrans`), with
#'   \eqn{p_{ii} = 0}{p_ii = 0} (no transition to the same state);
#' * the jump times \eqn{(S_n)_{n \in \mathbb{N}}}{(S_n), n in N},
#'   \eqn{0 = S_0 < S_1 < S_2 < \dots}{0 = S_0 < S_1 < S_2 < ...}, and the
#'   sojourn times \eqn{(X_n)_{n \in \mathbb{N}^*}}{(X_n), n in N*},
#'   \eqn{X_n = S_n - S_{n - 1}}{X_n = S_n - S_(n-1)}, with values in
#'   \eqn{\{1, 2, \dots\}}{{1, 2, ...}} (no instantaneous transition).
#'
#' The semi-Markov chain \eqn{(Z_k)_{k \in \mathbb{N}}}{(Z_k), k in N} gives the
#' state at each time: \eqn{Z_k = J_{N(k)}}{Z_k = J_N(k)}, where
#' \eqn{N(k) = \max\{n \in \mathbb{N} : S_n \le k\}}{N(k) = max{n : S_n <= k}}
#' is the number of jumps up to time \eqn{k} (Definition 3.7, p. 50). Its
#' backward recurrence time \eqn{(U_k)_{k \in \mathbb{N}}}{(U_k), k in N},
#' \eqn{U_k = k - S_{N(k)}}{U_k = k - S_N(k)}, is the time already spent in the
#' current state; the couple \eqn{(Z_k, U_k)_{k \in \mathbb{N}}}{(Z_k, U_k), k in N}
#' is a Markov chain (Section 6.2.1, p. 137).
#' }
#'
#' \subsection{Semi-Markov kernel and sojourn time distributions}{
#' The semi-Markov kernel (Definition 3.1, p. 44) is
#' \deqn{q_{ij}(k) = P(J_{n + 1} = j, X_{n + 1} = k \mid J_n = i) = p_{ij} f_{ij}(k), \quad i, j \in E,\ k \in \mathbb{N},}{q_ij(k) = P(J_(n+1) = j, X_(n+1) = k | J_n = i) = p_ij f_ij(k),}
#' with \eqn{q_{ij}(0) = 0}{q_ij(0) = 0}, where
#' \eqn{f_{ij}(k) = P(X_{n + 1} = k \mid J_n = i, J_{n + 1} = j)}{f_ij(k) = P(X_(n+1) = k | J_n = i, J_(n+1) = j)}
#' is the conditional sojourn time distribution (Definition 3.3, p. 46).
#' Four types of models are considered (argument `type.sojourn`): \eqn{f_{ij}}{f_ij}
#' depends on the current state \eqn{i} and on the next state \eqn{j} (`"fij"`),
#' only on \eqn{i} (`"fi"`, \eqn{f_i}), only on \eqn{j} (`"fj"`, \eqn{f_j}), or on
#' neither (`"f"`, \eqn{f}). The sojourn time in state \eqn{i} has the
#' distribution \eqn{h_i(k) = \sum_{j \in E} q_{ij}(k)}{h_i(k) = sum_j q_ij(k)},
#' the cumulative distribution function
#' \eqn{H_i(k) = \sum_{l = 1}^{k} h_i(l)}{H_i(k) = sum_(l=1)^k h_i(l)} and the
#' mean \eqn{m_i = \sum_{k \ge 1} k\, h_i(k)}{m_i = sum_(k>=1) k h_i(k)}
#' (Definition 3.4, p. 47).
#' }
#'
#' \subsection{Transition function and limit distribution}{
#' The discrete-time convolution product of two matrix-valued functions is
#' \eqn{(A * B)(k) = \sum_{l = 0}^{k} A(k - l) B(l)}{(A * B)(k) = sum_(l=0)^k A(k - l) B(l)}
#' (Definition 3.5, p. 48) and \eqn{q^{(n)}}{q^(n)} is the \eqn{n}-fold
#' convolution of \eqn{q}. With \eqn{H(k) = \textrm{diag}(H_i(k);\ i \in E)}{H(k) = diag(H_i(k))},
#' the Markov renewal function \eqn{\psi(k) = \sum_{n = 0}^{k} q^{(n)}(k)}{psi(k) = sum_(n=0)^k q^(n)(k)}
#' gives the transition function of the semi-Markov chain (Equation (3.33),
#' p. 59)
#' \deqn{P_{ij}(k) = P(Z_k = j \mid Z_0 = i), \quad P = \psi * (I - H).}{P_ij(k) = P(Z_k = j | Z_0 = i),  P = psi * (I - H).}
#' The limit distribution of an ergodic semi-Markov chain is
#' \eqn{\pi_j = \nu_j m_j / \sum_{l \in E} \nu_l m_l}{pi_j = nu_j m_j / sum_l nu_l m_l},
#' where \eqn{\nu}{nu} is the stationary distribution of the embedded Markov
#' chain (Proposition 3.9, p. 65).
#' }
#'
#' \subsection{Reliability}{
#' The state space is split into up states \eqn{U} (`upstates`), with
#' \eqn{s_1 = \textrm{card}(U)}{s_1 = card(U)}, and down states
#' \eqn{D = E \setminus U}{D = E \ U}. \eqn{T_D} is the first passage time to
#' \eqn{D}; the reliability is \eqn{R(k) = P(T_D > k)}, the availability
#' \eqn{A(k) = P(Z_k \in U)}{A(k) = P(Z_k in U)} and the maintainability
#' \eqn{M(k) = P(T_U \le k)}{M(k) = P(T_U <= k)} (Definitions 5.1 to 5.3,
#' pp. 104-108). The chain \eqn{(Y_k)_{k \in \mathbb{N}}}{(Y_k), k in N} is
#' equal to \eqn{Z_k} for \eqn{k < T_D} and absorbed in a state
#' \eqn{\Delta}{Delta} after; its kernel is \eqn{q_Y} and its transition
#' function \eqn{P_Y} (Proposition 5.1, pp. 105-106).
#' }
#'
#' \subsection{Markov chains}{
#' A Markov chain \eqn{(Z_n)_{n \in \mathbb{N}}}{(Z_n), n in N} of order
#' \eqn{k} on \eqn{E} has a transition matrix `ptrans` of dimension
#' \eqn{(s^k, s)}: its rows correspond to the words of length \eqn{k}.
#' }
#'
#' \subsection{Storage of the matrix-valued functions}{
#' A matrix-valued function \eqn{A} on \eqn{\{0, 1, \dots, k\}}{{0, 1, ..., k}}
#' (kernel, \eqn{H}, \eqn{\psi}{psi}, \eqn{P}, ...) is stored in an array of
#' dimension \eqn{(s, s, k + 1)} whose slice \eqn{l + 1} is the matrix
#' \eqn{A(l)}, for \eqn{l = 0, \dots, k}{l = 0, ..., k}. The sequences are
#' given as a list of vectors of states.
#' }
#'
#' @keywords Markov semi-Markov simulation estimation censored reliability maintainability availability failure
#' 
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov 
#' Models Toward Applications - Their Use in Reliability and DNA Analysis. 
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#' 
#' R.E. Barlow, A.W. Marshall, and F. Proschan. (1963). Properties of probability 
#' distributions with monotone hazard rate. Ann. Math. Statist., 34, 375-389.
#' 
#' T. Nakagawa and S. Osaki. (1975). The discrete Weibull distribution. 
#' IEEE Trans. Reliabil., R-24, 300-301.
#' 
#' D. Roy and R. Gupta. (1992). Classification of discrete lives. 
#' Microelectron. Reliabil., 32 (10), 1459-1473.
#' 
#' I. Votsi & A. Brouste (2019) Confidence interval for the mean time to 
#' failure in semi-Markov models: an application to wind energy production, 
#' Journal of Applied Statistics, 46:10, 1756-1773.
#' 
#' 
#' 
#' @import DiscreteWeibull
#' @import seqinr
#' @import stats
#' @import utils
#' 
## usethis namespace: start
#' @useDynLib smmR, .registration = TRUE
## usethis namespace: end
## usethis namespace: start
#' @importFrom stats logLik AIC BIC
#' @importFrom Rcpp sourceCpp
## usethis namespace: end
"_PACKAGE"
