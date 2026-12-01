#' Daily precipitation at Rouen-Boos (France), 1995-2024
#'
#' @description Daily precipitation measured at the Météo-France station
#'   Rouen-Boos (station number 76116001, Seine-Maritime, Normandy, France,
#'   altitude 156 m) from 1 January 1995 to 31 December 2024, without missing
#'   values.
#'
#' @details The precipitation of day \eqn{J} is the quantity of water fallen
#'   from 06h UTC on day \eqn{J} to 06h UTC on day \eqn{J + 1}.
#'
#'   Classified into dry and rainy days, the sequence of the days is a classical
#'   example of semi-Markov chain: the lengths of the dry spells are often not
#'   geometric, as a Markov chain would imply (see the example below, where the
#'   lengths of the summer dry spells are better described by a discrete
#'   Weibull distribution).
#'
#' @format A data frame with 10,958 rows and 2 variables:
#'   \describe{
#'     \item{date}{Date (class `Date`);}
#'     \item{rr}{Quantity of precipitation (in mm).}
#'   }
#'
#' @source Météo-France, Données climatologiques de base - quotidiennes,
#'   <https://www.data.gouv.fr/datasets/donnees-climatologiques-de-base-quotidiennes/>
#'   (file `Q_76_previous-1950-2024_RR-T-Vent.csv.gz`, field `RR`), Licence
#'   Ouverte / Open Licence 2.0 (Etalab), accessed on 28 November 2026.
#'
#' @examples
#' # Summers (June to August) coded as dry ("D", less than 1 mm),
#' # wet ("W", from 1 to 10 mm) or heavy rain ("H", 10 mm or more) days:
#' # 30 sequences of 92 days
#' state <- cut(rouenRain$rr, breaks = c(-Inf, 1, 10, Inf), right = FALSE,
#'              labels = c("D", "W", "H"))
#' summer <- format(rouenRain$date, "%m") %in% c("06", "07", "08")
#' seqrain <- split(as.character(state[summer]),
#'                  format(rouenRain$date[summer], "%Y"))
#'
#' # Semi-Markov models with sojourn times depending on the current state,
#' # censored at the beginning and at the end of each summer
#' states <- c("D", "W", "H")
#' geometric <- fitsmm(seqrain, states, type.sojourn = "fi",
#'                     distr = c("geom", "geom", "geom"),
#'                     cens.beg = TRUE, cens.end = TRUE)
#' weibull <- fitsmm(seqrain, states, type.sojourn = "fi",
#'                   distr = c("dweibull", "geom", "geom"),
#'                   cens.beg = TRUE, cens.end = TRUE)
#' c(geometric = AIC(geometric), weibull = AIC(weibull))
#'
#' # Mean length of a summer dry spell, with a confidence interval
#' mttf(weibull, upstates = "D")
#'
"rouenRain"
