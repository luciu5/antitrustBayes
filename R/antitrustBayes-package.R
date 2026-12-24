#' Bayesian Counterfactual Analysis under Demand and Conduct Uncertainty
#'
#' Estimate demand and compare models of firm conduct. Simulate the same
#' merger across posterior draws to quantify uncertainty in price and welfare
#' effects. Compare predictions across models or average them using posterior
#' model probabilities.
#'
#' The package accompanies \insertCite{conduct;textual}{antitrustBayes},
#' \href{https://github.com/luciu5/mergerBayes}{Conduct Learning, Limited
#' Evidence, and the Effects of Mergers and Tariffs}. That repository
#' provides the paper's inputs, replication scripts and results.
#'
#' Follow the guides in order with
#' \code{vignette("pnb-merger", package = "antitrustBayes")} and the
#' corresponding names below. For a copy installed without vignettes, see
#' the \href{https://github.com/oligopod/antitrustBayes#installation}{guide installation instructions}.
#' \enumerate{
#'   \item \code{pnb-merger} compares conduct assumptions using
#'     \code{\link{bayes_specify}} and \code{\link{bayes_sim}} without Stan.
#'   \item \code{supply-and-demand} uses \code{\link{conduct_distance}}
#'     to explore what margins reveal about conduct.
#'   \item \code{posterior-workflow} combines \code{\link{bayes_est}},
#'     \code{\link{bayes_compare}} and \code{\link{bayes_avg}} to estimate
#'     merger effects under model uncertainty.
#'   \item \code{information-sets} compares forecasts as additional
#'     markets and periods become available.
#' }
#' The guides build without sampling or evidence calculations. The
#' \href{https://github.com/oligopod/antitrustBayes/blob/main/doc/estimation_reference.md}{technical reference}
#' covers sampler choices, priors and saved-fit compatibility.
#'
#' @references \insertAllCited{}
#' @name antitrustBayes-package
#' @aliases antitrustBayes
#' @keywords internal
#'
#' @import methods
#' @importFrom Rdpack insert_ref
#' @importFrom bridgesampling bridge_sampler
#' @importFrom digest digest
#' @importFrom loo loo waic loo_compare loo_model_weights relative_eff
#' @importFrom antitrust calcMC calcMargins calcPrices calcShares calcPriceDelta ownerToMatrix elast diversion CV HypoMonTest
#' @importClassesFrom antitrust AntitrustFit StructuralFit Logit CES
#' @importMethodsFrom antitrust simulate
#' @importFrom stats plogis quantile sd weighted.mean
#' @importFrom utils capture.output
"_PACKAGE"
