\name{compare}
\alias{compare}
\alias{comparison_data,BayesSim-method}
\title{Compare solved predictions}
\description{Use \code{\link[antitrust]{compare}} for side-by-side final predictions
from named results or changes from the initial state of one path.}
\usage{
compare(..., outcomes = c("price", "quantity", "profit", "consumer_welfare",
  "government_revenue"), market = TRUE, reference = c("auto", "initial",
  "previous", "final"), tier = NULL, scenario = NULL,
  index = c("paasche", "laspeyres"), from = NULL, to = NULL)
}
\arguments{
\item{...}{A solved result or path, named results, or a named list.}
\item{outcomes}{Any subset of the defaults, or product-level \code{"margin"}.}
\item{market}{Aggregate within market and tier. FALSE keeps products.}
\item{reference}{Use final predictions, changes from each object's initial state,
or changes from the preceding step. Auto selects final for multiple objects and initial otherwise.}
\item{tier}{Optional tier identifier.}
\item{scenario}{One label or a named character vector indexed by input names.}
\item{index}{For changes, weight both prices by target or reference quantities respectively.}
\item{from,to}{Optional reference and target integers or unique step labels instead of reference. Zero is initial.}
}
\details{BayesSim reports means over successful draws by market. Each contrast is computed within a draw before averaging. Inspect n_valid and n_requested. Use bayes_compare for model evidence.
Use \code{market = FALSE} for individual products. For within-object changes
supply \code{reference = "initial"} or \code{reference = "previous"}.
See \code{\link[antitrust]{compare}} for arguments and the result schema.}
\examples{
data(pnb, package = "antitrust")
market <- bayes_market(
  prices = pnb$prices, quantities = pnb$quantities, margins = pnb$margins,
  group = pnb$ownerPre, outside_price = 1, market_side = "input",
  insideSize = attr(pnb, "insideSize"), labels = pnb$bank
)
owner_post <- pnb$ownerPost
merger <- antitrust::counterfactual(ownership = owner_post)
params <- bayes_params(alpha = 1, s0 = .015, supply_model = 1L)
fit <- bayes_specify(params, market)
result <- simulate(fit, merger, mc.cores = 1L)
compare(result, outcomes = "price", reference = "initial")
}
