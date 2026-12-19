\name{compare}
\alias{compare}
\alias{comparison_data,BayesSim-method}
\title{Compare solved predictions}
\description{Use \code{\link[antitrust]{compare}} for side-by-side final predictions
from named results or changes from the initial state of one path.}
\details{BayesSim reports means over successful draws by market. Each contrast is computed within a draw before averaging. Inspect n_valid and n_requested. Use bayes_compare for model evidence.
Use \code{market = FALSE} for individual products. For within-object changes
supply \code{reference = "initial"} or \code{reference = "previous"}.
See \code{\link[antitrust]{compare}} for arguments and the result schema.}
