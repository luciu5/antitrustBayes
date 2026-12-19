#' @importFrom antitrust compare comparison_data
#' @export compare
NULL

#' @export
methods::setMethod("comparison_data", "BayesSim", function(object, request) {
    markets <- lapply(object@sims, function(results) {
        draws <- lapply(results, function(result) {
            if (is.null(result)) return(NULL)
            pair <- comparison_data(result, request)
            pair$result_class <- class(result)[1L]
            pair
        })
        list(draws = draws)
    })
    names(markets) <- object@market_ids
    list(markets = markets)
})
