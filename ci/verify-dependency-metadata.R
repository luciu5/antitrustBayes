# Release-specific links between antitrust, coordination and trade.
args <- commandArgs(trailingOnly = TRUE)
source_dcf <- read.dcf(file.path(args[[1L]], "DESCRIPTION"))[1L, ]
expected <- unname(source_dcf[["Version"]])
actual <- as.character(utils::packageVersion(args[[2L]]))
stopifnot(identical(actual, expected), requireNamespace(args[[2L]], quietly = TRUE))
normalize_remotes <- function(metadata) {
  fields <- if (is.matrix(metadata)) colnames(metadata) else names(metadata)
  if (is.null(fields) || !"Remotes" %in% fields) {
    return(character())
  }
  value <- metadata[["Remotes"]]
  if (!length(value) || is.na(value[[1L]]) || !nzchar(value[[1L]])) {
    return(character())
  }
  trimws(strsplit(as.character(value[[1L]]), ",", fixed = TRUE)[[1L]])
}
if (identical(args[[3L]], "true")) {
  antitrust_sha <- tolower(args[[4L]])
  coordination_sha <- tolower(args[[5L]])
  expected_remotes <- switch(args[[2L]],
    antitrust = character(),
    coordination = {
      pin <- readLines(file.path(args[[1L]], ".github", "antitrust-release-sha"))
      stopifnot(identical(pin, antitrust_sha))
      character()
    },
    trade = {
      pins <- jsonlite::read_json(file.path(args[[1L]], "ci", "release-dependencies.json"))
      stopifnot(identical(pins$antitrust, antitrust_sha),
                identical(pins$coordination, coordination_sha))
      character()
    },
    stop("Unexpected structural dependency: ", args[[2L]])
  )
  source_remotes <- normalize_remotes(source_dcf)
  installed_remotes <- normalize_remotes(utils::packageDescription(args[[2L]]))
  stopifnot(identical(source_remotes, expected_remotes),
            identical(installed_remotes, expected_remotes))
}
cat(args[[2L]], actual, find.package(args[[2L]]), "\n")
