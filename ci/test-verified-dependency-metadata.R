#!/usr/bin/env Rscript

# Run the same release verification script used by both QA jobs.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop(paste(
    "usage: Rscript --vanilla ci/test-verified-dependency-metadata.R",
    "<antitrust-source> <coordination-source> <trade-source>",
    "<antitrust-sha> <coordination-sha>"
  ), call. = FALSE)
}

packages <- c("antitrust", "coordination", "trade")
source_dirs <- args[seq_along(packages)]
names(source_dirs) <- packages
antitrust_sha <- tolower(args[[4L]])
coordination_sha <- tolower(args[[5L]])
if (!grepl("^[[:xdigit:]]{40}$", antitrust_sha) ||
    !grepl("^[[:xdigit:]]{40}$", coordination_sha)) {
  stop("The selected structural dependency refs must be full commit SHAs.", call. = FALSE)
}

script_file <- "ci/verify-dependency-metadata.R"
stopifnot(file.exists(script_file))

for (package in packages) {
  if (!file.exists(file.path(source_dirs[[package]], "DESCRIPTION"))) {
    stop("Missing selected source DESCRIPTION for ", package, call. = FALSE)
  }
}

installed_description <- lapply(packages, utils::packageDescription)
names(installed_description) <- packages
source_description <- lapply(source_dirs, function(path) {
  read.dcf(file.path(path, "DESCRIPTION"))[1L, ]
})

# The selected antitrust source and installation intentionally omit Remotes.
# Confirm that the historical source DCF expression fails before exercising
# the fixed workflow code against both missing-field representations.
if ("Remotes" %in% names(source_description$antitrust) ||
    "Remotes" %in% names(installed_description$antitrust)) {
  stop("The antitrust regression fixture must have no Remotes field.", call. = FALSE)
}
old_source_access_fails <- tryCatch({
  source_description$antitrust[["Remotes"]]
  FALSE
}, error = function(error) TRUE)
if (!old_source_access_fails) {
  stop("The regression fixture no longer reproduces the old missing-Dcf-field failure.", call. = FALSE)
}

run_workflow_verifier <- function(source_dir, package, release_pin,
                                  anti_sha = antitrust_sha,
                                  coord_sha = coordination_sha) {
  command_args <- c(
    "--vanilla", shQuote(script_file), shQuote(source_dir), shQuote(package),
    shQuote(if (release_pin) "true" else "false"), shQuote(anti_sha), shQuote(coord_sha)
  )
  output <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"),
    args = command_args,
    stdout = TRUE,
    stderr = TRUE
  ))
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  list(status = as.integer(status), output = output)
}

expect_success <- function(result, label) {
  if (result$status != 0L) {
    stop(label, " unexpectedly failed:\n", paste(result$output, collapse = "\n"), call. = FALSE)
  }
  cat("PASS:", label, "\n")
}

expect_rejection <- function(result, label) {
  if (result$status == 0L) {
    stop(label, " was accepted by the workflow verifier.", call. = FALSE)
  }
  cat("PASS:", label, "\n")
}

wrong_sha <- function(sha) {
  paste0(if (substr(sha, 1L, 1L) == "0") "1" else "0", substr(sha, 2L, 40L))
}

for (package in packages) {
  result <- run_workflow_verifier(source_dirs[[package]], package, TRUE)
  expect_success(result, paste("verifier accepts selected", package, "source/install metadata"))
}

# Verify the coordination release file and the trade release manifest.
result <- run_workflow_verifier(
  source_dirs[["coordination"]], "coordination", TRUE,
  anti_sha = wrong_sha(antitrust_sha)
)
expect_rejection(result, paste("verifier rejects a wrong antitrust pin in coordination"))

result <- run_workflow_verifier(
  source_dirs[["trade"]], "trade", TRUE,
  coord_sha = wrong_sha(coordination_sha)
)
expect_rejection(result, paste("verifier rejects a wrong coordination pin in trade"))

# A source Version that differs from the installed package must not pass.
for (package in packages) {
  mismatch_dir <- tempfile(pattern = paste0("source-version-mismatch-", package, "-"))
  dir.create(mismatch_dir)
  mismatch_dcf <- matrix(
    source_description[[package]],
    nrow = 1L,
    dimnames = list(NULL, names(source_description[[package]]))
  )
  mismatch_dcf[1L, "Version"] <- paste0(mismatch_dcf[1L, "Version"], ".ci-mismatch")
  write.dcf(mismatch_dcf, file = file.path(mismatch_dir, "DESCRIPTION"))
  result <- run_workflow_verifier(mismatch_dir, package, FALSE)
  expect_rejection(result, paste("verifier rejects an installed/source version mismatch for", package))
  unlink(mismatch_dir, recursive = TRUE)
}

cat("Dependency metadata regressions passed.\n")
