script <- parse(file = "workflow_code/bin/pairwise_ancombc2.R")
test_env <- new.env(parent = baseenv())

for (expr in script) {
  if (
    is.call(expr) &&
      identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) &&
      as.character(expr[[2L]]) %in% c("find_bad_taxa", "ancombc2")
  ) {
    eval(expr, envir = test_env)
  }
}

test_env$`::` <- function(pkg, name) {
  if (
    !identical(substitute(pkg), quote(ANCOMBC)) ||
      !identical(substitute(name), quote(ancombc2))
  ) {
    stop("Unexpected namespace lookup", call. = FALSE)
  }
  get("mock_ancombc2", envir = test_env, inherits = FALSE)
}

test_data <- matrix(
  seq_len(16L),
  nrow = 4L,
  dimnames = list(c("TaxA", "TaxB", "TaxC", "TaxD"), paste0("Sample", 1:4))
)
retry_result <- list(res_pair = data.frame(taxon = "TaxC"))
empty_messages <- c(
  "replacement has 0 rows, data has 1",
  "All taxa contain structural zeros"
)

set_mock <- function(implementation) {
  calls <- 0L
  test_env$mock_ancombc2 <- function(data, ...) {
    calls <<- calls + 1L
    implementation(data, calls, ...)
  }
  function() calls
}

expect_error_message <- function(action, expected_message) {
  error <- tryCatch(
    {
      action()
      NULL
    },
    error = function(cnd) cnd
  )
  if (is.null(error)) {
    stop("Expected an error but the call returned", call. = FALSE)
  }
  actual_message <- conditionMessage(error)
  if (!identical(actual_message, expected_message)) {
    stop(
      paste("Expected error:", expected_message, "Got:", actual_message),
      call. = FALSE
    )
  }
}

expect_empty_result <- function(result, expected_message) {
  stopifnot(
    identical(names(result), "res_pair"),
    is.data.frame(result$res_pair),
    identical(
      names(result$res_pair),
      c("taxon", "lfc", "se", "W", "p", "q", "diff", "pass_ss")
    ),
    identical(result$res_pair$taxon, expected_message)
  )
}

test_first_fitting_error_is_rethrown <- function() {
  calls <- set_mock(function(data, call) {
    stop("singular matrix in fit", call. = FALSE)
  })

  expect_error_message(
    function() test_env$ancombc2(test_data),
    "singular matrix in fit"
  )
  stopifnot(identical(calls(), 1L))
}

test_unrecognized_multiline_error_is_rethrown <- function() {
  error_message <- "optimizer failed\ndesign matrix is singular"
  calls <- set_mock(function(data, call) {
    if (call == 1L) {
      stop(error_message, call. = FALSE)
    }
    retry_result
  })

  expect_error_message(
    function() test_env$ancombc2(test_data),
    error_message
  )
  stopifnot(identical(calls(), 1L))
}

test_valid_bad_taxa_are_removed_before_retry <- function() {
  calls <- set_mock(function(data, call) {
    if (call == 1L) {
      stop(
        "ANCOMBC2 identified taxa to remove:\nTaxA, TaxB",
        call. = FALSE
      )
    }
    stopifnot(identical(rownames(data), c("TaxC", "TaxD")))
    retry_result
  })

  result <- test_env$ancombc2(test_data)

  stopifnot(identical(result, retry_result), identical(calls(), 2L))
}

test_retry_fitting_error_is_rethrown <- function() {
  retry_error <- "singular matrix after taxa removal"
  calls <- set_mock(function(data, call) {
    if (call == 1L) {
      stop(
        "ANCOMBC2 identified taxa to remove:\nTaxA, TaxB",
        call. = FALSE
      )
    }
    stop(retry_error, call. = FALSE)
  })

  expect_error_message(
    function() test_env$ancombc2(test_data),
    retry_error
  )
  stopifnot(identical(calls(), 2L))
}

test_retry_bad_taxa_error_is_rethrown <- function() {
  retry_error <- "ANCOMBC2 identified taxa to remove:\nTaxC"
  calls <- set_mock(function(data, call) {
    if (call == 1L) {
      stop(
        "ANCOMBC2 identified taxa to remove:\nTaxA, TaxB",
        call. = FALSE
      )
    }
    stop(retry_error, call. = FALSE)
  })

  expect_error_message(
    function() test_env$ancombc2(test_data),
    retry_error
  )
  stopifnot(identical(calls(), 2L))
}

test_first_empty_result_errors_return_empty_results <- function() {
  for (message in empty_messages) {
    set_mock(function(data, call) {
      stop(message, call. = FALSE)
    })

    expect_empty_result(test_env$ancombc2(test_data), message)
  }
}

test_retry_empty_result_errors_return_empty_results <- function() {
  for (message in empty_messages) {
    set_mock(function(data, call) {
      if (call == 1L) {
        stop(
          "ANCOMBC2 identified taxa to remove:\nTaxA, TaxB",
          call. = FALSE
        )
      }
      stop(message, call. = FALSE)
    })

    expect_empty_result(test_env$ancombc2(test_data), message)
  }
}

test_first_fitting_error_is_rethrown()
test_unrecognized_multiline_error_is_rethrown()
test_valid_bad_taxa_are_removed_before_retry()
test_retry_fitting_error_is_rethrown()
test_retry_bad_taxa_error_is_rethrown()
test_first_empty_result_errors_return_empty_results()
test_retry_empty_result_errors_return_empty_results()

cat("All ANCOMBC2 wrapper regression tests passed\n")
