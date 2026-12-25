##Minimal expectation shim for the MAna regression tests
##Used by tests/run_tests.R only when testthat is not installed (or when
##MANA_NO_TESTTHAT=1 is set). It implements the small subset of the testthat
##API used by tests/test_regression.R with base R only.

.shim <- new.env()
.shim$pass <- 0L
.shim$fail <- 0L
.shim$skip <- 0L
.shim$failures <- character(0)

.shim.fail <- function(msg) {
  .shim$fail <- .shim$fail + 1L
  .shim$failures <- c(.shim$failures, msg)
  stop(structure(list(message = msg, call = NULL),
                 class = c("shim_fail", "error", "condition")))
}

.shim.skip <- function(msg) {
  stop(structure(list(message = msg, call = NULL),
                 class = c("shim_skip", "condition")))
}

test_that <- function(desc, code) {
  tryCatch({
    force(code)
    cat("  ok: ", desc, "\n", sep = "")
  },
  shim_fail = function(e) cat("FAIL: ", desc, " -- ", conditionMessage(e), "\n", sep = ""),
  shim_skip = function(e) {
    .shim$skip <- .shim$skip + 1L
    cat("skip: ", desc, "\n", sep = "")
  },
  error = function(e) {
    .shim$fail <- .shim$fail + 1L
    .shim$failures <- c(.shim$failures, paste0(desc, ": ", conditionMessage(e)))
    cat("ERROR: ", desc, " -- ", conditionMessage(e), "\n", sep = "")
  })
  invisible(NULL)
}

expect_true <- function(x) {
  if (isTRUE(x)) {
    .shim$pass <- .shim$pass + 1L
  } else {
    .shim.fail(paste0("expect_true failed: ", paste(deparse(substitute(x)), collapse = " ")))
  }
  invisible(TRUE)
}

expect_false <- function(x) {
  if (identical(x, FALSE)) {
    .shim$pass <- .shim$pass + 1L
  } else {
    .shim.fail(paste0("expect_false failed: ", paste(deparse(substitute(x)), collapse = " ")))
  }
  invisible(TRUE)
}

expect_equal <- function(target, current, tolerance = 1e-8) {
  chk <- all.equal(target, current, tolerance = tolerance)
  if (isTRUE(chk)) {
    .shim$pass <- .shim$pass + 1L
  } else {
    .shim.fail(paste0("expect_equal failed: ", paste(chk, collapse = "; ")))
  }
  invisible(TRUE)
}

expect_identical <- function(target, current) {
  if (identical(target, current)) {
    .shim$pass <- .shim$pass + 1L
  } else {
    .shim.fail(paste0("expect_identical failed: target = ",
                      paste(utils::head(deparse(target), 3), collapse = " "),
                      ", current = ", paste(utils::head(deparse(current), 3), collapse = " ")))
  }
  invisible(TRUE)
}

expect_null <- function(x) {
  if (is.null(x)) {
    .shim$pass <- .shim$pass + 1L
  } else {
    .shim.fail("expect_null failed")
  }
  invisible(TRUE)
}

expect_length <- function(object, n) {
  if (length(object) == n) {
    .shim$pass <- .shim$pass + 1L
  } else {
    .shim.fail(paste0("expect_length failed: got ", length(object), ", want ", n))
  }
  invisible(TRUE)
}

expect_match <- function(object, regexp) {
  if (any(grepl(regexp, object))) {
    .shim$pass <- .shim$pass + 1L
  } else {
    .shim.fail(paste0("expect_match failed: '", regexp, "' not found in '",
                      paste(object, collapse = "; "), "'"))
  }
  invisible(TRUE)
}

expect_error <- function(expr, regexp = NULL) {
  caught <- tryCatch({
    expr
    NULL
  }, error = function(e) e)
  if (identical(regexp, NA)) {
    if (is.null(caught)) {
      .shim$pass <- .shim$pass + 1L
    } else {
      .shim.fail(paste0("expected no error, got: ", conditionMessage(caught)))
    }
  } else if (is.null(caught)) {
    .shim.fail("expected an error, got none")
  } else if (!is.null(regexp) && !grepl(regexp, conditionMessage(caught))) {
    .shim.fail(paste0("error message '", conditionMessage(caught), "' does not match '", regexp, "'"))
  } else {
    .shim$pass <- .shim$pass + 1L
  }
  invisible(TRUE)
}

expect_warning <- function(expr, regexp = NULL) {
  wmsg <- character(0)
  res <- withCallingHandlers(expr, warning = function(w) {
    wmsg <<- c(wmsg, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  if (length(wmsg) == 0) {
    .shim.fail("expected a warning, got none")
  } else if (!is.null(regexp) && !any(grepl(regexp, wmsg))) {
    .shim.fail(paste0("no warning matching '", regexp, "'; got: ", paste(wmsg, collapse = "; ")))
  } else {
    .shim$pass <- .shim$pass + 1L
  }
  invisible(res)
}

expect_message <- function(expr, regexp = NULL) {
  mmsg <- character(0)
  res <- withCallingHandlers(expr, message = function(m) {
    mmsg <<- c(mmsg, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  if (length(mmsg) == 0) {
    .shim.fail("expected a message, got none")
  } else if (!is.null(regexp) && !any(grepl(regexp, mmsg))) {
    .shim.fail(paste0("no message matching '", regexp, "'; got: ", paste(mmsg, collapse = "; ")))
  } else {
    .shim$pass <- .shim$pass + 1L
  }
  invisible(res)
}

expect_silent <- function(expr) {
  emitted <- character(0)
  res <- withCallingHandlers(expr,
    warning = function(w) {
      emitted <<- c(emitted, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      emitted <<- c(emitted, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  if (length(emitted) == 0) {
    .shim$pass <- .shim$pass + 1L
  } else {
    .shim.fail(paste0("expected silence, got: ", paste(emitted, collapse = "; ")))
  }
  invisible(res)
}

skip_if_not_installed <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    .shim.skip(paste0("package '", package, "' not installed"))
  }
  invisible(TRUE)
}
