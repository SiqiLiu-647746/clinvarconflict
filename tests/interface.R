library(clinvarconflict)
x <- example_variants()
e <- read.csv(system.file("extdata", "expected_predictions.csv", package = "clinvarconflict"))
p <- predict_conflict_prob(x)
stopifnot(is.factor(predict_conflict(x)), identical(as.character(predict_conflict(x)), e$class),
          isTRUE(all.equal(p, e$score, tolerance = 1e-8)),
          identical(predict_conflict(x[nrow(x):1, ]), rev(predict_conflict(x))),
          isTRUE(all.equal(predict_conflict_prob(x[1, ]), p[1])),
          length(predict_conflict(x[FALSE, ])) == 0L,
          all(is.finite(predict_conflict_prob(x))),
          identical(predict_conflict(transform(x, CLASS = 1)), predict_conflict(x)),
          inherits(try(predict_conflict(x[-1]), silent = TRUE), "try-error"),
          inherits(try(predict_conflict(transform(x, AF_ESP = -0.1)), silent = TRUE), "try-error"),
          inherits(try(predict_conflict(transform(x, IMPACT = "invalid")), silent = TRUE), "try-error"))
x[1, ] <- NA
stopifnot(is.finite(predict_conflict_prob(x[1, ])))
cat("PASS: installed package matches frozen Shiny reference and handles boundary inputs.\n")
