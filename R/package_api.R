#' Predict historical ClinVar classification conflict
#'
#' Score a data frame of pre-annotated GRCh37 variants with the frozen
#' development model. Use [example_variants()] to see its input schema.
#'
#' @param newdata Data frame with one row per annotated variant and all columns
#'   present in [example_variants()]. Extra columns are ignored. Cells may be
#'   missing. Population frequencies are fractions between zero and one.
#' @return `predict_conflict()` returns a factor of the same length and row order,
#'   with levels Non-conflicting and Conflicting. `predict_conflict_prob()`
#'   returns numeric model scores. A zero-row data frame returns a zero-length result.
#' @details These scores describe historical classification conflict for this data
#'   source. They are intended for research and teaching.
#' @examples
#' variants <- example_variants()
#' predict_conflict(variants)
#' predict_conflict_prob(variants)
#' @export
predict_conflict <- function(newdata) {
  bundle <- installed_bundle()
  scores <- predict_bundle(bundle,newdata)
  factor(ifelse(scores >= bundle$threshold, "Conflicting", "Non-conflicting"),
         levels=c("Non-conflicting","Conflicting"))
}

#' @rdname predict_conflict
#' @export
predict_conflict_prob <- function(newdata) {
  predict_bundle(installed_bundle(),newdata)
}

#' Example input for the frozen conflict model
#'
#' @return A data frame of annotated example rows with the required input fields.
#' @examples
#' head(example_variants())
#' @export
example_variants <- function() {
  utils::read.csv(system.file("extdata","example_batch.csv",package="clinvarconflict"),
                  check.names=FALSE,na.strings=c("","NA","nan"))
}

installed_bundle <- local({
  bundle <- NULL
  function() {
    if(is.null(bundle)) {
      path <- system.file("models","model.rds",package="clinvarconflict",mustWork=TRUE)
      bundle <<- load_bundle(path)
    }
    bundle
  }
})
