load_bundle <- function(path) {
  bundle <- readRDS(path)
  if(bundle$config$algorithm=="xgboost") bundle$model <- xgboost::xgb.load.raw(bundle$model)
  bundle
}
predict_bundle <- function(bundle,d) {
  stopifnot(is.data.frame(d),!anyDuplicated(names(d)))
  required <- bundle$prep$fields
  missing <- setdiff(required,names(d))
  if(length(missing)) stop("Missing required columns: ",paste(missing,collapse=", "))
  for (field in required) {
    values <- as.character(d[[field]])
    unknown <- is.na(values) | values %in% c("","nan","NA",".","?")
    if (field %in% c(groups$P,"CADD_RAW","CADD_PHRED","LoFtool","BLOSUM62")) {
      number <- suppressWarnings(as.numeric(values))
      bad <- !unknown & (!is.finite(number) | (field %in% groups$P & (number<0 | number>1)))
    } else if(field=="IMPACT") {
      bad <- !unknown & !values %in% c("HIGH","MODERATE","LOW","MODIFIER")
    } else bad <- rep(FALSE,length(values))
    if(any(bad)) stop("Invalid ",field," in row(s) ",paste(which(bad),collapse=", "))
  }
  if(!nrow(d)) return(numeric())
  score_algorithm(bundle$model,transform_input(d,bundle$prep),bundle$config)
}
