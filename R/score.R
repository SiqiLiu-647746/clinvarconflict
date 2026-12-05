score_algorithm <- function(model,x,config) switch(config$algorithm,
  dummy=rep(model,nrow(x)),
  glmnet=as.numeric(predict(model,x,s=config$lambda,type="response")),
  ranger=predict(model,data=as.data.frame(x),num.threads=2)$predictions[,"1"],
  xgboost=as.numeric(predict(model,xgboost::xgb.DMatrix(x,nthread=2))))

