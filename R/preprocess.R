groups <- list(P=c("AF_ESP","AF_EXAC","AF_TGP"),
 M=c("REF","ALT","CLNVC","Consequence","IMPACT","BIOTYPE","EXON","INTRON",
     "cDNA_position","CDS_position","Protein_position","Amino_acids","Codons"),
 F=c("SIFT","PolyPhen","BLOSUM62","LoFtool","CADD_PHRED","CADD_RAW"))
primary <- setdiff(unlist(groups,use.names=FALSE), c("CADD_PHRED","CADD_RAW","LoFtool"))
derive <- function(d, fields, p1=FALSE, fe=FALSE) {
  out <- deps <- list()
  add <- function(name,value,from=name) {
    if (all(from %in% fields)) {
      out[[name]] <<- value
      deps[[name]] <<- from
    }
  }
  num <- intersect(fields,c(groups$P,"BLOSUM62","LoFtool","CADD_PHRED","CADD_RAW"))
  for (n in fields) {
    x <- as.character(d[[n]])
    x[x %in% c("","nan","NA",".","?")] <- NA_character_
    if (n %in% num) {
      v <- suppressWarnings(as.numeric(x))
      v[!is.finite(v)] <- NA_real_
      if(n %in% groups$P) v[v<0|v>1] <- NA_real_
      add(n,v)
    } else if (n %in% c("EXON","INTRON","cDNA_position","CDS_position","Protein_position")) {
      valid <- grepl(if(n %in% c("EXON","INTRON")) "^[0-9]+(/[0-9]+)?$" else "^[0-9]+(-[0-9]+)?$",x)
      start <- suppressWarnings(as.numeric(sub("[/-].*","",x)))
      end <- suppressWarnings(as.numeric(sub("^.*[/-]","",x)))
      start[!valid | start>end | start<1] <- NA_real_
      add(n,start)
      if(fe) add(paste0(n,"_relative_or_span"),if(n %in% c("EXON","INTRON")) start/end else end-start,n)
    } else if (n %in% c("REF","ALT","Amino_acids","Codons")) {
      valid <- grepl(if(n %in% c("REF","ALT")) "^[ACGT]+$" else "^[A-Za-z*]+/[A-Za-z*]+$",x)
      add(n,ifelse(is.na(x),NA_character_,ifelse(valid,"Simple","Complex")))
    } else {
      if(p1 && n %in% c("SIFT","PolyPhen") && "Consequence" %in% fields) {
        consequence <- d$Consequence
        applicable <- !is.na(consequence) & grepl("(^|&)missense_variant(&|$)",consequence)
        x[is.na(x) & !is.na(consequence) & !applicable] <- "Not_applicable"
        add(n,x,c(n,"Consequence"))
      } else add(n,x)
    }
    if(p1 && is.numeric(out[[n]])) add(paste0(n,"_missing"),as.numeric(is.na(out[[n]])),n)
  }
  if(fe && all(groups$P %in% fields)) {
    a <- as.matrix(as.data.frame(out[groups$P]))
    maxaf <- do.call(pmax,c(as.data.frame(a),na.rm=TRUE))
    minaf <- do.call(pmin,c(as.data.frame(a),na.rm=TRUE))
    add("AF_max",maxaf,groups$P)
    add("AF_mean",rowMeans(a,na.rm=TRUE),groups$P)
    add("AF_range",maxaf-minaf,groups$P)
    add("AF_zero_count",ifelse(rowSums(!is.na(a))>0,rowSums(a==0,na.rm=TRUE),NA),groups$P)
    for(n in groups$P) add(paste0(n,"_log"),log10(out[[n]]+1e-6),n)
  }
  if(fe && all(c("REF","ALT") %in% fields)) {
    r <- d$REF; a <- d$ALT
    ok <- grepl("^[ACGT]+$",r) & grepl("^[ACGT]+$",a)
    delta <- ifelse(ok,nchar(a)-nchar(r),NA_real_)
    add("REF_length",ifelse(ok,nchar(r),NA_real_),c("REF","ALT"))
    add("ALT_length",ifelse(ok,nchar(a),NA_real_),c("REF","ALT"))
    add("allele_delta",delta,c("REF","ALT"))
    add("allele_abs_delta",abs(delta),c("REF","ALT"))
    add("allele_multiple3",as.numeric(delta %% 3==0),c("REF","ALT"))
    change <- paste0(r,a)
    add("allele_change",ifelse(!ok,"Complex",ifelse(delta>0,"Insertion",
      ifelse(delta<0,"Deletion",ifelse(nchar(r)!=1|r==a,"Other",
      ifelse(change %in% c("AG","GA","CT","TC"),"Transition","Transversion"))))),c("REF","ALT"))
  }
  if(fe && "Consequence" %in% fields) {
    for (term in c("missense","synonymous","frameshift","splice","stop"))
      add(paste0("term_",term),as.numeric(grepl(term,d$Consequence))+
        ifelse(is.na(d$Consequence),NA,0),"Consequence")
  }
  if(fe && "Amino_acids" %in% fields) {
    aa <- d$Amino_acids
    valid <- grepl("^[ACDEFGHIKLMNPQRSTVWY]/[ACDEFGHIKLMNPQRSTVWY]$",aa)
    first <- substr(aa,1,1); second <- substr(aa,3,3)
    charge <- function(x) ifelse(x %in% c("R","K"),1,ifelse(x %in% c("D","E"),-1,0))
    hydrophobic <- function(x) as.integer(x %in% strsplit("AVILMFWYC","")[[1]])
    add("aa_charge_change",ifelse(valid,charge(second)-charge(first),NA),"Amino_acids")
    add("aa_hydrophobic_change",ifelse(valid,hydrophobic(second)-hydrophobic(first),NA),"Amino_acids")
  }
  if(fe && all(c("SIFT","PolyPhen") %in% fields)) {
    s <- d$SIFT; p <- d$PolyPhen
    known <- s %in% c("tolerated","deleterious") & p %in% c("benign","possibly_damaging","probably_damaging")
    add("prediction_disagreement",ifelse(known,ifelse((s=="deleterious") != (p!="benign"),"Yes","No"),"Unknown"),c("SIFT","PolyPhen"))
  }
  list(values=out, dependencies=deps)
}
encode <- function(z,rules) {
  pieces <- lapply(names(rules),function(n) {
    x <- z[[n]]; rule <- rules[[n]]
    if(is.numeric(rule)) {
      x[!is.finite(x)] <- rule
      return(matrix(x,ncol=1,dimnames=list(NULL,n)))
    }
    x[is.na(x)] <- attr(rule,"missing")
    x[!x %in% rule] <- "__OTHER__"
    matrix(as.numeric(outer(x,rule,"==")),nrow=length(x),dimnames=list(NULL,paste(n,rule,sep="__")))
  })
  result <- do.call(cbind,pieces)
  colnames(result) <- make.names(colnames(result),unique=TRUE)
  result
}
fit_preprocess <- function(d,fields,p1,fe) {
  obj <- derive(d,fields,p1,fe)
  missing <- if(p1) "__UNKNOWN__" else "__MISSING__"
  rules <- lapply(obj$values,function(x) {
    if(is.numeric(x)) return(if(any(is.finite(x))) median(x[is.finite(x)]) else 0)
    counts <- table(x)
    structure(unique(c(names(counts[counts>=max(5,.001*length(x))]),missing,"__OTHER__")),missing=missing)
  })
  x <- encode(obj$values,rules)
  keep <- colMeans(sweep(x,2,x[1,],"!="))>0
  keep <- keep & apply(x,2,function(col) max(table(col)) < .995*length(col))
  indices <- which(keep & colnames(x) %in% names(rules)[vapply(rules,is.numeric,logical(1))])
  for(i in indices) {
    previous <- indices[indices<i & keep[indices]]
    if(length(previous) && any(abs(cor(x[,i],x[,previous,drop=FALSE]))>=.95)) keep[i] <- FALSE
  }
  source <- rep(names(rules),vapply(rules,length,integer(1)))
  list(fields=fields,p1=p1,fe=fe,rules=rules,keep=colnames(x)[keep],
       dependencies=setNames(obj$dependencies[source[keep]],colnames(x)[keep]))
}
transform_input <- function(d, prep) {
  stopifnot(is.data.frame(d),all(prep$fields %in% names(d)))
  values <- derive(d,prep$fields,prep$p1,prep$fe)$values
  encode(values,prep$rules)[,prep$keep,drop=FALSE]
}
