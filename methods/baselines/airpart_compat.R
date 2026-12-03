# Mechanical runtime fixes for documented donor-covariate support in airpart 1.20.0.
# Preserve the author function, fit/priors/statistic/df and stored native result.
# See STATUS.md and logs/airpart_*_source.R for the original implementation.
airpart_context_function <- function() {
  if (as.character(utils::packageVersion("airpart")) != "1.20.0")
    stop("Compatibility shim was audited only for airpart 1.20.0")
  f <- get("allelicRatio",asNamespace("airpart"))
  src <- deparse(f)
  old <- 'if (grepl("ns\\\\(", attr(terms(formula), "term.labels"))) {'
  new <- 'if (any(grepl("ns\\\\(", attr(terms(formula), "term.labels")))) {'
  stopifnot(sum(grepl(old,src,fixed=TRUE))==1)
  src <- gsub(old,new,src,fixed=TRUE)
  src <- gsub('coef = res$beta[, !duplicated(res$beta[1, ])]',
              'coef = res$beta[, !duplicated(res$beta[1, ]), drop = FALSE]',src,fixed=TRUE)
  src <- gsub('coef0 = res0$beta[, !duplicated(res0$beta[1, ])]',
              'coef0 = res0$beta[, !duplicated(res0$beta[1, ]), drop = FALSE]',src,fixed=TRUE)
  # part() returns only context coefficients; donor effects already enter res$offset.
  src <- gsub('coef %*% t(x) + res$offset',
              'coef %*% t(x[, seq_len(ncol(coef)), drop = FALSE]) + res$offset',src,fixed=TRUE)
  src <- gsub('coef0 %*% t(x0) + res0$offset',
              'coef0 %*% t(x0[, seq_len(ncol(coef0)), drop = FALSE]) + res0$offset',src,fixed=TRUE)
  eval(parse(text=src),envir=asNamespace("airpart"))
}
