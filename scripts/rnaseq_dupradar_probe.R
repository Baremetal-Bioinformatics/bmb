# Run in the golden dupRadar image with Rscript, directing stdout to a TSV.
# The matrix's rounded RPK and dupRate fields are unsuitable as fit inputs.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, getRversion() == "4.4.3")
matrix <- read.delim(args[1L], check.names = FALSE)
keep <- matrix$allCounts > 0
rpk <- with(matrix, (allCounts * (1000 / geneLength))[keep])
y <- with(matrix, (dupsPerId / allCounts)[keep])
x <- log10(rpk)

message("glibc: ", system2("getconf", "GNU_LIBC_VERSION", stdout = TRUE))
message("OPENBLAS_NUM_THREADS: ", Sys.getenv("OPENBLAS_NUM_THREADS", unset = "unset"))
capture.output(print(extSoftVersion()), print(La_library()), sessionInfo(), file = stderr())

dump <- function(iter, stage, values) {
    cat(paste(iter, stage, seq_along(values), sprintf("%a", values), sep = "\t"), sep = "\n")
}
cat("iteration\tstage\trow\thex\n")
dump(0L, "rpk", rpk)
dump(0L, "log10", x)
dump(0L, "response", y)

# Insert observations directly around the stock glm.fit QR call. The fit
# and the data preparation go through the same R functions as dupRadar.
instrument <- function(expr) {
    if (!is.call(expr)) return(expr)
    if (identical(expr[[1L]], quote(`{`))) {
        for (i in seq.int(2L, length(expr))) expr[[i]] <- instrument(expr[[i]])
    } else if (identical(expr[[1L]], quote(`if`))) {
        for (i in seq.int(3L, length(expr))) expr[[i]] <- instrument(expr[[i]])
    } else if (identical(expr[[1L]], quote(`for`))) {
        expr[[4L]] <- instrument(expr[[4L]])
    } else if (identical(expr[[1L]], quote(`<-`)) && identical(expr[[2L]], quote(fit)) &&
               identical(expr[[3L]][[2L]], quote(C_Cdqrls))) {
        expr <- substitute({
            dump(iter, "eta", eta)
            dump(iter, "mu", mu)
            dump(iter, "z", z)
            dump(iter, "w", w)
            STOCK_QR
            dump(iter, "coef", fit$coefficients)
        }, list(STOCK_QR = expr))
    }
    expr
}
fit_method <- stats::glm.fit
body(fit_method) <- instrument(body(fit_method))
stopifnot(any(grepl('dump(iter, "coef",', deparse(body(fit_method)), fixed = TRUE)))
environment(fit_method) <- list2env(list(dump = dump), parent = asNamespace("stats"))

fit <- suppressWarnings(glm(y ~ x, family = binomial(link = "logit"), method = fit_method))
stock <- dupRadar::duprateExpFit(data.frame(RPK = rpk, dupRate = y))
stopifnot(identical(coef(fit), coef(stock$glm)))
dump(0L, "exp_coef", exp(coef(fit)))
message("R write.table coefficients: ", paste(capture.output(write.table(
    exp(coef(fit)), row.names = FALSE, col.names = FALSE)), collapse = ", "))
