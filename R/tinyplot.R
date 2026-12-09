


## TODO: Roxygen documentation
#' @export
tinyplot.distribution <- function(x, n = 6L, which = c("pdf", "cdf"), ...) {
    ## Sanity checks
    args  <- list(...)
    n     <- min(length(x), as.integer(n)[1L], na.rm = TRUE)
    which <- match.arg(which)

    stopifnot(
        "argument 'n' must evaluate to positive integer" = n > 0L
    )

    ## Subsetting distributions
    x <- head(x, n = n)

    ## discrete or continuous?
    discrete <- all(is_discrete(x)) && !any(is_continuous(x))

    ## x limits
    xlim <- if (!is.null(args$xlim)) {
        args$xlim; args$xlim <- NULL
    } else {
        s <- support(x, drop = FALSE)
        s <- c(min(s[, 1], na.rm = TRUE), max(s[, 2], na.rm = TRUE))

        q <- quantile(x, probs = c(0.001, 0.999), elementwise = FALSE, drop = FALSE)
        q <- c(max(q[, 1], na.rm = TRUE), min(q[, 2], na.rm = TRUE))

        xlim <- matrix(c(s, q), ncol = 2, byrow = TRUE)
        xlim <- apply(xlim, MARGIN = 2, function(x) min(x[is.finite(x)]))
    }

    ## Sequence where to evaluate the distribution(s)
    at <- if (discrete) {
        seq.int(xlim[1], xlim[2], by = 1L)
    } else {
        seq(xlim[1], xlim[2], length.out = 201)
    }

    ## Calculating long format
    nam <- if (!is.null(names(x))) names(x) else as.character(seq_along(x))

    if (which == "pdf") {
        res <- pdf(x, at, elementwise = FALSE, drop = FALSE)
    } else if (which == "cdf") {
        res <- cdf(x, at, elementwise = FALSE, drop = FALSE)
    }
    res <- data.frame(Value        = as.vector(t(res)),
                      x            = rep(at,  times = length(x)),
                      Distribution = rep(nam, each = length(at)))
    names(res)[1L] <- which

    ## tinyplot type
    type <- if (!is.null(args$tpe)) {
        args$type; args$type <- NULL
    } else {
        ## TODO: Can we 'unstack' barplots, or shall we use a different plot type
        ##       for discrete distributions? The current version works fine for
        ##       length(x) ~ 1-3 but afterwards getting difficult to read.
        ##       Maybe a version of histogram?
        if (discrete) type_barplot(beside = TRUE) else type_lines()
    }

    f <- if (length(x) == 1L) paste(which, "~ x") else paste(which, "~ x | Distribution")
    tinyplot(as.formula(f), data = res, type = type, ...)

    invisible(res)
}
