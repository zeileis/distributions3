


## TODO: Roxygen documentation
#' @export
tinyplot.distribution <- function(x, n = 6L, which = c("pdf", "cdf", "score"), ...) {
    ## Sanity checks
    n       <- min(length(x), as.integer(n)[1L], na.rm = TRUE)
    which   <- match.arg(which)

    ## Extracting some arguments from pltargs and delete them from '...'
    pltargs <- list(...)
    xlim    <- pltargs$xlim
    xlab    <- pltargs$xlab
    ylim    <- pltargs$ylim
    ylab    <- pltargs$ylab
    main    <- pltargs$main
    type    <- pltargs$type
    legend  <- pltargs$legend
    facet   <- pltargs$facet
    pltargs[c("xlim", "xlab", "ylim", "ylab", "main", "type", "legend", "facet")] <- NULL

    stopifnot(
        ## We allow to create empty distribution objects: stop
        "argument 'x' must have length > 0L" = length(x) > 0,
        "argument 'n' must evaluate to positive integer" = n > 0L
    )

    ## Subsetting distributions
    x <- head(x, n = n)

    ## Generating title and set default legend position
    if (is.null(main)) {
        main <- if (length(x) == 1L) {
            format(x)
        } else {
            sprintf("%s(%s)", class(x)[1L], paste(names(unclass(x)), collapse = ", "))
        }
    }
    if (is.null(legend)) legend <- if (length(x) == 1L) FALSE else "bottom!"
    if (is.null(xlab)) xlab <- NA
    if (is.null(ylab)) ylab <- which

    ## discrete or continuous?
    discrete <- all(is_discrete(x)) && !any(is_continuous(x))

    ## x limits
    if (is.null(xlim)) {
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


    data <- if (which %in% c("pdf", "cdf")) {
        prepare_tinyplot_cdfpdf(x, at = at, which = which)
    } else if (which == "score") {
        prepare_tinyplot_score(x, at = at)
    } else {
        stop("TODO: not yet implemented (which =", which, ")")
    }

    ## Setting up ylim. For cdf we, by default, go for [0, 1] if specified
    ## otherwise and the cdf() returned no values outside [0, 1]. For pdf
    ## we put the lower limit to 0 (or the minimum of what pdf() returned)
    if (is.null(ylim)) {
        ylim <- if (which == "cdf") {
            c(min(0, data[[which]], na.rm = TRUE), max(1, data[[which]], na.rm = TRUE))
        } else if (which == "pdf") {
            c(min(0, data[[which]], na.rm = TRUE), max(data[[which]], na.rm = TRUE))
        }
    }

    ## tinyplot type
    if (is.null(type)) {
        ## TODO: Can we 'unstack' barplots, or shall we use a different plot type
        ##       for discrete distributions? The current version works fine for
        ##       length(x) ~ 1-3 but afterwards getting difficult to read.
        ##       Maybe a version of histogram?
        type <- if (discrete) type_barplot(beside = TRUE) else type_lines()
    }

    f <- if (length(x) == 1L) paste(which, "~ x") else paste(which, "~ x | Distribution")

    if (is.null(facet) && "Parameter" %in% names(data)) {
        facet <- as.formula("~ Parameter")
    }


    ## Combine arguments and call tinyplot
    pltargs <- c(list(x      = as.formula(f),
                      data   = data,
                      type   = type,
                      legend = legend,
                      main   = main,
                      xlim   = xlim,
                      xlab   = xlab,
                      ylim   = ylim,
                      ylab   = ylab,
                      facet  = facet), pltargs)
    res <- do.call(tinyplot, pltargs)

    invisible(res)
}


## TODO: Needs to be adjusted for 'Empirical'
## Auxilary function creating the labels for the plot legend
params2labels <- function(d, digits = 3L) {
    ## TODO: Remove
    ##### Calculating long format
    ###nam <- if (!is.null(names(x))) {
    ###    sprintf("%s: %s", names(x), format(x))
    ###} else {
    ###    format(x)
    ###}
    x <- apply(as.matrix(d), MARGIN = 2L, function(y) format(y, digits = digits))
    if (!is.matrix(x)) x <- as.matrix(t(x))
    x <- apply(x, MARGIN = 1L, paste, collapse = " | ")
    if (!is.null(names(d))) x <- sprintf("%s (%s)", x, names(d))
    return(x)
}


## Prepare long-format data.frame with cdf/pdf used for plotting
prepare_tinyplot_cdfpdf <- function(d, at, labels, which = c("pdf", "cdf")) {
    which  <- match.arg(which) # Just to be on the safe side
    labels <- params2labels(d) # Labels for legend

    ## Evaluate pdf()/cdf() for distribution(s) 'd'
    res    <- get(which)(d, at, elementwise = FALSE, drop = FALSE)

    ## Creating long format for return
    res <- data.frame(Value        = as.vector(t(res)),
                      x            = rep(at,  times = length(d)),
                      Distribution = rep(labels, each = length(at)))
    names(res)[1L] <- which

    return(res)
}

## Prepare long-format data.frame with score used for plotting
prepare_tinyplot_score <- function(d, at) {
    labels <- params2labels(d) # Labels for legend

    ## Helper function; evaluate score function for all distributions 'd'
    ## at one specific 'x', convert result into long-format data.frame.
    getdf <- function(x, d, labels) {
        res <- score(d, x) # Score or hessian matrix
        data.frame(Value        = as.vector(res),
                   x            = x,
                   Parameter    = rep(colnames(res), each = nrow(res)),
                   Distribution = rep(labels, times = ncol(res)))
    }

    res <- lapply(at, getdf, d = d, labels = labels)
    res <- do.call(rbind, res)
    names(res)[1L] <- "score"

    return(res)
}


