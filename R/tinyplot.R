


## TODO: Roxygen documentation
#' @export
tinyplot.distribution <- function(x, n = 6L, which = c("pdf", "cdf"), ...) {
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
    pltargs[c("xlim", "xlab", "ylim", "ylab", "main", "type", "legend")] <- NULL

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
    if (is.null(ylab)) ylab <- NA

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

    ## TESTING
    ##### Calculating long format
    ###nam <- if (!is.null(names(x))) {
    ###    sprintf("%s: %s", names(x), format(x))
    ###} else {
    ###    format(x)
    ###}
    param2legend <- function(d) {
        x <- apply(as.matrix(d), MARGIN = 2L, function(y) format(y, digits = 3))
        if (!is.matrix(x)) x <- as.matrix(t(x))
        x <- apply(x, MARGIN = 1L, paste, collapse = " | ")
        if (!is.null(names(d))) x <- sprintf("%s (%s)", x, names(d))
        return(x)
    }
    nam <- param2legend(x)


    if (which == "pdf") {
        data <- pdf(x, at, elementwise = FALSE, drop = FALSE)
    } else if (which == "cdf") {
        data <- cdf(x, at, elementwise = FALSE, drop = FALSE)
    }

    ## Creating long format for tinyplot
    data <- data.frame(Value        = as.vector(t(data)),
                       x            = rep(at,  times = length(x)),
                       Distribution = rep(nam, each = length(at)))
    names(data)[1L] <- which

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

    ## Combine arguments and call tinyplot
    pltargs <- c(list(x      = as.formula(f),
                      data   = data,
                      type   = type,
                      legend = legend,
                      main   = main,
                      xlim   = xlim,
                      xlab   = xlab,
                      ylim   = ylim,
                      ylab   = ylab), pltargs)
    res <- do.call(tinyplot, pltargs)

    invisible(res)
}
