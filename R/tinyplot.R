

#' @export
plot.distribution <- function(x, which = c("pdf", "cdf", "score"),
                              xlim = NULL, ylim = NULL,
                              xlab = NULL, ylab = NULL, main = NULL,
                              type = NULL, legend = NULL, ltitle = NULL,
                              col = NULL, plot = TRUE, ...) {

    ## Input/sanity checks
    which <- match.arg(which)
    plot  <- if (is.character(plot)) match.arg(tolower(plot), c("base", "tinyplot")) else as.logical(plot[1L])
    stopifnot(
        "argument 'plot' must evaluate to TRUE, FALSE, \"base\" or \"tinyplot\"" =
            isTRUE(plot) || isFALSE(plot) || plot %in% c("base", "tinyplot")
    )

    ## If plot is not FALSE, automatically detect which 'engine' to use
    ## if plot equals FALSE, or ensure 'tinyplot' is installed if plot = "tinyplot"
    if (!isFALSE(plot) && !plot == "base") {
        if (!requireNamespace("tinyplot", quietly = TRUE)) {
            if (plot == "tinyplot") stop("tinyplot is not installed")
            plot <- "base"
        } else {
            plot <- "tinyplot"
        }
    }

    ## Plot title
    if (is.null(main)) {
        main <- if (length(x) == 1L) {
            format(x)
        } else {
            sprintf("%s(%s)", class(x)[1L], paste(names(unclass(x)), collapse = ", "))
        }
    }

    ## Legend title
    if (is.null(ltitle)) ltitle <- paste(names(unclass(x)), collapse = ", ")

    ## Distribution type
    dist_type <- if(all(is_discrete(x)) && !any(is_continuous(x))) {
        "discrete"
    } else if (all(is_continuous(x)) && !any(is_discrete(x))) {
        "continuous"
    } else {
        "mixed"
    }

    ## x limits
    if (is.null(xlim)) {
        s <- support(x, drop = FALSE)
        s <- c(min(s[, 1], na.rm = TRUE), max(s[, 2], na.rm = TRUE))

        q <- quantile(x, probs = c(0.001, 0.999), elementwise = FALSE, drop = FALSE)
        q <- c(min(q[, 1], na.rm = TRUE), max(q[, 2], na.rm = TRUE))

        xlim <- matrix(c(s, q), ncol = 2, byrow = TRUE)
        xlim <- apply(xlim, MARGIN = 2, function(x) min(x[is.finite(x)]))
    }

    ## Sequence where to evaluate the distribution(s)
    at <- if (dist_type == "discrete") {
        seq.int(xlim[1], xlim[2], by = 1L)
    } else {
        seq(xlim[1], xlim[2], length.out = 201)
    }

    ## Preparing data (long format)
    data <- if (which %in% c("pdf", "cdf")) {
        prepare_tinyplot_cdfpdf(x, at = at, which = which)
    } else if (which == "score") {
        prepare_tinyplot_score(x, at = at)
    } else {
        stop("TODO: not yet implemented (which =", which, ")")
    }

    ## If suggested package 'tibble' is installed, convert to tibble df
    if (requireNamespace("tibble", quietly = TRUE)) data <- tibble::as_tibble(data)

    ## Axis labels
    if (is.null(xlab)) xlab <- NA
    if (is.null(ylab)) ylab <- which

    ## Setting up ylim. For CDF we, by default, go for [0, 1] if specified
    ## otherwise and the cdf() returned no values outside [0, 1]. For pdf
    ## we put the lower limit to 0 (or the minimum of what pdf() returned)
    if (is.null(ylim)) {
        ylim <- if (which == "cdf") {
            c(min(0, data[[which]], na.rm = TRUE), max(1, data[[which]], na.rm = TRUE))
        } else if (which == "pdf") {
            c(min(0, data[[which]], na.rm = TRUE), max(data[[which]], na.rm = TRUE))
        }
    }

    ## Setting up shared/common plotting arguments
    args <- list(dist_type = dist_type,
                 xlim = xlim, ylim = ylim,
                 xlab = xlab, ylab = ylab, main = main,
                 type = type, legend = legend, ltitle = ltitle, col = col)

    ## Setting up return object 
    attr(data, "plotargs") <- args
    class(data) <- c("distributions3_plt", class(data))

    ## Calling functions creating the plots
    if (!isFALSE(plot)) plot(data, plot = plot, ...)

    invisible(data)
}

#' @export
plot.distributions3_plt <- function(x, plot = TRUE, ...) {
    plot  <- if (is.character(plot)) match.arg(tolower(plot), c("base", "tinyplot")) else as.logical(plot[1L])
    stopifnot(
        "argument 'plot' must evaluate to TRUE, \"base\" or \"tinyplot\"" =
            isTRUE(plot) || plot %in% c("base", "tinyplot")
    )

    ## Check if tinyplot is installed
    isinstalled <- requireNamespace("tinyplot", quietly = TRUE)

    if (plot == "base" || (isTRUE(plot) && !isinstalled)) {
        FUN <- plot_distribution_base
    } else {
        if (!isinstalled) stop("tinyplot is not installed")
        FUN <- plot_distribution_tinyplot
    }

    args <- attr(x, "plotargs")
    invisible(do.call(FUN, c(list(data = as.data.frame(x)), args, list(...))))
}

#' @export
as.data.frame.distributions3_plt <- function(x, ...) {
    ## Removing plot arguments attribute and additional class
    attr(x, "plotargs") <- NULL
    class(x) <- setdiff(class(x), "distributions3_plt")
    return(x)
}

#' @exportS3Method tinyplot::tinyplot distribution
tinyplot.distribution <- function(x, which = c("pdf", "cdf", "score"),
                              xlim = NULL, ylim = NULL,
                              xlab = NULL, ylab = NULL, main = NULL,
                              type = NULL, legend = NULL, col = NULL, plot = TRUE, ...) {

    plot <- as.logical(plot[1L])
    stopifnot("argument 'plot' must evaluate to TRUE or FALSE" = isTRUE(plot) || isFALSE(plot))
    if (isTRUE(plot)) plot <- "tinyplot"

    ## Forwarding call to plot.distribution with plot = FALSE ot plot = "tinyplot"
    cl       <- match.call()
    cl[[1L]] <- quote(plot)
    cl$plot  <- plot
    return(eval(cl, envir = parent.frame()))
}



## Helper function for tinyplot based graphics
plot_distribution_tinyplot <- function(data, dist_type = c("discrete", "continuous", "mixed"),
                                       xlim = NULL, ylim = NULL,
                                       xlab = NA, ylab = NA, main = NULL,
                                       lwd = 2, type = NULL, legend = NULL, ltitle = NULL, formula = NULL,
                                       facet = NULL, facet.args = NULL, theme = NULL, ...) {

    if (is.null(legend)) legend <- "right!"    ## Default legend position
    which <- names(data)[1L]                   ## Main variable (i.e., 'which')

    ## Setting up formula and faceting if required
    if (is.null(formula)) {
        f <- if (nlevels(data$id) == 1L) paste(names(data)[1L], "~ x") else paste(names(data)[1L], "~ x | id")
        formula <- as.formula(f)
    }
    if (is.null(facet) && "parameter" %in% names(data)) {
        facet <- as.formula("~ parameter")
    }

    ## Legend labeller ('distribution' can be identical for two
    ## distributions, but 'id' is unique).
    idx <- which(!duplicated(data$id))
    lab_map <- setNames(data$distribution[idx], data$id[idx])
    lab_fn <- function(x) {
        out <- unname(lab_map[as.character(x)])
        ifelse(is.na(out), as.character(x), out)
    }

    facet.args <- if (is.null(facet.args)) list(labeller = lab_fn) else c(as.list(facet.args), list(labeller = lab_fn))


    ## Plot type
    if (dist_type == "continuous") {
        if (is.null(type)) type <- "l"

        ## Reference lines if required?
        href <- switch(which, "pdf" = 0, "cdf" = 0:1, NULL)
        reflines <- bquote(abline(h = .(href), col = "gray50", lwd = .(lwd), lty = 3))

        ## Plotting; using do.call so reflines is evaluated properly
        args <- list(x = formula, data = data, facet = facet,
                     type = if (is.null(type)) "l" else type,
                     #legend = legend,
                     legend = c(as.list(legend), labeller = lab_fn, title = ltitle),
                     facet.args = facet.args,
                     xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab, main = main,
                     lwd = lwd, theme = theme,
                     draw = reflines)
        do.call(tinyplot::tinyplot, c(args, list(...)), envir = parent.frame())
    } else {
        stop("dist_type \"", dist_type, "\" not implemented yet")
    }
}


## Helper function for base plot graphics
plot_distribution_base <- function(data, dist_type = c("discrete", "continuous", "mixed"),
                                       xlim = NULL, ylim = NULL,
                                       xlab = NA, ylab = NA, main = NULL,
                                       col = NULL, lty = 1L, lwd = 2L, type = NULL, legend = NULL, ...) {

    if (is.null(legend)) legend <- "topleft"   ## Default legend position
    which <- names(data)[1L]                   ## Main variable (i.e., 'which')

    if (is.null(col)) col <- seq_len(nlevels(data$id))

    ## Setting up vector for the legend
    idx <- which(!duplicated(data$id))
    lab_map <- setNames(data$distribution[idx], data$id[idx])


    ## Plot type
    if (dist_type == "continuous") {
        if (is.null(type)) type <- "l"
        if (is.null(lty))  lty  <- 1L

        ## Restructuring data set
        tmp <- split(data, data$distribution)
        x   <- tmp[[1L]]$x
        n   <- sapply(tmp, function(x) x$distribution[1L])
        p   <- do.call(cbind, lapply(setNames(tmp, n), function(x) x[, 1L]))

        ## Plotting: base plot, adding horizontal reference lines, add matplot
        plot(NA, xlim = xlim, ylim = ylim, main = main, xlab = xlab, ylab = ylab)
        if (which %in% c("pdf", "cdf")) abline(h = if (which == "pdf") 0 else 0:1, col = "gray50", lty = 3, lwd = lwd)
        matplot(x, p, type = type, lty = lty, lwd = lwd, add = TRUE, col = col)

        if (!is.null(legend)) {
            legend(legend, legend = lab_map, col = col,
                   lty = lty, lwd = lwd, bty = "n", inset = c(0, 0.05))
        }
    } else {
        stop("dist_type \"", dist_type, "\" not implemented yet")
    }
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
    x <- apply(x, MARGIN = 1L, paste, collapse = ", ")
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
    res <- data.frame(value        = as.vector(t(res)),
                      x            = rep(at,  times = length(d)),
                      id           = factor(rep(seq_along(labels), each = length(at))),
                      distribution = rep(labels, each = length(at)))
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
        data.frame(value        = as.vector(res),
                   x            = x,
                   parameter    = factor(rep(colnames(res), each = nrow(res))),
                   id           = factor(rep(seq_along(labels), each = length(at))),
                   distribution = rep(labels, times = ncol(res)))
    }

    res <- lapply(at, getdf, d = d, labels = labels)
    res <- do.call(rbind, res)
    names(res)[1L] <- "score"

    return(res)
}


